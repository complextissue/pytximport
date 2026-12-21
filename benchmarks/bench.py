"""Benchmark pytximport on fixed, realistic workloads built from the test data.

The workloads use the four Fabry disease samples in `tests/data/fabry_disease` (about 253,000 transcripts per sample,
salmon and kallisto quantifications with 10 bootstraps each) and the GTF annotation in `tests/data`. Network-dependent
functions (BioMart) are excluded.

Each workload runs once as a warm-up and then `--repeats` times. The script reports the best and the median time per
workload and two end-to-end scores: the sum of the median times and their geometric mean.

Usage:

.. code-block:: bash

    # Time all workloads
    python benchmarks/bench.py --repeats 5

    # Save the outputs of every workload, e.g. before a change
    python benchmarks/bench.py --repeats 1 --save-outputs /path/to/baseline

    # Compare the outputs of every workload against saved outputs
    python benchmarks/bench.py --repeats 1 --compare-outputs /path/to/baseline

    # Only run some workloads and write the timings to a JSON file
    python benchmarks/bench.py --only salmon_gene_xr kallisto_h5_gene_xr --json timings.json
"""

import argparse
import contextlib
import io
import json
import logging
import os
import pickle
import shutil
import statistics
import sys
import tempfile
import time
from collections.abc import Callable, Iterator
from pathlib import Path
from typing import Any

os.environ.setdefault("TQDM_DISABLE", "1")

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import xarray as xr

from pytximport import tximport
from pytximport.utils import create_transcript_gene_map_from_annotation

DATA_DIR = Path(__file__).resolve().parent.parent / "tests" / "data"
FABRY_DIR = DATA_DIR / "fabry_disease"
FABRY_SAMPLES = ["SRR16504309_wt", "SRR16504310_wt", "SRR16504311_ko", "SRR16504312_ko"]
FABRY_FILES = [FABRY_DIR / sample for sample in FABRY_SAMPLES]
FABRY_MAP = FABRY_DIR / "transcript_gene_mapping_human.tsv"
GTF_FILE = DATA_DIR / "annotation.gtf"

# The GTF in the test data has 237 lines. The scaled GTF repeats its records with unique ids to reach a size where
# parsing dominates over fixed overhead (a full Ensembl GTF has about 3.4 million lines).
GTF_SCALE_FACTOR = 200


def _median(x: np.ndarray) -> np.ndarray:
    return np.median(x, axis=1)


@contextlib.contextmanager
def _work_dir() -> Iterator[Path]:
    """Provide an empty temporary directory with a fixed path and remove it afterwards.

    The path is fixed so that the file paths stored in the outputs (e.g., the sample names) are the same in every run.

    Yields:
        Path: The temporary directory.
    """
    work_dir = Path(tempfile.gettempdir()) / "pytximport-bench-inputs"
    shutil.rmtree(work_dir, ignore_errors=True)
    work_dir.mkdir()
    try:
        yield work_dir
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)


def _prepare_inputs(work_dir: Path) -> dict[str, Any]:
    """Write derived input files (kallisto tsv files and a scaled GTF) into a temporary directory.

    Args:
        work_dir (Path): The temporary directory.

    Returns:
        dict[str, Any]: The paths to the derived input files.
    """
    kallisto_tsv_files = []
    for sample in FABRY_SAMPLES:
        sample_dir = work_dir / "kallisto_tsv" / sample
        sample_dir.mkdir(parents=True)
        with h5py.File(FABRY_DIR / sample / "abundance.h5", "r") as f:
            ids = f["aux/ids"][:].astype(str)
            length = f["aux/lengths"][:]
            eff_length = f["aux/eff_lengths"][:]
            est_counts = f["est_counts"][:]
        rate = np.divide(est_counts, eff_length, out=np.zeros_like(est_counts), where=eff_length > 0)
        tpm = rate / rate.sum() * 1e6
        pd.DataFrame(
            {
                "target_id": ids,
                "length": length,
                "eff_length": eff_length,
                "est_counts": est_counts,
                "tpm": tpm,
            }
        ).to_csv(sample_dir / "abundance.tsv", sep="\t", index=False)
        kallisto_tsv_files.append(sample_dir / "abundance.tsv")

    header_lines = []
    record_lines = []
    with open(GTF_FILE) as f:
        for line in f:
            (header_lines if line.startswith("#") else record_lines).append(line)

    scaled_gtf = work_dir / "annotation_scaled.gtf"
    with open(scaled_gtf, "w") as f:
        f.writelines(header_lines)
        for replicate in range(GTF_SCALE_FACTOR):
            suffix = f"R{replicate}"
            for line in record_lines:
                f.write(
                    line.replace('gene_id "ENSG', f'gene_id "{suffix}ENSG')
                    .replace('transcript_id "ENST', f'transcript_id "{suffix}ENST')
                    .replace('gene_name "', f'gene_name "{suffix}')
                    .replace('transcript_name "', f'transcript_name "{suffix}')
                )

    return {
        "kallisto_tsv_files": kallisto_tsv_files,
        "scaled_gtf": scaled_gtf,
        "cli_output": work_dir / "cli_output.csv",
    }


def _salmon(**kwargs: Any) -> Any:
    return tximport(
        FABRY_FILES,
        "salmon",
        FABRY_MAP,
        ignore_transcript_version=True,
        ignore_after_bar=True,
        **kwargs,
    )


def _kallisto(files: list[Path], **kwargs: Any) -> Any:
    return tximport(
        files,
        "kallisto",
        FABRY_MAP,
        ignore_transcript_version=True,
        ignore_after_bar=True,
        **kwargs,
    )


def _cli(output_path: Path) -> pd.DataFrame:
    from click.testing import CliRunner

    from pytximport import cli

    args = ["run"]
    for file_path in FABRY_FILES:
        args += ["-i", str(file_path)]
    args += ["-t", "salmon", "-m", str(FABRY_MAP), "-c", "length_scaled_tpm", "-o", str(output_path), "-ow"]

    result = CliRunner().invoke(cli, args, catch_exceptions=False)
    assert result.exit_code == 0, result.output

    return pd.read_csv(output_path, index_col=0)


def get_workloads(inputs: dict[str, Any]) -> dict[str, Callable[[], Any]]:
    """Define the workloads.

    Args:
        inputs (dict[str, Any]): The paths to the derived input files.

    Returns:
        dict[str, Callable[[], Any]]: The workloads by name.
    """
    kallisto_h5 = [file_path / "abundance.h5" for file_path in FABRY_FILES]
    boot = {
        "inferential_replicates": True,
        "inferential_replicate_transformer": _median,
        "inferential_replicate_variance": True,
    }

    return {
        # Salmon, gene level
        "salmon_gene_xr": lambda: _salmon(output_type="xarray"),
        "salmon_gene_lstpm_xr": lambda: _salmon(output_type="xarray", counts_from_abundance="length_scaled_tpm"),
        "salmon_gene_ad": lambda: _salmon(output_type="anndata"),
        "salmon_gene_lstpm_ad": lambda: _salmon(output_type="anndata", counts_from_abundance="length_scaled_tpm"),
        # Salmon, transcript level
        "salmon_tx_stpm_ad": lambda: _salmon(
            output_type="anndata", return_transcript_data=True, counts_from_abundance="scaled_tpm"
        ),
        "salmon_tx_xr": lambda: _salmon(output_type="xarray", return_transcript_data=True),
        # Salmon, inferential replicates
        "salmon_boot_gene_xr": lambda: _salmon(output_type="xarray", **boot),
        "salmon_boot_tx_xr": lambda: _salmon(output_type="xarray", return_transcript_data=True, **boot),
        "salmon_boot_keep_ad": lambda: _salmon(
            output_type="anndata",
            inferential_replicates=True,
            inferential_replicate_variance=True,
        ),
        # Kallisto
        "kallisto_h5_gene_xr": lambda: _kallisto(kallisto_h5, output_type="xarray"),
        "kallisto_h5_boot_gene_xr": lambda: _kallisto(kallisto_h5, output_type="xarray", **boot),
        "kallisto_tsv_gene_lstpm_ad": lambda: _kallisto(
            inputs["kallisto_tsv_files"], output_type="anndata", counts_from_abundance="length_scaled_tpm"
        ),
        # Transcript-to-gene maps from GTF annotations
        "gtf_map_small": lambda: create_transcript_gene_map_from_annotation(
            GTF_FILE, target_field=["gene_id", "gene_biotype"]
        ),
        "gtf_map_scaled": lambda: create_transcript_gene_map_from_annotation(
            inputs["scaled_gtf"], target_field=["gene_name", "gene_biotype"]
        ),
        # Command-line interface, writes a csv file
        "cli_salmon_lstpm_csv": lambda: _cli(inputs["cli_output"]),
    }


def extract_arrays(result: Any) -> dict[str, np.ndarray]:
    """Extract all arrays of a workload result for comparison.

    Args:
        result (Any): The result of a workload.

    Returns:
        dict[str, np.ndarray]: The arrays by name.
    """
    arrays: dict[str, np.ndarray] = {}
    if isinstance(result, xr.Dataset):
        for name, variable in result.data_vars.items():
            arrays[f"var:{name}"] = np.asarray(variable.values)
            arrays[f"dims:{name}"] = np.asarray(variable.dims)
        for name, coord in result.coords.items():
            arrays[f"coord:{name}"] = np.asarray(coord.values)
            arrays[f"coord_dims:{name}"] = np.asarray(coord.dims)
        arrays["sizes"] = np.asarray(sorted(result.sizes.items()), dtype=object)
        for name, index in result.indexes.items():
            arrays[f"index_meta:{name}"] = np.asarray([str(index.dtype), str(index.name)])
    elif isinstance(result, ad.AnnData):
        arrays["X"] = np.asarray(result.X)
        arrays["obs_names"] = np.asarray(result.obs_names)
        arrays["var_names"] = np.asarray(result.var_names)
        for name, frame in [("obs", result.obs), ("var", result.var)]:
            arrays[f"{name}_meta"] = np.asarray(
                [str(frame.index.dtype), str(frame.index.name), *map(str, frame.columns), *map(str, frame.dtypes)]
            )
        for key, value in result.obsm.items():
            arrays[f"obsm:{key}"] = np.asarray(value)
        for key, value in result.uns.items():
            arrays[f"uns:{key}"] = np.asarray(value)
    elif isinstance(result, pd.DataFrame):
        arrays["index"] = np.asarray(result.index)
        arrays["meta"] = np.asarray([str(result.index.dtype), str(result.index.name), *map(str, result.dtypes)])
        arrays["columns"] = np.asarray(result.columns)
        for column in result.columns:
            arrays[f"col:{column}"] = np.asarray(result[column])
    else:
        raise TypeError(f"Unsupported result type: {type(result)}")

    return arrays


def compare_arrays(reference: dict[str, np.ndarray], current: dict[str, np.ndarray]) -> tuple[float, float]:
    """Compare the arrays of a workload result against reference arrays.

    Args:
        reference (dict[str, np.ndarray]): The reference arrays.
        current (dict[str, np.ndarray]): The current arrays.

    Returns:
        tuple[float, float]: The maximum absolute and relative difference over all numeric arrays.
    """
    assert reference.keys() == current.keys(), f"Different keys: {set(reference) ^ set(current)}"
    max_abs = 0.0
    max_rel = 0.0

    for key, ref in reference.items():
        cur = current[key]
        assert ref.shape == cur.shape, f"{key}: shape {ref.shape} != {cur.shape}"
        assert ref.dtype == cur.dtype, f"{key}: dtype {ref.dtype} != {cur.dtype}"

        if ref.dtype.kind in "fc":
            ref_f = ref.astype(np.float64)
            cur_f = cur.astype(np.float64)
            assert np.array_equal(np.isnan(ref_f), np.isnan(cur_f)), f"{key}: NaN positions differ"
            mask = ~np.isnan(ref_f)
            diff = np.abs(ref_f[mask] - cur_f[mask])
            if diff.size:
                max_abs = max(max_abs, float(diff.max()))
                denominator = np.abs(ref_f[mask])
                nonzero = denominator > 0
                if nonzero.any():
                    max_rel = max(max_rel, float((diff[nonzero] / denominator[nonzero]).max()))
                assert np.all(diff[~nonzero] == 0) or float(diff[~nonzero].max()) < 1e-12, f"{key}: zero mismatch"
        else:
            assert np.array_equal(ref.astype(object), cur.astype(object)), f"{key}: values differ"

    return max_abs, max_rel


def main() -> None:
    """Run the benchmark."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--repeats", type=int, default=5, help="Timed runs per workload after one warm-up run.")
    parser.add_argument("--only", nargs="*", default=None, help="Only run these workloads.")
    parser.add_argument("--json", type=Path, default=None, help="Write the timings to this JSON file.")
    parser.add_argument("--save-outputs", type=Path, default=None, help="Save the workload outputs to this folder.")
    parser.add_argument(
        "--compare-outputs", type=Path, default=None, help="Compare the workload outputs to those in this folder."
    )
    args = parser.parse_args()

    logging.disable(logging.WARNING)

    with _work_dir() as tmp:
        inputs = _prepare_inputs(tmp)
        workloads = get_workloads(inputs)

        if args.only:
            unknown = set(args.only) - set(workloads)
            if unknown:
                raise SystemExit(f"Unknown workloads: {sorted(unknown)}. Available: {sorted(workloads)}")
            workloads = {name: workloads[name] for name in args.only}

        timings: dict[str, dict[str, Any]] = {}
        print(f"{'workload':<28} {'best [s]':>9} {'median [s]':>11}  diff vs saved outputs", flush=True)

        for name, workload in workloads.items():
            with contextlib.redirect_stderr(io.StringIO()):
                result = workload()  # Warm-up run, also used for the output comparison

                times = []
                for _ in range(args.repeats):
                    start = time.perf_counter()
                    workload()
                    times.append(time.perf_counter() - start)

            arrays = extract_arrays(result)
            comparison = ""
            if args.save_outputs is not None:
                args.save_outputs.mkdir(parents=True, exist_ok=True)
                with open(args.save_outputs / f"{name}.pkl", "wb") as f:
                    pickle.dump(arrays, f)
            if args.compare_outputs is not None:
                with open(args.compare_outputs / f"{name}.pkl", "rb") as f:
                    reference = pickle.load(f)
                max_abs, max_rel = compare_arrays(reference, arrays)
                comparison = f"max abs {max_abs:.3g}, max rel {max_rel:.3g}"
                timings.setdefault(name, {}).update({"max_abs_diff": max_abs, "max_rel_diff": max_rel})

            timings.setdefault(name, {}).update(
                {"best": min(times), "median": statistics.median(times), "times": times}
            )
            print(
                f"{name:<28} {min(times):>9.3f} {statistics.median(times):>11.3f}  {comparison}",
                flush=True,
            )

    medians = [timing["median"] for timing in timings.values()]
    total = sum(medians)
    geometric_mean = float(np.exp(np.mean(np.log(medians))))
    print(f"{'END-TO-END sum of medians':<28} {total:>21.3f}")
    print(f"{'END-TO-END geometric mean':<28} {geometric_mean:>21.4f}")

    if args.json is not None:
        with open(args.json, "w") as f:
            json.dump(
                {
                    "timings": timings,
                    "sum_of_medians": total,
                    "geometric_mean_of_medians": geometric_mean,
                    "python": sys.version,
                },
                f,
                indent=2,
            )


if __name__ == "__main__":
    main()
