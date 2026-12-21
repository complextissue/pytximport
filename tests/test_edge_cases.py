"""Test edge cases of the inputs to `tximport` and its utility functions."""

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest
import xarray as xr
from click.testing import CliRunner

from pytximport import tximport
from pytximport._cli import cli
from pytximport.utils import replace_missing_average_transcript_length, replace_transcript_ids_with_names


def _write_salmon_file(file_path: Path, transcript_ids: list[str]) -> Path:
    """Write a minimal salmon quantification file.

    Args:
        file_path (Path): The path to write the file to.
        transcript_ids (List[str]): The transcript ids to include in the file.

    Returns:
        Path: The path to the written file.
    """
    pd.DataFrame(
        {
            "Name": transcript_ids,
            "Length": 1000,
            "EffectiveLength": 800.0,
            "TPM": 1e6 / len(transcript_ids),
            "NumReads": 10.0,
        }
    ).to_csv(file_path, sep="\t", index=False)

    return file_path


def test_transcript_gene_map_not_modified(tmp_path: Path) -> None:
    """Test that removing the transcript version does not modify the mapping passed by the caller."""
    salmon_file = _write_salmon_file(tmp_path / "quant.sf", ["T1.1", "T2.1", "T3.2"])
    transcript_gene_map = pd.DataFrame(
        {
            "transcript_id": ["T1.1", "T2.1", "T3.2"],
            "gene_id": ["G1", "G1", "G2"],
        }
    )
    transcript_gene_map_before = transcript_gene_map.copy()

    result = tximport(
        [salmon_file],
        "salmon",
        transcript_gene_map,
        ignore_transcript_version=True,
        output_type="xarray",
    )

    assert isinstance(result, xr.Dataset)
    assert sorted(result["gene_id"].values) == ["G1", "G2"]
    pd.testing.assert_frame_equal(transcript_gene_map, transcript_gene_map_before)


@pytest.mark.parametrize("file_name", ["map.csv.gz", "map.CSV", "map.tsv.gz", "map.tsv"])
def test_transcript_gene_map_separator(tmp_path: Path, file_name: str) -> None:
    """Test that compressed and uppercase `.csv` mappings are read as comma-separated and others as tab-separated."""
    salmon_file = _write_salmon_file(tmp_path / "quant.sf", ["T1", "T2", "T3"])
    transcript_gene_map = pd.DataFrame(
        {
            "transcript_id": ["T1", "T2", "T3"],
            "gene_id": ["G1", "G1", "G2"],
        }
    )
    transcript_gene_map.to_csv(
        tmp_path / file_name,
        sep=("," if ".csv" in file_name.lower() else "\t"),
        index=False,
    )

    result = tximport(
        [salmon_file],
        "salmon",
        tmp_path / file_name,
        output_type="xarray",
    )

    assert isinstance(result, xr.Dataset)
    assert sorted(result["gene_id"].values) == ["G1", "G2"]

    # The transcript name mapping is read with the same separator
    transcript_name_map = transcript_gene_map.rename(columns={"gene_id": "transcript_name"})
    transcript_name_map.to_csv(
        tmp_path / file_name,
        sep=("," if ".csv" in file_name.lower() else "\t"),
        index=False,
    )
    transcript_data = tximport(
        [salmon_file],
        "salmon",
        return_transcript_data=True,
        output_type="xarray",
    )

    result = replace_transcript_ids_with_names(transcript_data, tmp_path / file_name)

    assert isinstance(result, xr.Dataset)
    assert list(result["transcript_id"].values) == ["G1", "G1", "G2"]


def test_cli_create_map_compressed_csv(tmp_path: Path, annotation_file: Path) -> None:
    """Test that the CLI writes a `.csv.gz` mapping comma-separated, as `tximport` expects."""
    map_path = tmp_path / "map.csv.gz"

    result = CliRunner().invoke(cli, ["create-map", "-i", str(annotation_file), "-o", str(map_path)])

    assert result.exit_code == 0, result.output
    transcript_gene_map = pd.read_csv(map_path, header=0)
    assert list(transcript_gene_map.columns) == ["transcript_id", "gene_id"]


def test_replace_missing_average_transcript_length_large_integer_ids() -> None:
    """Test that missing lengths are replaced for integer gene ids that a float cannot represent exactly."""
    gene_ids = np.array([2**60 + 1, 2**60 + 2, 2**60 + 3], dtype=np.int64)
    length = xr.DataArray(
        [
            [100.0, np.nan, 400.0],  # Partially missing
            [np.nan, np.nan, np.nan],  # Fully missing
            [50.0, 60.0, 70.0],  # Complete
        ],
        dims=["gene_id", "file"],
        coords={"gene_id": gene_ids},
    )
    length_gene_mean = xr.DataArray([250.0, 80.0, 60.0], dims=["gene_id"], coords={"gene_id": gene_ids})

    length_filled = replace_missing_average_transcript_length(length, length_gene_mean)

    # Partially missing lengths are replaced with the geometric mean of the gene's other lengths
    np.testing.assert_allclose(
        length_filled.values,
        [[100.0, 200.0, 400.0], [80.0, 80.0, 80.0], [50.0, 60.0, 70.0]],
    )
    assert length_filled["gene_id"].dtype == np.int64
    np.testing.assert_array_equal(length_filled["gene_id"].values, gene_ids)


@pytest.mark.parametrize(
    ("ignore_after_bar", "ignore_transcript_version"),
    [(True, True), (True, False), (False, True)],
)
def test_integer_transcript_ids(tmp_path: Path, ignore_after_bar: bool, ignore_transcript_version: bool) -> None:
    """Test that integer transcript ids from a custom importer are matched with the string ids of the mapping."""

    def integer_id_importer(file_path: Path, **kwargs: Any) -> dict[str, Any]:
        return {
            "transcript_id": np.array([1, 2, 3]),
            "abundance": np.array([2e5, 3e5, 5e5]),
            "counts": np.array([20.0, 30.0, 50.0]),
            "length": np.array([1000.0, 1000.0, 1000.0]),
            "inferential_replicates": None,
        }

    transcript_gene_map = pd.DataFrame(
        {
            "transcript_id": ["1", "2", "3"],
            "gene_id": ["G1", "G1", "G2"],
        }
    )

    result = tximport(
        [tmp_path / "quant.tsv"],
        "tsv",
        transcript_gene_map,
        custom_importer=integer_id_importer,
        id_column="id",
        counts_column="counts",
        length_column="length",
        abundance_column="abundance",
        ignore_after_bar=ignore_after_bar,
        ignore_transcript_version=ignore_transcript_version,
        output_type="xarray",
    )

    assert isinstance(result, xr.Dataset)
    counts = result["counts"].to_pandas().iloc[:, 0]
    assert counts.to_dict() == {"G1": 50.0, "G2": 50.0}
