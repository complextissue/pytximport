"""Test the gene summarization against the original implementation of pytximport 0.14.0.

`reference_convert_transcripts_to_genes` is a verbatim copy of `convert_transcripts_to_genes` as of pytximport 0.14.0,
which used xarray's groupby. The current implementation is much faster and must give the same results up to floating
point rounding (the order in which values are added can differ, and even the reference itself gives results that differ
in the last digit depending on the order of the transcripts).
"""

from logging import log, warning
from pathlib import Path
from typing import Literal

import numpy as np
import pandas as pd
import pytest
import xarray as xr
from numpy.typing import NDArray

from pytximport import tximport
from pytximport.utils import (
    convert_abundance_to_counts,
    convert_transcripts_to_genes,
    replace_missing_average_transcript_length,
)

DATA_DIR = Path(__file__).parent / "data" / "fabry_disease"


def reference_convert_transcripts_to_genes(
    transcript_data: xr.Dataset,
    transcript_gene_map: pd.DataFrame,
    counts_from_abundance: Literal["scaled_tpm", "length_scaled_tpm"] | None = None,
) -> xr.Dataset:
    """Convert transcript-level expression to gene-level expression, as in pytximport 0.14.0."""
    transcript_ids: NDArray | list[str] = np.asarray(transcript_data.coords["transcript_id"].values)
    unique_transcripts = list(set(transcript_ids))

    # Avoid duplicates in the mapping
    transcripts_duplicated = transcript_gene_map["transcript_id"].duplicated()
    assert not any(transcripts_duplicated), "The mapping contains duplicates."

    # Check that at least one transcript is present in the mapping
    assert any(transcript_gene_map["transcript_id"].isin(unique_transcripts)), (
        "No transcripts are present in the mapping. "
        "Please make sure you are using the correct mapping and that the transcript IDs match the mapping. "
        "You may want to remove bars or transcript versions from the transcript IDs."
    )

    # Check whether there are any missing transcripts, and if so, warn the user and remove them
    if not set(unique_transcripts).issubset(set(transcript_gene_map["transcript_id"])):
        warning(
            "Not all transcripts are present in the mapping."
            + f" {len(set(unique_transcripts) - set(transcript_gene_map['transcript_id']))}"
            + f" out of {len(unique_transcripts)} missing. Removing the missing transcripts."
        )
        # Remove the missing transcripts by only keeping the data for the transcripts present in the mapping
        transcript_ids_intersect = list(set(unique_transcripts).intersection(set(transcript_gene_map["transcript_id"])))
        transcript_data = transcript_data.isel(
            transcript_id=np.isin(transcript_ids, transcript_ids_intersect),
            drop=True,
        )
        # transcript_ids = transcript_data.coords["transcript_id"].values
        transcript_gene_map = transcript_gene_map[transcript_gene_map["transcript_id"].isin(transcript_ids_intersect)]

    # Add the corresponding gene to the transcript-level expression
    log(25, "Matching gene_ids.")
    gene_ids_raw = (
        transcript_data["transcript_id"]
        .to_series()
        .map(transcript_gene_map.set_index("transcript_id")["gene_id"])
        .values
    )

    # Remove the transcript_id coordinate and rename the variable to gene_id
    transcript_data = (
        transcript_data.drop_vars("transcript_id")
        .assign_coords(gene_id=gene_ids_raw)
        .rename({"transcript_id": "gene_id"})
    )

    # Get the unique genes but keep the order
    unique_genes = pd.Series(gene_ids_raw).unique()

    log(25, "Creating gene abundance.")
    # We already calculate the abundance length product here so that we can reuse the sum
    transcript_data["abundance_length_product"] = xr.apply_ufunc(
        np.multiply,
        transcript_data["abundance"],
        transcript_data["length"],
    )
    transcript_data_summed_by_gene = transcript_data.groupby("gene_id").sum()
    abundance_gene = xr.DataArray(
        transcript_data_summed_by_gene["abundance"],
        dims=["gene_id", "file"],
    )

    log(25, "Creating gene counts.")
    counts_gene = xr.DataArray(
        transcript_data_summed_by_gene["counts"],
        dims=["gene_id", "file"],
    )

    inferential_replicates_gene = None
    if "inferential_replicates" in transcript_data.data_vars:
        log(25, "Creating inferential replicates.")
        inferential_replicates_gene = xr.DataArray(
            transcript_data_summed_by_gene["inferential_replicates"],
            dims=["gene_id", "bootstraps", "file"],
        )

    variances_gene = None
    if "variance" in transcript_data.data_vars and inferential_replicates_gene is not None:
        log(25, "Creating variances.")
        variances_gene = inferential_replicates_gene.var(dim="bootstraps", ddof=1)

    log(25, "Creating lengths.")
    length = xr.DataArray(
        transcript_data_summed_by_gene["abundance_length_product"] / abundance_gene.data,
        dims=["gene_id", "file"],
        name="length",
    )

    log(25, "Replacing missing lengths.")
    length = replace_missing_average_transcript_length(
        length,
        # Average gene length across samples
        transcript_data["length"].mean(axis=1).groupby("gene_id").mean(),
    )

    # Convert the counts to the desired count type
    if counts_from_abundance is not None:
        log(25, "Recreating gene counts from abundances.")
        counts_gene = convert_abundance_to_counts(
            counts_gene,
            abundance_gene,
            length,
            counts_from_abundance,
        )

    # Convert to gene-level expression
    log(25, "Creating gene expression dataset.")
    data_vars = {
        "abundance": abundance_gene,
        "counts": counts_gene,
        "length": length,
    }

    if inferential_replicates_gene is not None:
        data_vars["inferential_replicates"] = inferential_replicates_gene

        if variances_gene is not None:
            data_vars["variance"] = variances_gene

    return xr.Dataset(
        data_vars=data_vars,
        coords={
            "gene_id": unique_genes,
            "file_path": transcript_data.coords["file_path"].values,
        },
    )


@pytest.fixture(scope="module")
def transcript_data() -> xr.Dataset:
    """Transcript-level data of two samples, including inferential replicates and their variance."""
    result = tximport(
        [DATA_DIR / "SRR16504309_wt", DATA_DIR / "SRR16504311_ko"],
        "salmon",
        return_transcript_data=True,
        output_type="xarray",
        inferential_replicates=True,
        inferential_replicate_variance=True,
        ignore_transcript_version=True,
        ignore_after_bar=True,
    )
    assert isinstance(result, xr.Dataset)
    return result


@pytest.fixture(scope="module")
def transcript_gene_map() -> pd.DataFrame:
    """The transcript to gene mapping for the Fabry disease samples."""
    return pd.read_table(DATA_DIR / "transcript_gene_mapping_human.tsv", header=0)


def small_transcript_data(values: NDArray, transcript_ids: list[str]) -> xr.Dataset:
    """Create transcript-level data with the same values as abundance and counts and a length of 100."""
    return xr.Dataset(
        {
            "abundance": (("transcript_id", "file"), values),
            "counts": (("transcript_id", "file"), values.copy()),
            "length": (("transcript_id", "file"), np.full(values.shape, 100, dtype=values.dtype)),
        },
        coords={"transcript_id": transcript_ids, "file_path": [f"sample_{i}" for i in range(values.shape[1])]},
    )


def assert_same_as_reference(
    transcript_data: xr.Dataset,
    transcript_gene_map: pd.DataFrame,
    counts_from_abundance: Literal["scaled_tpm", "length_scaled_tpm"] | None = None,
    rtol: float = 1e-12,
) -> None:
    """Check that the result matches the reference: same genes, order, dims and dtypes, and values up to rounding."""
    result = convert_transcripts_to_genes(
        transcript_data.copy(deep=True), transcript_gene_map.copy(), counts_from_abundance
    )
    reference = reference_convert_transcripts_to_genes(
        transcript_data.copy(deep=True), transcript_gene_map.copy(), counts_from_abundance
    )

    assert list(result.data_vars) == list(reference.data_vars)
    xr.testing.assert_identical(result.coords.to_dataset(), reference.coords.to_dataset())

    for name, reference_values in reference.data_vars.items():
        assert result[name].dims == reference_values.dims, name
        assert result[name].dtype == reference_values.dtype, name
        np.testing.assert_allclose(result[name].values, reference_values.values, rtol=rtol, atol=0, err_msg=name)


@pytest.mark.parametrize("counts_from_abundance", [None, "scaled_tpm", "length_scaled_tpm"])
def test_same_as_reference(
    transcript_data: xr.Dataset,
    transcript_gene_map: pd.DataFrame,
    counts_from_abundance: Literal["scaled_tpm", "length_scaled_tpm"] | None,
) -> None:
    """Test against the reference on real data with inferential replicates."""
    assert_same_as_reference(transcript_data, transcript_gene_map, counts_from_abundance)


def test_same_as_reference_with_missing_transcripts(
    transcript_data: xr.Dataset,
    transcript_gene_map: pd.DataFrame,
) -> None:
    """Test a mapping that lacks a third of the transcripts, in shuffled order."""
    partial_map = transcript_gene_map.sample(frac=2 / 3, random_state=0).reset_index(drop=True)
    assert_same_as_reference(transcript_data, partial_map, "length_scaled_tpm")


def test_same_as_reference_with_missing_lengths(
    transcript_data: xr.Dataset,
    transcript_gene_map: pd.DataFrame,
) -> None:
    """Test genes without abundance in one or all samples, whose lengths are replaced."""
    data = transcript_data.copy(deep=True)
    gene_of_transcript = (
        data["transcript_id"].to_series().map(transcript_gene_map.set_index("transcript_id")["gene_id"])
    )
    genes = gene_of_transcript.dropna().unique()

    # No abundance in the first sample for some genes, and in all samples for others
    in_first_sample_only = gene_of_transcript.isin(genes[:50]).to_numpy()
    in_all_samples = gene_of_transcript.isin(genes[50:100]).to_numpy()
    data["abundance"].values[in_first_sample_only, 0] = 0
    data["abundance"].values[in_all_samples, :] = 0

    assert_same_as_reference(data, transcript_gene_map, "length_scaled_tpm")


def test_same_as_reference_with_transcripts_sorted_by_gene(
    transcript_data: xr.Dataset,
    transcript_gene_map: pd.DataFrame,
) -> None:
    """Test transcripts that are sorted by gene, as in RSEM output, where xarray adds the values in another order."""
    gene_of_transcript = (
        transcript_data["transcript_id"].to_series().map(transcript_gene_map.set_index("transcript_id")["gene_id"])
    )
    order = np.argsort(gene_of_transcript.fillna("").to_numpy(), kind="stable")
    assert_same_as_reference(transcript_data.isel(transcript_id=order), transcript_gene_map, "scaled_tpm")


def test_same_as_reference_single_gene() -> None:
    """Test a single gene, where the values of all transcripts are added up."""
    data = small_transcript_data(np.array([[0.1, 2.0], [0.1, 0.0], [1.1, 3.0]]), ["T0", "T1", "T2"])
    mapping = pd.DataFrame({"transcript_id": ["T0", "T1", "T2"], "gene_id": ["G", "G", "G"]})
    assert_same_as_reference(data, mapping, "length_scaled_tpm")


def test_same_as_reference_with_missing_gene_ids() -> None:
    """Test a mapping with missing gene ids, whose transcripts end up in a gene called NaN without values."""
    data = small_transcript_data(np.arange(1.0, 11.0).reshape(5, 2), ["T0", "T1", "T2", "T3", "T4"])
    mapping = pd.DataFrame({"transcript_id": ["T0", "T1", "T2", "T3"], "gene_id": ["G2", np.nan, "G1", "G2"]})
    assert_same_as_reference(data, mapping)


@pytest.mark.parametrize(("dtype", "rtol"), [(np.float32, 1e-6), (np.int64, 1e-12)])
def test_same_as_reference_with_other_dtypes(dtype: type, rtol: float) -> None:
    """Test float32 and integer data, which keep the dtype of numpy's sum."""
    data = small_transcript_data(np.arange(1, 13).reshape(6, 2).astype(dtype), ["T0", "T1", "T2", "T3", "T4", "T5"])
    mapping = pd.DataFrame({"transcript_id": ["T0", "T1", "T2", "T3", "T4", "T5"], "gene_id": list("ABACBA")})
    assert_same_as_reference(data, mapping, rtol=rtol)


def test_transposed_data_gives_the_same_result() -> None:
    """Test that the order of the dimensions of the input does not matter."""
    data = small_transcript_data(np.arange(1.0, 7.0).reshape(3, 2), ["T0", "T1", "T2"])
    mapping = pd.DataFrame({"transcript_id": ["T0", "T1", "T2"], "gene_id": ["A", "B", "A"]})

    result = convert_transcripts_to_genes(data, mapping)
    result_transposed = convert_transcripts_to_genes(data.transpose("file", "transcript_id", ...), mapping)
    xr.testing.assert_identical(result, result_transposed)
