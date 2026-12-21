from logging import log, warning
from typing import Literal

import numpy as np
import pandas as pd
import xarray as xr
from numpy.typing import NDArray

from ._convert_abundance_to_counts import convert_abundance_to_counts
from ._replace_missing_average_transcript_length import (
    replace_missing_average_transcript_length,
)


def _sum_by_gene(gene_codes: NDArray, values: NDArray, gene_count: int) -> NDArray:
    """Sum the values of the transcripts of each gene, ignoring NaN values.

    This gives the same result as `groupby("gene_id").sum()` in xarray, but is much faster for many transcripts.
    The sums are calculated in float64 and returned with the dtype that numpy's `sum` would return for the input.

    Args:
        gene_codes (NDArray): The gene of each transcript, as an integer from 0 to `gene_count - 1`.
        values (NDArray): The transcript-level values, with the transcripts along the first axis.
        gene_count (int): The number of genes.

    Returns:
        NDArray: The gene-level sums, with the genes along the first axis.
    """
    values = np.asarray(values)
    columns = values.reshape(len(values), -1).astype(np.float64)
    columns[np.isnan(columns)] = 0.0

    sums = np.stack(
        [np.bincount(gene_codes, weights=column, minlength=gene_count) for column in columns.T],
        axis=1,
    )
    sum_dtype = np.zeros(0, dtype=values.dtype).sum().dtype

    return sums.reshape(gene_count, *values.shape[1:]).astype(sum_dtype, copy=False)


def convert_transcripts_to_genes(
    transcript_data: xr.Dataset,
    transcript_gene_map: pd.DataFrame,
    counts_from_abundance: Literal["scaled_tpm", "length_scaled_tpm"] | None = None,
) -> xr.Dataset:
    """Convert transcript-level expression to gene-level expression.

    Args:
        transcript_data (xr.Dataset): The transcript-level expression data from multiple samples.
        transcript_gene_map (pd.DataFrame): The mapping from transcripts to genes. Contains two columns: `transcript_id`
            and `gene_id`.
        counts_from_abundance (Optional[Literal["scaled_tpm", "length_scaled_tpm"]], optional): The type of counts to
            convert to. Defaults to None.

    Returns:
        xr.Dataset: The gene-level expression data from multiple samples, with the genes in the order in which they
            first appear in the transcript-level data.
    """
    # Make sure that the transcripts are along the first axis of every data variable
    transcript_data = transcript_data.transpose("transcript_id", ...)

    # Use the pandas index of the coordinate if there is one, since it holds the ids as Python strings already
    transcript_index = transcript_data.indexes.get("transcript_id")
    if transcript_index is None:
        transcript_index = pd.Index(np.asarray(transcript_data.coords["transcript_id"].values))

    # Avoid duplicates in the mapping
    assert not transcript_gene_map["transcript_id"].duplicated().any(), "The mapping contains duplicates."

    # Find the row of each transcript in the mapping, -1 if the transcript is missing from the mapping
    mapping_rows = pd.Index(transcript_gene_map["transcript_id"]).get_indexer(transcript_index)
    is_mapped = mapping_rows >= 0

    # Check that at least one transcript is present in the mapping
    assert is_mapped.any(), (
        "No transcripts are present in the mapping. "
        "Please make sure you are using the correct mapping and that the transcript IDs match the mapping. "
        "You may want to remove bars or transcript versions from the transcript IDs."
    )

    # Check whether there are any missing transcripts, and if so, warn the user and remove them
    if not is_mapped.all():
        missing_count = len(pd.unique(transcript_index[~is_mapped]))
        total_count = missing_count + len(np.unique(mapping_rows[is_mapped]))
        warning(
            "Not all transcripts are present in the mapping."
            + f" {missing_count} out of {total_count} missing. Removing the missing transcripts."
        )

    log(25, "Matching gene_ids.")
    gene_ids = transcript_gene_map["gene_id"].iloc[mapping_rows[is_mapped]].to_numpy()

    # Number the genes in the order of their first appearance. Transcripts without a gene id get the code -1 and are
    # left out of all sums.
    gene_codes, genes = pd.factorize(gene_ids)
    has_gene = gene_codes >= 0
    gene_codes = gene_codes[has_gene]
    gene_count = len(genes)

    # The positions of the transcripts that are summarized
    transcript_rows = np.flatnonzero(is_mapped)[has_gene]

    def transcript_values(name: str) -> NDArray:
        values: NDArray = transcript_data[name].to_numpy()[transcript_rows]
        return values

    def sum_by_gene(values: NDArray) -> NDArray:
        return _sum_by_gene(gene_codes, values, gene_count)

    def to_gene_array(values: NDArray, name: str | None = None) -> xr.DataArray:
        return xr.DataArray(values, dims=["gene_id", "file"], coords={"gene_id": genes}, name=name)

    log(25, "Creating gene abundance.")
    abundance = transcript_values("abundance")
    abundance_gene = to_gene_array(sum_by_gene(abundance))

    log(25, "Creating gene counts.")
    counts_gene = to_gene_array(sum_by_gene(transcript_values("counts")))

    inferential_replicates_gene = None
    if "inferential_replicates" in transcript_data.data_vars:
        log(25, "Creating inferential replicates.")
        inferential_replicates_gene = xr.DataArray(
            sum_by_gene(transcript_values("inferential_replicates")),
            dims=["gene_id", "bootstraps", "file"],
            coords={"gene_id": genes},
        )

    variances_gene = None
    if "variance" in transcript_data.data_vars and inferential_replicates_gene is not None:
        log(25, "Creating variances.")
        variances_gene = inferential_replicates_gene.var(dim="bootstraps", ddof=1)

    log(25, "Creating lengths.")
    # The gene length is the abundance-weighted mean of the transcript lengths
    length = transcript_values("length")
    length_gene = to_gene_array(sum_by_gene(np.multiply(abundance, length)), name="length") / abundance_gene.data

    log(25, "Replacing missing lengths.")
    # Average gene length across samples: the mean over the samples for each transcript, averaged over the transcripts
    transcript_length_mean = xr.DataArray(length, dims=["transcript_id", "file"]).mean(dim="file").data
    with np.errstate(invalid="ignore", divide="ignore"):
        length_gene_mean = sum_by_gene(transcript_length_mean) / np.bincount(
            gene_codes, weights=~np.isnan(transcript_length_mean), minlength=gene_count
        )
    length_gene = replace_missing_average_transcript_length(
        length_gene,
        xr.DataArray(length_gene_mean.astype(length_gene.dtype), dims=["gene_id"], coords={"gene_id": genes}),
    )

    # Convert the counts to the desired count type
    if counts_from_abundance is not None:
        log(25, "Recreating gene counts from abundances.")
        counts_gene = convert_abundance_to_counts(
            counts_gene,
            abundance_gene,
            length_gene,
            counts_from_abundance,
        )

    # Convert to gene-level expression
    log(25, "Creating gene expression dataset.")
    data_vars = {
        "abundance": abundance_gene,
        "counts": counts_gene,
        "length": length_gene,
    }

    if inferential_replicates_gene is not None:
        data_vars["inferential_replicates"] = inferential_replicates_gene

        if variances_gene is not None:
            data_vars["variance"] = variances_gene

    gene_data = xr.Dataset(
        data_vars=data_vars,
        coords={
            "gene_id": genes,
            "file_path": transcript_data.coords["file_path"].values,
        },
    )

    if not has_gene.all():
        # Transcripts without a gene id are collected in a gene called NaN that has no values
        gene_data = gene_data.reindex(gene_id=pd.unique(gene_ids))

    return gene_data
