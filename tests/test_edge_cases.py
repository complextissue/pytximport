"""Test edge cases of the inputs to `tximport` and its utility functions."""

from pathlib import Path

import pandas as pd
import xarray as xr

from pytximport import tximport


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
