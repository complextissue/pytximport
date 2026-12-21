"""Test reading tab-separated quantification files with both pandas parsing engines."""

import importlib.util
from pathlib import Path

import numpy as np
import pytest

from pytximport.importers import _read_tsv, read_tsv


@pytest.fixture(params=["pyarrow", "c"])
def engine(request: pytest.FixtureRequest, monkeypatch: pytest.MonkeyPatch) -> str:
    """Run a test once with the pyarrow engine (if installed) and once with the C engine."""
    if request.param == "pyarrow":
        pytest.importorskip("pyarrow")
    else:
        # `read_tsv` falls back to the C engine when pyarrow cannot be found
        find_spec = importlib.util.find_spec
        monkeypatch.setattr(
            _read_tsv.importlib.util,
            "find_spec",
            lambda name, *args, **kwargs: None if name == "pyarrow" else find_spec(name, *args, **kwargs),
        )
    return request.param


@pytest.mark.parametrize("file_name", ["quant.sf", "quant.sf.gz"])
def test_read_tsv_salmon(engine: str, file_name: str) -> None:
    """Test that salmon files can be read with both engines (regression test for pandas 3, see GH#62)."""
    file_path = Path(__file__).parent / "data" / "salmon" / file_name
    transcript_data = read_tsv(
        file_path,
        id_column="Name",
        counts_column="NumReads",
        length_column="EffectiveLength",
        abundance_column="TPM",
    )

    assert len(transcript_data["transcript_id"]) > 0
    assert np.asarray(transcript_data["counts"]).dtype == np.float64
    assert (np.asarray(transcript_data["counts"]) >= 0).all()


def test_read_tsv_na_like_ids(engine: str, tmp_path: Path) -> None:
    """Test that transcript ids such as "NA" are kept as strings instead of being parsed as missing values."""
    file_path = tmp_path / "quant.sf"
    file_path.write_text(
        "Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
        "NA\t100\t90\t1.5\t3\n"
        "nan\t200\t190\t0\t0\n"
        "ENST00000000001\t300\t290\t2\t5\n"
    )

    transcript_data = read_tsv(
        file_path,
        id_column="Name",
        counts_column="NumReads",
        length_column="EffectiveLength",
        abundance_column="TPM",
    )

    assert transcript_data["transcript_id"] == ["NA", "nan", "ENST00000000001"]
    np.testing.assert_array_equal(transcript_data["counts"], [3.0, 0.0, 5.0])
