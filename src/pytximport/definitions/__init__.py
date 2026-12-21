"""Type definitions for internal use in `pytximport`."""

from typing import Any, List, Optional, TypedDict

from numpy.typing import ArrayLike


class InferentialReplicates(TypedDict):
    """Inferential replicates for a set of samples."""

    variance: ArrayLike
    replicates: Any


class OmicData(TypedDict):
    """Omic-level expression data from multiple samples."""

    abundance: ArrayLike | None
    counts: ArrayLike | None
    length: ArrayLike

    inferential_replicates: InferentialReplicates | None


class TranscriptData(OmicData):
    """Transcript-level expression data from multiple samples."""

    transcript_id: list[str]


class GeneData(OmicData):
    """Gene-level expression data from multiple samples."""

    gene_id: list[str]
