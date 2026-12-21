import pandas as pd
import xarray as xr


def remove_transcript_version(
    transcript_data: xr.Dataset,
    transcript_target_map: pd.DataFrame | None = None,
    transcript_ids: list[str] | None = None,
    id_column: str = "transcript_id",
) -> tuple[xr.Dataset, pd.DataFrame | None, list[str]]:
    """Remove the transcript version from the transcript data and the transcript target map.

    Args:
        transcript_data (xr.Dataset): The transcript data.
        transcript_target_map (Optional[pd.DataFrame], optional): The transcript target map. Defaults to None.
        transcript_ids (Optional[List[str]], optional): The transcript ids. Defaults to None.
        id_column (str, optional): The column name for the transcript ID. Defaults to "transcript_id".

    Returns:
        Tuple[xr.Dataset, pd.DataFrame, List[str]]: The transcript data, the transcript target map, and the transcript
        ids.
    """
    # Ignore the transcript version in both the data and the transcript gene map
    if transcript_ids is None:
        transcript_ids = transcript_data.coords[id_column].values  # type: ignore

    if transcript_target_map is not None:
        # Copy the map so that the DataFrame passed by the caller keeps its transcript versions
        transcript_target_map = transcript_target_map.copy()
        transcript_target_map[id_column] = transcript_target_map[id_column].str.split(".").str[0]

    # Convert ids that are not strings, e.g., integers from a custom importer, before removing the version
    transcript_ids = [str(transcript_id).split(".")[0] for transcript_id in transcript_ids]  # type: ignore
    transcript_data.coords[id_column] = transcript_ids

    return transcript_data, transcript_target_map, transcript_ids
