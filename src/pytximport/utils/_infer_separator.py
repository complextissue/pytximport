from pathlib import Path

# Compression extensions that pandas recognizes when reading or writing tables
COMPRESSION_SUFFIXES = {".gz", ".bz2", ".xz", ".zst", ".zip"}


def infer_separator(file_path: str | Path) -> str:
    """Infer the column separator of a table from its file extension.

    The extension is compared case-insensitively, and a compression extension such as `.gz` is skipped, so
    `map.csv.gz` and `map.CSV` are both treated as comma-separated. pandas infers the compression itself.

    Args:
        file_path (Union[str, Path]): The path to the table.

    Returns:
        str: A comma for `.csv` files and a tab for all other files.
    """
    file_path = Path(file_path)

    if file_path.suffix.lower() in COMPRESSION_SUFFIXES:
        file_path = file_path.with_suffix("")

    return "," if file_path.suffix.lower() == ".csv" else "\t"
