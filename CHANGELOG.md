# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog][],
and this project adheres to [Semantic Versioning][].
Release notes for versions up to 0.13.0 are available on the [GitHub releases page][].

[keep a changelog]: https://keepachangelog.com/
[semantic versioning]: https://semver.org/
[github releases page]: https://github.com/complextissue/pytximport/releases

## [Unreleased]

### Fixed

- Importing tab-separated quantification files (e.g. from salmon, oarfish, piscem, RSEM or kallisto) failed with pandas ≥ 3.1 when `pyarrow` was installed ([#62](https://github.com/complextissue/pytximport/issues/62)).
- With the `pyarrow` engine, transcript ids such as `NA` or `nan` are no longer read as missing values.

### Changed

- The repository now follows the [scverse cookiecutter template](https://github.com/scverse/cookiecutter-scverse), including its `src/` layout, hatch environments, documentation theme and CI workflows.
- The supported Python and dependency versions now follow [SPEC 0](https://scientific-python.org/specs/spec-0000/): Python ≥ 3.13, numpy ≥ 2.3, pandas ≥ 2.3 and xarray ≥ 2025.1.
- Upper version bounds on dependencies were removed, so that, e.g., `flox` 0.11 and newer can be installed.
- `session-info2` is now a dependency, so that bug reports can include version information.
