# Installation

pytximport needs Python {{ requires_python }}.
We recommend installing pytximport from [Bioconda][] or [PyPI][].

While not required, we also recommend installing `pyarrow`, because it makes importing tab-separated quantification files (e.g. from salmon) faster.

## Bioconda

Install pytximport from [Bioconda][] with `mamba` or `conda`:

```bash
mamba install -c conda-forge -c bioconda pytximport pyarrow
```

## PyPI

Install the latest release from [PyPI][]:

:::::{tab-set}
::::{tab-item} uv
:sync: uv

```bash
uv add pytximport pyarrow
```

::::

::::{tab-item} Pip
:sync: pip

```bash
pip install pytximport pyarrow
```

::::
:::::

If you want to export results as a `SummarizedExperiment` from the [BiocPy][] ecosystem, install the optional `biocpy` dependencies as well, e.g. `pip install "pytximport[biocpy]"`.

## Development version

Install the latest development version from GitHub:

:::::{tab-set}
::::{tab-item} uv
:sync: uv

```bash
uv add git+https://github.com/complextissue/pytximport.git
```
::::

::::{tab-item} Pip
:sync: pip

```bash
pip install git+https://github.com/complextissue/pytximport.git
```
::::
:::::

To work on pytximport itself, see {doc}`contributing`.

[bioconda]: https://bioconda.github.io/recipes/pytximport/README.html
[biocpy]: https://github.com/BiocPy
[pypi]: https://pypi.org/project/pytximport
