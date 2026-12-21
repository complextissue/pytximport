# API

## Import quantification files

```{eval-rst}
.. module:: pytximport
.. currentmodule:: pytximport

.. autosummary::
    :toctree: generated

    tximport
```

## Utilities

```{eval-rst}
.. module:: pytximport.utils
.. currentmodule:: pytximport

.. autosummary::
    :toctree: generated

    utils.create_transcript_gene_map
    utils.create_transcript_gene_map_from_annotation
    utils.filter_by_biotype
    utils.replace_transcript_ids_with_names
    utils.convert_abundance_to_counts
    utils.convert_counts_to_tpm
    utils.convert_transcripts_to_genes
    utils.get_median_length_over_isoform
    utils.remove_transcript_version
    utils.replace_missing_average_transcript_length
    utils.summarize_rsem_gene_data
```

## Importers

The importers read the output of a single quantification tool.
They are mainly used internally by {func}`~pytximport.tximport` but are exposed for advanced use cases.

```{eval-rst}
.. module:: pytximport.importers
.. currentmodule:: pytximport

.. autosummary::
    :toctree: generated

    importers.read_salmon
    importers.read_inferential_replicates_salmon
    importers.read_kallisto
    importers.read_inferential_replicates_kallisto
    importers.read_piscem
    importers.read_inferential_replicates_piscem
    importers.read_rsem
    importers.read_tsv
    importers.parse_dataframe
```

## Type definitions

The importers return these dictionaries.

```{eval-rst}
.. module:: pytximport.definitions

.. autoclass:: TranscriptData

.. autoclass:: GeneData

.. autoclass:: OmicData

.. autoclass:: InferentialReplicates
```
