# RNAseq mapping

RNA-seq alignment and gene-level count aggregation for C57BL/6J adipose tissue samples.

## Pipeline

Alignment and QC are performed by the [Conterminator](https://gitlab.epfl.ch/abadreddine/conterminator) Nextflow pipeline, which runs STAR against the GRCm38.114 mouse reference genome and produces a per-sample `*_ReadsPerGene.out.tab`. Launch it with:

```bash
./run_pipeline.sh
```

See [run_pipeline.sh](run_pipeline.sh) for the exact invocation (Singularity + SLURM profile, sample sheet at `samples.tsv`).

## Counts matrix

[get_count_matrix.R](get_count_matrix.R) collects all `*_ReadsPerGene.out.tab` files under a mapping directory, filters to protein-coding genes defined by a reference GTF, and writes a wide matrix of counts per gene per sample.

```bash
/opt/R/4.5.1/bin/Rscript get_count_matrix.R \
    <mapping_folder> \
    <reference>.gtf.gz \
    counts_matrix.tsv \
    [<strand>] \
    [<sample-name pattern>]
```

Defaults: `strand = "reverse"`, `pattern = "^(.*)_ReadsPerGene.out.tab"`.

## Files

- `samples.tsv` — Conterminator sample sheet (sample, strain, type, read1, read2).
