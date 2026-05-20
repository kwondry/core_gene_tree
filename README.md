# Core-gene phylogenetic tree

A Snakemake workflow that builds a core-gene phylogeny from a set of
bacterial genome assemblies.

![Workflow DAG](workflow.png)

An example core-gene tree produced by the workflow:

![Example core-gene tree](example_tree.png)

## What it does

1. **BUSCO** — genome completeness QC against the configured lineage
2. **fastANI** — all-vs-all average nucleotide identity
3. **filter + deduplicate** — drops genomes below the BUSCO single-copy
   completeness threshold, then collapses genomes at ≥99.9% ANI to a single
   representative (`priority` genomes are always kept)
4. **Prodigal** — gene calling on every retained genome
5. **hmmsearch** — searches predicted proteins against the core-gene HMM
   profile
6. **parse + filter hits** — best hit per gene per genome; keeps genes that
   meet the prevalence threshold
7. **MAFFT** — aligns each core gene
8. **concatenate** — builds a single super-alignment, gap-filling genomes
   that are missing a gene
9. **RAxML-NG** and **FastTree** — infer two trees from the super-alignment

## Setup

**Inputs** — set their paths in `config/config.yaml`:

| Input | Config key | Provisioning |
|-------|-----------|--------------|
| BUSCO lineage    | `busco_lineage`      | auto-downloaded by the workflow |
| Core-gene HMM    | `core_gene_hmm_path` | ships with the repo (`input/lactobacillaceae_odb12.hmm`) |
| Genome assemblies| rows in the sample sheet | must already exist (FASTA) |

The core-gene HMM is the concatenation of the BUSCO lineage's per-gene HMM
profiles.

**Sample sheet** — list genomes in a CSV and point `sample_sheet` at it:

```csv
genome_id,path_to_fasta,priority
C0022A1,test_data/C0022A1.fa.fna,true
```

The `priority` column marks genomes of interest: they always survive ANI
deduplication, so they are never collapsed into another genome's
representative. Set it to `true` or `false`.

The remaining `config/config.yaml` keys:

| Key | Purpose |
|-----|---------|
| `busco_min_complete` | minimum % single-copy complete to keep a genome |
| `outgroup`           | `genome_id` used to root the RAxML-NG tree (optional) |
| `raxml_model`        | substitution model for RAxML-NG (e.g. `GTR+G`) |

## How to run

Requires Snakemake 8+, conda/mamba, and a SLURM cluster. Run from this
directory (`core_gene_tree/`).

Submit the pipeline:

```bash
sbatch submit_jobs.sh
```

Dry run (preview jobs without submitting):

```bash
snakemake -n --use-conda --conda-prefix ~/snakemake_conda_prefix \
  --rerun-incomplete --rerun-triggers mtime --configfile config/config.yaml
```

The `--conda-prefix` must match `submit_jobs.sh`; without it Snakemake
assumes conda envs need rebuilding and reports every job as out of date.

The first run downloads the BUSCO lineage dataset on the submit host, so
submit from a node with internet access.

## Outputs

Written to `results/`:

| Path | Contents |
|------|----------|
| `00.busco/`                    | Per-genome BUSCO summaries + `busco_scores.tsv` |
| `00.filter_dedup/`             | fastANI results, `representatives.txt`, `cluster_membership.tsv`, `filtered_genomes.tsv` |
| `01.prodigal/`                 | Gene calls (`.faa`, `.ffn`, `.gff`) |
| `01.prodigal_prefixed/`        | Gene calls with genome-prefixed headers |
| `02.hmmsearch/`                | Core-gene HMM hits (`hits.tblout`) |
| `parsed_hits.csv`              | Filtered core-gene hit table |
| `03.genes_for_alignment/`      | Per-gene FASTAs |
| `04.aligned/`                  | Per-gene MAFFT alignments |
| `concatenated_alignment.fasta` | The concatenated super-alignment |
| `05.phylo_tree/`               | `core_genes.fasttree.tree`, `core_genes.raxml.bestTree` |

Per-rule logs are in `logs/`; SLURM job logs are in `slurm_logs/`.
