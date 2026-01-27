# PlantApp-src

## Proteome Annotation Snakemake Workflow

This repo contains a **per-proteome** Snakemake workflow used for generating the input data for www.plantapp.org.

The Snakemake workflow is incomplete and currently generates the following:
- **Cleaning** raw protein FASTA files into one-record-per-gene proteomes
- **Annotating** proteins via **top-hit DIAMOND** against two references:
  - **Araport11** (Arabidopsis: https://www.arabidopsis.org/download/list?dir=Public_Data_Releases)
  - **IRGSP-1.0** (rice: https://rapdb.dna.affrc.go.jp/download/irgsp1.html)
- **Merging** those annotations into a single `protein_id → annotation` TSV

The pipeline is designed so each FASTA is processed **independently** (one sample/genotype at a time), but you still get easy batching via Snakemake.

---

## Quick start

### Create the conda environment

```bash
conda env create -f environment.yml
conda activate plantapp-src
```

### Configure the manifest + config

- Edit `proteomes.tsv` (your sample sheet / manifest).
- Edit `config/config.yaml` (paths to inputs + references).

Then run:

```bash
snakemake --cores 70 --rerun-incomplete
```

To also enforce the **opposite** check (“no extra FASTA files in `proteins/` that aren’t listed in `proteomes.tsv`”), run:

```bash
snakemake --cores 70 --rerun-incomplete --config check_all=true
```

Outputs are written under:

- `results/clean/<genome>.fa.gz` - cleaned proteomes (one record per gene, longest isoform)
- `results/annotations/<genome>.annot.tsv.gz` - final merged annotations
- `results/diamond/<genome>/at.tsv` - DIAMOND hits vs Araport11 (kept)
- `results/diamond/<genome>/os.tsv` - DIAMOND hits vs IRGSP rice (kept)
- `results/qc_logs/<genome>.qc.log` - QC validation logs (not tracked by Snakemake)

The workflow also maintains an audit log `protein_ids.change.tsv` that appends **one row per genome** containing the first FASTA record’s ID **before** (raw input) vs **after** (cleaned FASTA). This is only appended once per genome unless you delete `results/logs/protein_ids.change/<genome>.done`.

---

## Manifest (`proteomes.tsv`)

The pipeline is driven by a TSV manifest. Minimum required columns are:

- **`genome`**: the genotype/sample ID used everywhere in outputs
- **`original_file`**: the raw protein FASTA filename (or a path)
- **`primary_rule`**: rule for selecting and renaming primary/longest isoform

### `primary_rule` definitions (current)

- **0**: Keep `record.id` (first token); no isoform collapsing
- **1**: Use `locus=<...>` from header as the gene ID (Phytozome)
- **2**: Collapse by `record.id.split(".")[0]`
- **3**: Collapse by `record.id.split(".")[-2]`
- **4**: Collapse by `gene:<...>` token in header (Ensembl)
- **5**: Collapse by `record.id.split("-")[0]`
- **6**: Map `protein_id` to `gene` using an inferred GFF filename next to the FASTA (NCBI)
* Keeps longest per locus if duplicates exist
---

## Reference resources

### DIAMOND databases

`config/config.yaml` points to prebuilt `*.dmnd` files:

- `Araport11.dmnd`
- `IRGSP-1.0.dmnd`

To rebuild:

```bash
diamond makedb --in <reference_proteins.fasta> --db <name>
```

## Quality Control (QC)

The workflow includes some QC validation of protein sequences during cleaning:

- **Invalid characters**: Removed or sequences skipped
- **Ambiguous amino acids**: Normalized (B/U/Z → X) if <50% ambiguous, discarded if >50% ambiguous
- **Corrupted sequences**: Detected and skipped (empty, suspiciously long, or repetitive patterns)