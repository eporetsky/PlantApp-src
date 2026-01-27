# Microbiome Analysis Pipeline

This repository contains workflows for 16S rRNA amplicon sequencing analysis, including DADA2-based ASV inference and closed reference database construction. This analysis workflow is used to generate the microbiome data available on the [PlantApp.org microbiome page](https://www.plantapp.org/) (beta version), provided as part of the open source plant genomics platform and working towards following FAIR (Findable, Accessible, Interoperable, and Reusable) principles.

## Installation

Create the conda environment:

```bash
conda env create -n dada -f environment.yml
conda activate dada
```

## Repository Overview

### Main Workflow
The main repository contains DADA2-based microbiome analysis scripts for processing 16S rRNA sequencing data through quality control, ASV inference, taxonomic assignment, and differential abundance analysis.

### VSEARCH: Closed Reference Database Creation
The `VSEARCH/` directory contains scripts to build a closed reference database from multiple preprocessed microbiome datasets. The workflow consolidates ASV sequences from multiple experiments, removes redundancy through dereplication and clustering, and creates a searchable vsearch UDB database for closed-reference mapping. See `VSEARCH/README.md` for detailed usage instructions.
