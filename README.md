🧬 Comparative Evolutionary and Regulatory Analysis of TERT Across Mammals
📌 Project Overview

This project investigates the evolutionary conservation and promoter regulatory architecture of the TERT (Telomerase Reverse Transcriptase) gene across multiple mammalian species.

The workflow retrieves orthologous TERT sequences from Ensembl, performs protein alignment and phylogenetic reconstruction, and identifies conserved promoter motifs using MEME.

🎯 Objectives

Retrieve TERT orthologs across mammals

Compare protein evolution using multiple sequence alignment

Reconstruct phylogenetic relationships

Identify conserved regulatory motifs in TERT promoters

Build a fully reproducible Snakemake workflow

🔬 Methods
Ortholog Retrieval

Ensembl REST API

Longest protein isoform selection

Protein Analysis

Alignment: MAFFT

Phylogeny: FastTree (Maximum Likelihood)

Promoter Analysis

2kb upstream promoter extraction

Motif discovery using MEME

Workflow Management

Snakemake

Conda environment

📊 Results
Protein Phylogeny

TERT protein evolution follows expected mammalian phylogeny

Rodents cluster together

Human clusters with whale relative to rodents

Promoter Architecture

TERT promoters are GC-rich

No strong canonical TATA box detected

Conserved regulatory motifs identified across species

📁 Project Structure
workflow/
  Snakefile
  rules/
  scripts/

config/
  species.tsv

results/
  tables/
  phylogeny/
  motifs/
▶️ How To Run
conda activate telomerase-env
snakemake -s workflow/Snakefile --cores 8
📚 Tools Used

Python

Snakemake

MAFFT

FastTree

MEME Suite

Ensembl REST API

🚀 Future Directions

Expand species panel (long-lived vs short-lived mammals)

Lifespan correlation analysis

Motif gain/loss evolution analysis

Positive selection testing

📜 Citation

If using MEME:

Bailey & Elkan (1994), ISMB.

👨‍💻 Author

Deepak Sunkavalli
M.S. Bioinformatics & Computational Biology

