# SECB3103 Bioinformatics II — Assessments Portfolio

- **Student Name:** Lee Hui Zhen
- **Matric Number:** A24CS0259
- **GitHub Repository:** https://github.com/LeeHuiZhen/SECB3103-Assessments-LEE_HUI_ZHEN

## Project Overview
This Streamlit web application integrates all lab exercises and assignments for **SECB3103 Bioinformatics II**:

- **Lab 1 (`pages/lab1-LEE_HUI_ZHEN.py`):** NCBI/UniProt protein sequence retrieval and physicochemical property calculation.
- **Lab 2 (`pages/lab2-LEE_HUI_ZHEN.py`):** Custom Needleman-Wunsch (global) and Smith-Waterman (local) pairwise sequence alignment.
- **Assignment 1 (`pages/assignment1-LEE_HUI_ZHEN.py`):** Investigating protein connectivity vs. evolutionary conservation using seed protein **GSK3B** (21-protein, 78-edge PPI network from STRING, pure-Python Centre-Star MSA and Shannon entropy conservation, and NetworkX centrality + Spearman correlation analysis).
- **Lab: Sequence Matching (`pages/sequence_matching-LEE_HUI_ZHEN.py`):** Three-tab read-matching module (Genome, Matching, Report) that fetches reference genomes (e.g., *Escherichia phage lambda* `NC_001416.1` and *phiX174* `NC_001422.1`) from NCBI E-utilities, matches uploaded FASTQ reads on both forward and reverse-complement strands using pure-Python Naive and Boyer-Moore (bad character rule) algorithms, visualizes read alignments, compares execution times, and exports per-read results as CSV.

## Repository Structure
- `app.py` — Main Streamlit landing page and module navigation
- `ui_theme.py` — Shared theme, layout, and styling helpers
- `pages/` — Lab 1, Lab 2, Assignment 1, and Sequence Matching Streamlit pages
- `pipeline/a1/` — Assignment 1 data retrieval (`fetch_data.py`), MSA & conservation (`msa_conservation.py`), and network centrality (`network_analysis.py`) modules
- `data/a1/` — Pre-cached STRING/UniProt datasets, FASTA families, and computed JSON/CSV results
- `requirements.txt` — Python dependencies

## How to Run Locally
```bash
pip install -r requirements.txt
streamlit run app.py
