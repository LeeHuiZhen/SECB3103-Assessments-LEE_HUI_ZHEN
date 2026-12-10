# SECB3103 Bioinformatics II — Assessments Portfolio

- **Student Name:** Lee Hui Zhen
- **Matric Number:** A24CS0259
- **GitHub Repository:** https://github.com/LeeHuiZhen/SECB3103-Assessments-LEE_HUI_ZHEN

## Project Overview
This Streamlit web application integrates all lab exercises and assignments for **SECB3103 Bioinformatics II**:

- **Lab 1 (`pages/lab1-LEE_HUI_ZHEN.py`):** NCBI sequence retrieval and physicochemical property calculation.
- **Lab 2 (`pages/lab2-LEE_HUI_ZHEN.py`):** Custom Needleman-Wunsch (global) and Smith-Waterman (local) pairwise sequence alignment.
- **Assignment 1 (`pages/assignment1-LEE_HUI_ZHEN.py`):** Investigating protein connectivity vs. evolutionary conservation using seed protein **GSK3B** (21-protein, 78-edge PPI network from STRING, pure-Python Centre-Star MSA and Shannon entropy conservation, and NetworkX centrality + Spearman correlation analysis).

## Repository Structure
- `app.py` — Main Streamlit landing page and module navigation
- `ui_theme.py` — Shared theme, layout, and styling helpers
- `pages/` — Lab 1, Lab 2, and Assignment 1 Streamlit pages
- `pipeline/a1/` — Assignment 1 data retrieval (`fetch_data.py`), MSA & conservation (`msa_conservation.py`), and network centrality (`network_analysis.py`) modules
- `data/a1/` — Pre-cached STRING/UniProt datasets, FASTA families, and computed JSON/CSV results
- `requirements.txt` — Python dependencies

## How to Run Locally (Offline-Ready)
All API datasets and computed alignment/network results are pre-cached under `data/a1/`, so the app runs without internet access:

```bash
pip install -r requirements.txt
streamlit run app.py
```
