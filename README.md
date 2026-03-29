# Genomic Variant Database

A Python and SQLite genomic variant database that stores, searches
and analyzes disease-causing genetic variants.
Built as Phase 2 - Project 4 of my bioinformatics-to-tech portfolio.

## What is this project?

Every person's DNA has small differences called variants or SNPs.
This database stores these variants and links them to diseases,
just like real clinical genetics labs use ClinVar and dbSNP.

## Features
- SQLite database to store genomic variants
- Add, search and delete variants
- Filter by clinical significance, chromosome or frequency
- Import variants from VCF files (industry standard format)
- Export results to CSV for further analysis
- Visualize variant statistics with 4 charts
- 15 real disease variants pre-loaded as sample data

## Sample Variants Included

BRCA1 — Breast cancer (Pathogenic)
BRCA2 — Breast and ovarian cancer (Pathogenic)
KRAS  — Colorectal cancer (Pathogenic)
TP53  — Multiple cancers (Pathogenic)
CFTR  — Cystic fibrosis, F508del (Pathogenic)
HBB   — Sickle cell anemia, HbS (Pathogenic)
EGFR  — Lung cancer (Pathogenic)
F8    — Hemophilia A (Pathogenic)
MTHFR — Cardiovascular disease (Likely benign)
COMT  — Psychiatric disorders (Uncertain significance)

## Database Results
Total variants stored  : 25
Pathogenic variants    : 9
Benign variants        : 1
Uncertain significance : 2
VCF variants imported  : 10

## Tech Stack
- Python 3.13
- SQLite3
- Matplotlib
- CSV
- Git + GitHub

## Usage
python variant_db.py

Menu options:
1. View all variants
2. Add a new variant
3. Search variants
4. Filter variants
5. Delete a variant
6. Import VCF file
7. Load sample data
8. Export to CSV
9. Visualize statistics
0. Exit

## Project Roadmap
- Phase 2 Project 1 - Sequence Alignment Tool - Done
- Phase 2 Project 2 - Gene Expression Analysis - Done
- Phase 2 Project 3 - Protein Structure Analyzer - Done
- Phase 2 Project 4 - Genomic Variant Database - Done
- Phase 2 Project 5 - Disease Prediction ML - Coming soon

## Author
Padma Shree Jena
Bioinformatics + Tech Enthusiast | Python | R | Bash
GitHub: https://github.com/Paddu2006

## License
MIT License
