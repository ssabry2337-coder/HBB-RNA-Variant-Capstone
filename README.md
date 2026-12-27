# HBB RNA Variant Structure Analysis

**Track B – Disease-associated RNA variants**

## Research question
Do selected disease-associated HBB coding variants alter the predicted local secondary structure and minimum free energy (MFE) of the HBB mRNA sequence compared with the reference transcript?

## Scope and scientific caution
This project compares computational predictions for short local RNA windows around selected variants. RNAfold predictions are not experimental evidence and do not establish disease causality. Some HBB variants have known protein-level or splicing effects; those established effects must be distinguished from any predicted local RNA-structure changes.

## Selected variants
The variant table is `data/variants.csv`. Variants are expressed relative to RefSeq transcript **NM_000518.5** using HGVS coding-DNA positions. The pipeline checks the reference nucleotide before applying each substitution; it stops if the reference allele does not match.

## Tools
- NCBI RefSeq / Entrez: retrieve the public HBB reference transcript.
- ClinVar: verify clinical classifications and provenance of variants.
- Biopython: parse GenBank records and manipulate nucleotide sequences.
- ViennaRNA RNAfold: predict minimum-free-energy local secondary structures.
- pytest: automated validation tests.

## Run (Linux / WSL)
Create the environment:
```bash
conda env create -f environment.yml
conda activate hbb-rna
```
Run the tests:
```bash
pytest -q
```
Run the pipeline:
```bash
export NCBI_EMAIL="your_email@example.com"
bash run.sh
```
Or:
```bash
python src/run_pipeline.py --email "$NCBI_EMAIL"
```

## Outputs
The pipeline creates:
- `results/reference_transcript.fasta`
- `results/variant_structure_results.csv`
- `results/structures.txt`
- `results/validation.txt`

The CSV reports variant identifiers, transcript positions, reference and alternate MFE values, MFE differences, and base-pair distances. The structures.txt file contains the local reference and alternate RNA windows and their predicted dot-bracket structures. The validation.txt file records reference-allele checks against the NCBI transcript.

## Reproducibility
The reference sequence is retrieved by accession (not by a manually copied sequence). The pipeline records the accession and variant table. The tested environment used Python 3.11.18, Biopython 1.88, ViennaRNA 2.8.0, pytest 9.2.0, and NumPy 2.4.6. The environment-lock.yml file records the installed package versions for reproducibility. Keep the generated outputs and software versions with the final report. NCBI Entrez requires a valid contact email; set `NCBI_EMAIL`.

## Suggested GitHub repository structure
```text
HBB_RNA_Variant_Capstone/
├── data/variants.csv
├── src/run_pipeline.py
├── tests/test_pipeline.py
├── results/
├── environment.yml
├── run.sh
├── README.md
└── LICENSE
```

## Data sources
- NCBI RefSeq: https://www.ncbi.nlm.nih.gov/nuccore/NM_000518.5
- ClinVar HbS: https://www.ncbi.nlm.nih.gov/clinvar/variation/15333/
- ClinVar HbE: https://www.ncbi.nlm.nih.gov/clinvar/variation/15161/
- ClinVar HBB c.48G>A: https://www.ncbi.nlm.nih.gov/clinvar/variation/38646/

## AI assistance
AI-assisted development was used to draft parts of the workflow and documentation. All code, retrieved records, classifications, and results must be run and independently checked before submission. Update this statement to match the actual work performed.
