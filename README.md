# HBB RNA Variant Structure Analysis

**Track B – Disease-associated RNA variants**

## Research Question

Do selected disease-associated HBB coding variants alter the predicted local secondary structure and minimum free energy (MFE) of the HBB mRNA sequence compared with the reference transcript?

## Scope and Scientific Caution

This project compares computational predictions for short local RNA windows around selected variants. RNAfold predictions are not experimental evidence and do not establish disease causality. Known protein-level or splicing effects of HBB variants must be distinguished from predicted local RNA-structure changes.

## Selected Variants

The variant table is `data/variants.csv`. Variants are expressed relative to RefSeq transcript **NM_000518.5** using HGVS coding-DNA positions.

The pipeline checks the reference nucleotide before applying each substitution and stops if the reference allele does not match.

## Tools

- **NCBI RefSeq / Entrez:** Retrieve the public HBB reference transcript.
- **ClinVar:** Verify clinical classifications and variant provenance.
- **Biopython:** Parse GenBank records and manipulate nucleotide sequences.
- **ViennaRNA RNAfold:** Predict minimum-free-energy local RNA secondary structures.
- **pytest:** Run automated validation tests.

## Run (Linux / WSL)

### 1. Create the environment

```bash
conda env create -f environment.yml
conda activate hbb-rna
```

### 2. Run automated tests

```bash
pytest -q
```

The current test suite contains five tests, all of which passed during project validation.

### 3. Run the pipeline

Set your NCBI contact email:

```bash
export NCBI_EMAIL="your_email@example.com"
```

Run:

```bash
bash run.sh
```

Alternatively:

```bash
python src/run_pipeline.py --email "$NCBI_EMAIL"
```

## Outputs

The pipeline generates:

- `results/reference_transcript.fasta`
- `results/variant_structure_results.csv`
- `results/structures.txt`
- `results/validation.txt`

The CSV file reports variant identifiers, transcript positions, reference and alternate MFE values, MFE differences, and base-pair distances.

The `structures.txt` file contains local reference and alternate RNA windows and their predicted dot-bracket structures.

The `validation.txt` file records reference-allele checks against the NCBI transcript.

## Reproducibility

The reference sequence is retrieved using its RefSeq accession rather than a manually copied sequence.

The tested environment used:

- Python 3.11.18
- Biopython 1.88
- ViennaRNA 2.8.0
- pytest 9.2.0
- NumPy 2.4.6

The `environment.yml` file specifies the required software packages. The `environment-lock.yml` file records the exported environment package versions to support reproducibility.

NCBI Entrez requires a valid contact email. Set the `NCBI_EMAIL` environment variable before running the pipeline.

## Repository Structure

```text
HBB-RNA-Variant-Capstone/
├── data/
│   └── variants.csv
├── results/
│   ├── reference_transcript.fasta
│   ├── structures.txt
│   ├── validation.txt
│   └── variant_structure_results.csv
├── src/
│   └── run_pipeline.py
├── tests/
│   └── test_pipeline.py
├── .gitignore
├── LICENSE
├── README.md
├── environment.yml
├── environment-lock.yml
└── run.sh
```

## Data Sources

- NCBI RefSeq: https://www.ncbi.nlm.nih.gov/nuccore/NM_000518.5
- ClinVar HbS: https://www.ncbi.nlm.nih.gov/clinvar/variation/15333/
- ClinVar HbE: https://www.ncbi.nlm.nih.gov/clinvar/variation/15161/
- ClinVar HBB c.48G>A: https://www.ncbi.nlm.nih.gov/clinvar/variation/38646/

## AI Assistance

AI-assisted tools were used during parts of the project development and documentation. The project code, computational outputs, data sources, and interpretations were reviewed and tested by the student. AI assistance does not replace independent scientific verification or experimental validation.
