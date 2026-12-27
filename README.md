# HBB RNA Variant Structure Analysis

**Track B – Disease-Associated RNA Variants**

**Student Researcher:** Salma Sabry

## 1. Research Question

Do selected disease-associated HBB coding variants alter the predicted local secondary structure and minimum free energy (MFE) of HBB mRNA compared with the reference transcript?

## 2. Background and Project Scope

The *HBB* gene encodes the beta-globin subunit of hemoglobin. Variants in this gene are associated with different hemoglobin disorders.

This project investigates whether selected disease-associated coding substitutions are accompanied by changes in predicted local RNA secondary structure.

The analysis uses the NCBI RefSeq transcript **NM_000518.5** as the reference sequence. For each selected variant, the pipeline checks the reference nucleotide, introduces the alternate nucleotide, extracts a local 101-nucleotide window, and predicts RNA secondary structure using ViennaRNA RNAfold.

**Scientific caution:** The analysis is computational and focuses on local 101-nucleotide RNA windows. Predicted structural changes do not prove altered RNA stability, splicing, translation, or disease causality. Protein-level effects and experimentally established variant consequences must be distinguished from RNA structure predictions.

## 3. Selected Variants

The variants are listed in `data/variants.csv` and are described using HGVS coding-DNA notation relative to the HBB transcript.

| Variant | HGVS coding change | Description |
|---|---|---|
| HbS | c.20A>T | Sickle cell disease-associated variant |
| HbE | c.79G>A | Hemoglobin E-associated variant |
| HBB c.48G>A | c.48G>A | Nonsense variant, p.Trp16Ter |

The pipeline verifies each reference nucleotide against NM_000518.5 before applying the substitution. The three reference alleles matched during validation.

## 4. Tools and Software

- **NCBI RefSeq / Entrez:** Retrieval of the public HBB reference transcript.
- **ClinVar:** Verification of variant records and clinical provenance.
- **Biopython:** Parsing GenBank records and manipulating nucleotide sequences.
- **ViennaRNA RNAfold:** Prediction of minimum-free-energy RNA secondary structures.
- **pytest:** Automated testing of pipeline functions.

## 5. Methods and Workflow

The computational workflow consists of the following steps:

1. Retrieve the HBB reference transcript NM_000518.5 from NCBI.
2. Parse the transcript sequence and identify the coding sequence coordinates.
3. Read the selected variants from `data/variants.csv`.
4. Map each coding variant to its corresponding transcript position.
5. Check that the reference nucleotide matches the nucleotide in the reference transcript.
6. Generate the alternate sequence by introducing the specified substitution.
7. Extract a local 101-nucleotide window around each variant.
8. Predict the reference and alternate RNA secondary structures using ViennaRNA.
9. Record the MFE values, MFE differences, dot-bracket structures, and base-pair distances.
10. Save the results and validation outputs in the `results/` directory.

## 6. How to Run the Project

The workflow is designed for Linux or Windows Subsystem for Linux (WSL).

### Step 1: Create the Conda environment

```bash
conda env create -f environment.yml
```

### Step 2: Activate the environment

```bash
conda activate hbb-rna
```

### Step 3: Run automated tests

```bash
pytest -v
```

The project test suite contains five automated tests. All five passed during the recorded project validation.

### Step 4: Set the NCBI contact email

```bash
export NCBI_EMAIL="your_email@example.com"
```

Replace the example with a valid contact email.

### Step 5: Run the pipeline

```bash
bash run.sh
```

Alternatively, run the Python entry point directly:

```bash
python src/run_pipeline.py --email "$NCBI_EMAIL"
```

The pipeline retrieves the reference transcript, analyzes the selected variants, and writes the output files to `results/`.

## 7. Results

The analysis successfully processed three selected HBB variants.

- Reference transcript: NM_000518.5
- Transcript length: 628 nucleotides
- Local analysis window: 101 nucleotides
- Reference allele validation: 3 out of 3 matched
- Automated tests: 5 out of 5 passed

The recorded RNA structure results were:

| Variant | Reference MFE | Alternate MFE | ΔMFE | Base-pair distance |
|---|---:|---:|---:|---:|
| HbS | -26.30 | -26.30 | 0.00 | 0 |
| HbE | -33.40 | -33.20 | +0.20 | 0 |
| HBB c.48G>A | -30.50 | -30.30 | +0.20 | 25 |

MFE values are reported in kcal/mol. ΔMFE is calculated as alternate MFE minus reference MFE.

The HbS and HbE substitutions did not change the predicted dot-bracket structure in their analyzed windows. The HBB c.48G>A substitution produced a nonzero base-pair distance and a difference in the predicted local structure.

These results describe computational predictions for the selected local windows and should not be interpreted as experimental evidence of biological function.

## 8. Output Files

The pipeline generates the following files:

- `results/reference_transcript.fasta` — retrieved reference transcript.
- `results/variant_structure_results.csv` — numerical results for all analyzed variants.
- `results/structures.txt` — reference and alternate local RNA sequences and predicted structures.
- `results/validation.txt` — transcript information, reference allele checks, and validation summary.

## 9. Reproducibility

The reference sequence is retrieved using its RefSeq accession rather than relying on a manually copied sequence.

The tested software environment included:

- Python 3.11.18
- Biopython 1.88
- ViennaRNA 2.8.0
- pytest 9.2.0
- NumPy 2.4.6

The `environment.yml` file specifies the main software dependencies. The `environment-lock.yml` file records the exported environment package versions to support reproducibility.

A valid NCBI contact email must be provided through the `NCBI_EMAIL` environment variable before running the pipeline.

## 10. Repository Structure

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

## 11. Data Sources and References

1. **NCBI RefSeq.** HBB reference transcript NM_000518.5.  
   https://www.ncbi.nlm.nih.gov/nuccore/NM_000518.5

2. **NCBI ClinVar.** HbS-associated variant, Variation ID 15333.  
   https://www.ncbi.nlm.nih.gov/clinvar/variation/15333/

3. **NCBI ClinVar.** HbE-associated variant, Variation ID 15161.  
   https://www.ncbi.nlm.nih.gov/clinvar/variation/15161/

4. **NCBI ClinVar.** HBB c.48G>A variant, Variation ID 38646.  
   https://www.ncbi.nlm.nih.gov/clinvar/variation/38646/

5. Lorenz, R. et al. (2011). ViennaRNA Package 2.0. *Algorithms for Molecular Biology*, 6, 26.  
   https://doi.org/10.1186/1748-7188-6-26

6. Biopython documentation.  
   https://biopython.org/

7. ViennaRNA documentation.  
   https://www.tbi.univie.ac.at/RNA/

## 12. Contributions

**Student Researcher: Salma Sabry**

- Defined the project research question and selected the HBB RNA variant analysis topic.
- Prepared the variant input data and project workflow.
- Set up the Linux/WSL computational environment and software dependencies.
- Executed the Python analysis pipeline and reviewed its generated outputs.
- Ran the automated tests and checked reference allele validation.
- Interpreted the computational findings and documented the project results.
- Maintained the project files and GitHub repository.

## AI Assistance and Academic Integrity

AI tools were used only for occasional clarification and troubleshooting during the project. The computational workflow, analysis execution, testing, and review of the results were carried out by the student. The student is responsible for the submitted work and its scientific interpretation. Computational predictions require experimental validation.
