#!/usr/bin/env python3
"""Compare predicted local HBB mRNA structures for selected variants."""
from __future__ import annotations

import argparse
import csv
import os
import re
from pathlib import Path
from typing import Dict, Tuple

from Bio import Entrez, SeqIO

ROOT = Path(__file__).resolve().parents[1]
VARIANT_FILE = ROOT / "data" / "variants.csv"
RESULTS = ROOT / "results"
ACCESSION = "NM_000518.5"
WINDOW_SIZE = 101


def parse_c_position(hgvs_c: str) -> int:
    """Return the coding position from a simple HGVS substitution."""
    match = re.fullmatch(r"c\.(\d+)([ACGT])>([ACGT])", hgvs_c)
    if not match:
        raise ValueError(f"Unsupported HGVS coding substitution: {hgvs_c}")
    position = int(match.group(1))
    if position < 1:
        raise ValueError(f"Coding position must be positive: {hgvs_c}")
    return position


def fetch_reference(email: str):
    Entrez.email = email
    with Entrez.efetch(db="nuccore", id=ACCESSION, rettype="gb", retmode="text") as handle:
        record = SeqIO.read(handle, "genbank")
    cds_features = [f for f in record.features if f.type == "CDS"]
    if not cds_features:
        raise RuntimeError("No CDS feature found in the retrieved RefSeq record.")
    cds_start = int(cds_features[0].location.start)
    transcript = str(record.seq).upper().replace("T", "U")
    return record, transcript, cds_start


def apply_substitution(transcript: str, cds_start: int, hgvs_c: str,
                       ref_dna: str, alt_dna: str) -> Tuple[str, int]:
    """Apply one HGVS c. substitution; return mutated RNA and 0-based transcript index."""
    c_pos = parse_c_position(hgvs_c)
    match = re.fullmatch(r"c\.(\d+)([ACGT])>([ACGT])", hgvs_c)
    hgvs_ref, hgvs_alt = match.group(2), match.group(3)

    ref_dna = ref_dna.upper()
    alt_dna = alt_dna.upper()

    if ref_dna != hgvs_ref or alt_dna != hgvs_alt:
        raise ValueError(
            f"HGVS alleles in {hgvs_c} do not match CSV ref/alt: "
            f"{ref_dna}>{alt_dna}"
        )

    if len(ref_dna) != 1 or len(alt_dna) != 1 or ref_dna == alt_dna:
        raise ValueError("Only single-nucleotide substitutions are supported.")

    idx = cds_start + c_pos - 1
    expected = ref_dna.replace("T", "U")
    alternate = alt_dna.replace("T", "U")
    if idx < 0 or idx >= len(transcript):
        raise ValueError(f"{hgvs_c} maps outside the retrieved transcript.")
    observed = transcript[idx]
    if observed != expected:
        raise ValueError(
            f"Reference mismatch for {hgvs_c}: expected {expected}, found {observed}. "
            "Check transcript version and HGVS mapping."
        )
    mutated = transcript[:idx] + alternate + transcript[idx + 1:]
    return mutated, idx


def local_window(sequence: str, variant_index: int, window_size: int = WINDOW_SIZE) -> str:
    """Extract a fixed-size window centered on the variant where possible."""
    if not sequence:
        raise ValueError("Sequence cannot be empty.")
    if not 0 <= variant_index < len(sequence):
        raise ValueError("Variant index is outside the sequence.")
    if window_size < 3:
        raise ValueError("Window size must be at least 3.")
    half = window_size // 2
    start = max(0, variant_index - half)
    end = min(len(sequence), start + window_size)
    start = max(0, end - window_size)
    return sequence[start:end]


def fold(sequence: str) -> Tuple[str, float]:
    import RNA
    fc = RNA.fold_compound(sequence)
    structure, mfe = fc.mfe()
    return structure, float(mfe)


def read_variants():
    with VARIANT_FILE.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def run(email: str):
    RESULTS.mkdir(exist_ok=True)
    record, reference, cds_start = fetch_reference(email)

    fasta_path = RESULTS / "reference_transcript.fasta"
    with fasta_path.open("w", encoding="utf-8") as out:
        out.write(f">{ACCESSION} {record.description}\n")
        for i in range(0, len(reference), 70):
            out.write(reference[i:i+70] + "\n")

    rows = []
    structure_lines = [f"Reference accession: {ACCESSION}", f"Transcript length: {len(reference)} nt"]
    for var in read_variants():
        mutated, idx = apply_substitution(
            reference, cds_start, var["hgvs_c"], var["ref"], var["alt"]
        )
        ref_window = local_window(reference, idx)
        alt_window = local_window(mutated, idx)
        ref_structure, ref_mfe = fold(ref_window)
        alt_structure, alt_mfe = fold(alt_window)
        import RNA
        bp_distance = int(RNA.bp_distance(ref_structure, alt_structure))

        rows.append({
            "variant_id": var["variant_id"],
            "hgvs_c": var["hgvs_c"],
            "clinical_label": var["clinical_label"],
            "transcript_position_1based": idx + 1,
            "window_length_nt": len(ref_window),
            "reference_mfe_kcal_mol": f"{ref_mfe:.2f}",
            "alternate_mfe_kcal_mol": f"{alt_mfe:.2f}",
            "delta_mfe_kcal_mol": f"{(alt_mfe-ref_mfe):.2f}",
            "base_pair_distance": bp_distance,
            "reference_structure": ref_structure,
            "alternate_structure": alt_structure,
        })
        structure_lines.extend([
            "",
            f"## {var['variant_id']} ({var['hgvs_c']})",
            f"Reference window: {ref_window}",
            f"Reference structure: {ref_structure} ({ref_mfe:.2f} kcal/mol)",
            f"Alternate window:  {alt_window}",
            f"Alternate structure: {alt_structure} ({alt_mfe:.2f} kcal/mol)",
            f"Base-pair distance: {bp_distance}",
        ])

    with (RESULTS / "variant_structure_results.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    (RESULTS / "structures.txt").write_text("\n".join(structure_lines) + "\n", encoding="utf-8")
    print(f"Reference: {ACCESSION} ({len(reference)} nt)")
    print(f"Variants analysed: {len(rows)}")
    print(f"Results written to: {RESULTS}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--email", default=os.environ.get("NCBI_EMAIL"))
    args = parser.parse_args()
    if not args.email:
        parser.error("Provide --email or set NCBI_EMAIL.")
    run(args.email)


if __name__ == "__main__":
    main()
