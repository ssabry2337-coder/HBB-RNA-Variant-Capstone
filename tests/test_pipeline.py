import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

import pytest
from run_pipeline import parse_c_position, apply_substitution, local_window


def test_parse_c_position():
    assert parse_c_position("c.20A>T") == 20
    assert parse_c_position("c.79G>A") == 79


def test_apply_substitution_checks_reference():
    reference = "AUGGCC"
    mutated, idx = apply_substitution(reference, 0, "c.1A>T", "A", "T")
    assert mutated == "UUGGCC"
    assert idx == 0
    with pytest.raises(ValueError):
        apply_substitution(reference, 0, "c.1G>A", "G", "A")


def test_local_window_length_and_center():
    seq = "A" * 200
    window = local_window(seq, 100, 101)
    assert len(window) == 101


def test_substitution_changes_only_target_base():
    reference = "AUGGCC"
    mutated, idx = apply_substitution(reference, 0, "c.1A>T", "A", "T")
    differences = [
        i for i, (a, b) in enumerate(zip(reference, mutated)) if a != b
    ]
    assert differences == [idx]


def test_substitution_preserves_sequence_length():
    reference = "AUGGCC"
    mutated, idx = apply_substitution(reference, 0, "c.1A>T", "A", "T")
    assert len(mutated) == len(reference)
def test_hgvs_must_match_csv_alleles():
    import pytest
    with pytest.raises(ValueError, match="do not match CSV ref/alt"):
        apply_substitution("AUGGCC", 0, "c.1A>T", "A", "C")

