"""The standard 20-letter amino-acid alphabet.

Real reviewed proteins do contain other letters (P49908 carries 10
selenocysteines, U). localCIDER raises SequenceException on them and PScore
silently emits nothing, so every group that feeds those tools pre-checks
the alphabet and skips its panel with a stated reason instead of crashing
or silently vanishing.
"""

STANDARD_AAS = frozenset("ACDEFGHIKLMNPQRSTVWY")


def nonstandard_residues(sequence: str):
    """Sorted list of residues outside the standard alphabet (empty if clean)."""
    return sorted(set(sequence) - STANDARD_AAS)
