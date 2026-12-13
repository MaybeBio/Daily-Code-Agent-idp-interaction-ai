#!/usr/bin/env python3
"""Demonstrate what identifies displacement in a fixed one-dimensional box."""

from fractions import Fraction
from math import ceil, floor


def compatible_images(wrapped_difference, box_length, displacement_bound):
    """Return the integer range allowed by an independent absolute bound."""
    return (
        ceil((-displacement_bound - wrapped_difference) / box_length),
        floor((displacement_bound - wrapped_difference) / box_length),
    )


def diagnose(wrapped, box_length, *, images=None, displacement_bound=None):
    """Classify two frames; with no extra evidence return the lattice offset."""
    start, end = map(Fraction, wrapped)
    box_length = Fraction(box_length)
    if box_length <= 0 or not (0 <= start < box_length and 0 <= end < box_length):
        raise ValueError("Expected a positive box length and wrapped positions in [0, L)")
    raw = end - start
    bound = Fraction(displacement_bound) if displacement_bound is not None else None
    if bound is not None and bound < 0:
        raise ValueError("The independent displacement bound must be nonnegative")

    if images is not None:
        first, last = images
        if not all(isinstance(image, int) for image in images):
            raise ValueError("Image indices must be integers")
        displacement = raw + box_length * (last - first)
        if bound is not None and abs(displacement) > bound:
            return "conflicting-evidence", (displacement,)
        return "from-images", (displacement,)

    if bound is None:
        return "ambiguous", (raw,)
    first, last = compatible_images(raw, box_length, bound)
    if first > last:
        return "conflicting-evidence", ()
    if first == last:
        return "unique-under-bound", (raw + first * box_length,)
    return "ambiguous", (raw + first * box_length, raw + last * box_length)


def main():
    box_length = 10
    crossing = ("9.75", "0.25")
    cases = [
        ("Trusted image flags", crossing, {"images": (0, 1)}, "from-images", ("0.50",)),
        ("Same wrapped coordinates alone", crossing, {}, "ambiguous", ("-9.50",)),
        ("Same data with an independent bound of 0.75", crossing, {"displacement_bound": "0.75"},
         "unique-under-bound", ("0.50",)),
        ("Small raw difference between two frames", ("1", "1.25"), {}, "ambiguous", ("0.25",)),
        ("The bound allows a half-box tie", ("2", "7"), {"displacement_bound": "5"}, "ambiguous", ("-5", "5")),
        ("Independent evidence disagrees", crossing, {"images": (0, 1), "displacement_bound": "0.25"},
         "conflicting-evidence", ("0.50",)),
    ]
    for label, wrapped, evidence, expected_status, expected_values in cases:
        status, values = diagnose(wrapped, box_length, **evidence)
        if (status, values) != (expected_status, tuple(map(Fraction, expected_values))):
            raise AssertionError(f"{label}: {status}, {values}")
        formatted = ", ".join(f"{float(value):+.2f}" for value in values)
        if not evidence:
            formatted = f"dx = {formatted} + {box_length}*k, k is any integer"
        print(f"{label}  {status}  {formatted}")


if __name__ == "__main__":
    main()
