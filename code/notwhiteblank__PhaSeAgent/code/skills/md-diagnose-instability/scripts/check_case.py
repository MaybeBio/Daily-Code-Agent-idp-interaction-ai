"""Bracket the first anomaly in synthetic pilot output."""

from math import isfinite


def locate(records, expected_count):
    for step, energy, force, count in records:
        if not (isfinite(energy) and isfinite(force)):
            return step, "nonfinite at initialization" if step == 0 else "nonfinite after stepping"
        if count != expected_count:
            return step, "particle count changed"
    return None, "no recorded anomaly"


def main():
    initial_failure = [(0, float("inf"), 1.0, 8)]
    coarse = [(0, -2.0, 1.5, 8), (1, -1.5, 4.0, 8), (2, float("nan"), 9.0, 8)]
    small_step = [(0, -2.0, 1.5, 8), (1, -1.9, 1.6, 8), (2, -1.8, 1.7, 8)]
    outflow = [(0, -2.0, 1.5, 8), (1, -1.9, 1.6, 7)]
    outcomes = [locate(rows, 8) for rows in (initial_failure, coarse, small_step, outflow)]
    assert outcomes == [(0, "nonfinite at initialization"), (2, "nonfinite after stepping"),
                        (None, "no recorded anomaly"), (1, "particle count changed")]
    for label, outcome in zip(("Initial failure", "Coarse pilot", "Smaller step", "Count check"), outcomes):
        print(f"{label}: {outcome}")
    print("The table localizes symptoms. Confirm boundaries and compare controls over matched physical time before assigning a cause.")


if __name__ == "__main__":
    main()
