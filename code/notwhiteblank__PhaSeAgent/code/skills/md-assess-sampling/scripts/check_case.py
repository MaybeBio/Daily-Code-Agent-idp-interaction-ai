"""Compare conditional block statistics and state coverage for synthetic traces."""

from statistics import mean, stdev
from math import isclose, sqrt


def block_summary(values, width):
    means = [mean(values[i:i + width]) for i in range(0, len(values) - width + 1, width)]
    if len(means) < 2:
        raise ValueError("Need at least two complete blocks for this diagnostic")
    return len(means), stdev(means) / sqrt(len(means))


def main():
    trace = [0.0] * 4 + [1.0] * 4 + [0.0] * 4 + [1.0] * 4
    short, err_short = block_summary(trace, 1)
    long, err_long = block_summary(trace, 4)
    assert short == 16 and long == 4
    assert isclose(err_short, 0.12909944487358055)
    assert isclose(err_long, 0.28867513459481287)

    starts = [
        {"states": ["A"] * 8, "ancestor": "checkpoint-A"},
        {"states": ["B"] * 8, "ancestor": "independent-B"},
    ]
    assert set(starts[0]["states"]).isdisjoint(starts[1]["states"])
    branch_ancestry = {"branch-1": "checkpoint-A", "branch-2": "checkpoint-A"}
    assert len(set(branch_ancestry.values())) == 1
    print(f"Conditional SEM, block width 1: {err_short:.4f} ({short} blocks)")
    print(f"Conditional SEM, block width 4: {err_long:.4f} ({long} blocks)")
    print("A-only and B-only replicates disagree on state occupancy despite flat traces")
    print("Two checkpoint branches retain shared ancestry")


if __name__ == "__main__":
    main()
