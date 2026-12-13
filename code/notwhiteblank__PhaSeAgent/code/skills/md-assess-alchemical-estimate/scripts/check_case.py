"""Check estimator inputs and cycle closure on synthetic alchemical tables."""

from fractions import Fraction


def supports_table(sampled_evaluations, states):
    return bool(states) and all(states <= sampled_evaluations.get(state, set()) for state in states)


def bidirectional_neighbor_checks(sampled_evaluations, ordered_states):
    return [
        right in sampled_evaluations.get(left, set()) and left in sampled_evaluations.get(right, set())
        for left, right in zip(ordered_states, ordered_states[1:])
    ]


def overlap_sums_for_identical_states(counts):
    # Identical state distributions give each sample the same MBAR weight in each state.
    weight = Fraction(1, sum(counts))
    gram_entry = sum(counts) * weight**2
    rows = tuple(tuple(count * gram_entry for count in counts) for _ in counts)
    return tuple(map(sum, rows)), tuple(map(sum, zip(*rows)))


def main():
    states = {0, 1, 2}
    partial = {0: {0, 1}, 1: {0, 1, 2}, 2: {2}}
    complete = {state: states.copy() for state in states}
    assert bidirectional_neighbor_checks(partial, [0, 1, 2]) == [True, False]
    assert not supports_table(partial, states)
    assert supports_table(complete, states)
    row_sums, column_sums = overlap_sums_for_identical_states((1, 3))
    assert row_sums == (1, 1)
    assert column_sums == (Fraction(1, 2), Fraction(3, 2))
    # Directed legs A->B, B->C and C->A in a common energy unit.
    residual = sum((2.0, 3.0, -4.0))
    opposite_biases = sum((2.5, 2.5, -5.0))
    assert residual == 1.0 and opposite_biases == 0.0
    print("Neighbor data: BAR input for 0<->1; reverse input missing for 1<->2")
    print("Dense table: conventional all-state MBAR input check passes; overlap still needs checking")
    print(f"PyMBAR overlap with identical states and counts (1, 3): "
          f"row sums ({', '.join(map(str, row_sums))}); column sums ({', '.join(map(str, column_sums))})")
    print("Cycle residual +1 flags inconsistency. Offsetting edge errors can also give exact closure.")


if __name__ == "__main__":
    main()
