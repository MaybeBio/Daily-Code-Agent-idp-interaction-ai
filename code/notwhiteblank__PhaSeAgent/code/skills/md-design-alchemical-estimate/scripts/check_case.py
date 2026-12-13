"""Verify the signs of a synthetic transfer cycle and an output contract."""


def transfer_from_decoupling(decouple_a, decouple_b):
    # A_coupled -> reference -> B_coupled
    return decouple_a - decouple_b


def missing(method, outputs):
    required = {
        "TI": {"state_labels", "dH_dlambda", "times"},
        "BAR": {"state_labels", "neighbor_cross_energies", "times"},
        "MBAR": {"state_labels", "cross_reduced_potentials", "times", "sample_counts"},
    }
    return required[method] - outputs


def main():
    # Same decoupled reference for A and B in this toy model.
    a_to_b = transfer_from_decoupling(6, 2)
    b_to_a = transfer_from_decoupling(2, 6)
    ti_output = {"state_labels", "dH_dlambda", "times"}
    assert (a_to_b, b_to_a) == (4, -4)
    assert missing("TI", ti_output) == set()
    assert missing("BAR", ti_output) == {"neighbor_cross_energies"}
    assert missing("MBAR", ti_output) == {"cross_reduced_potentials", "sample_counts"}
    print("Decoupling costs A=6, B=2 with common reference -> A to B = +4; reverse = -4")
    print("Derivative-only output meets the toy TI contract; BAR and MBAR need cross-state energies")


if __name__ == "__main__":
    main()
