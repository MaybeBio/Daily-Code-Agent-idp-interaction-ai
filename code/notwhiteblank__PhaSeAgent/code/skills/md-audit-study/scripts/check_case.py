"""Audit each claim against evidence from a synthetic record inventory."""


def missing_for_claim(claim, evidence):
    checks = {
        "local structure": {"matched_topology", "same_frame_box"},
        "within-segment displacement": {"stable_ids", "continuous_coordinates"},
        "cross-segment MSD": {"stable_ids", "continuous_coordinates", "verified_seam", "physical_time"},
    }
    return checks[claim] - evidence


def main():
    initial = {"matched_topology", "same_frame_box", "stable_ids", "physical_time"}
    reexport = initial | {"continuous_coordinates"}
    assert missing_for_claim("local structure", initial) == set()
    assert missing_for_claim("within-segment displacement", initial) == {"continuous_coordinates"}
    assert missing_for_claim("within-segment displacement", reexport) == set()
    assert missing_for_claim("cross-segment MSD", reexport) == {"verified_seam"}
    assert missing_for_claim("cross-segment MSD", reexport | {"verified_seam"}) == set()
    print("Original export: local structure evidence available; displacement needs continuous coordinates")
    print("After re-export: within-segment displacement evidence available; cross-segment MSD needs a verified seam")
    print("Passing these input gates does not establish estimator convergence or uncertainty")


if __name__ == "__main__":
    main()
