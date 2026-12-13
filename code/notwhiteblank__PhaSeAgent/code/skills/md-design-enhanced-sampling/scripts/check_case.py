"""Exercise route selection for a synthetic slow process."""

def choose_route(*, goal, reversible_trials, orthogonal_agreement, window_path):
    if goal == "physical kinetics":
        return "require a kinetics-preserving protocol"
    if reversible_trials:
        return "assess unbiased sampling"
    if not orthogonal_agreement:
        return "revisit the candidate CV"
    if window_path:
        return "pilot umbrella windows"
    return "pilot metadynamics exploration"


def main():
    cases = [
        (("physical kinetics", False, True, True), "require a kinetics-preserving protocol"),
        (("equilibrium", True, False, False), "assess unbiased sampling"),
        (("equilibrium", False, False, True), "revisit the candidate CV"),
        (("equilibrium", False, True, True), "pilot umbrella windows"),
        (("equilibrium", False, True, False), "pilot metadynamics exploration"),
    ]
    for (goal, trials, agreement, path), expected in cases:
        route = choose_route(goal=goal, reversible_trials=trials, orthogonal_agreement=agreement, window_path=path)
        assert route == expected
        print(f"{goal}, reversible trials={trials}, orthogonal agreement={agreement}, path={path} -> {route}")


if __name__ == "__main__":
    main()
