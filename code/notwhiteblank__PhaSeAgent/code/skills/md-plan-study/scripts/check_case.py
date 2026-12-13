"""Route goals to scientific owners and data contracts for a toy study."""


def plan(goal):
    choices = {
        "density at specified T and P": ("md-design-dynamics", {"mass", "volume", "time"}),
        "self-diffusion from Einstein MSD": ("md-estimate-transport", {"continuous_positions", "ids", "time"}),
        "slow equilibrium free-energy profile": ("md-design-enhanced-sampling", {"cv", "time", "bias_if_used"}),
        "alchemical free-energy difference": ("md-design-alchemical-estimate", {"state_labels", "time", "estimator_inputs"}),
    }
    return choices[goal]


def main():
    baseline = {"mass", "volume", "time"}
    density = plan("density at specified T and P")
    diffusion = plan("self-diffusion from Einstein MSD")
    assert density[1] - baseline == set()
    assert diffusion[1] - baseline == {"continuous_positions", "ids"}
    assert plan("slow equilibrium free-energy profile")[0] == "md-design-enhanced-sampling"
    assert plan("alchemical free-energy difference")[0] == "md-design-alchemical-estimate"
    print(f"Density -> {density[0]}; mass and volume series present")
    print(f"Einstein self-diffusion -> {diffusion[0]}; missing continuous_positions and ids in the proposed export")
    print("Slow equilibrium profile and alchemical comparison have distinct design owners")


if __name__ == "__main__":
    main()
