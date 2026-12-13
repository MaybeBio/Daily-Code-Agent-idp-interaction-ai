"""Exercise ensemble and output choices for a synthetic model liquid."""

def ensemble(control):
    return {"fixed temperature and volume": "NVT", "fixed temperature and pressure": "NPT"}[control]


def sample_interval(timestep_ps, stride):
    return timestep_ps * stride


def missing_fields(method, fields):
    """Check the toy inventory without interpreting the field values."""
    requirements = {
        "Einstein": {"continuous_positions", "particle_ids", "times"},
        "VACF": {"velocities", "particle_ids", "times"},
        "shear viscosity": {"pressure_shear", "times"},
    }
    return requirements[method] - fields


def main():
    at_pressure = ensemble("fixed temperature and pressure")
    at_volume = ensemble("fixed temperature and volume")
    interval = sample_interval(0.002, 500)
    recorded = {"continuous_positions", "particle_ids", "times"}
    assert (at_pressure, at_volume, interval) == ("NPT", "NVT", 1.0)
    assert missing_fields("Einstein", recorded) == set()
    assert missing_fields("VACF", recorded) == {"velocities"}
    assert missing_fields("shear viscosity", recorded) == {"pressure_shear"}
    print("Fixed T and P -> NPT; fixed T and V -> NVT")
    print("0.002 ps timestep, 500-step stride -> 1.0 ps sample interval")
    print("MSD field inventory passes; displacement and fit remain unverified")
    print("VACF lacks velocities; shear viscosity lacks shear pressure")


if __name__ == "__main__":
    main()
