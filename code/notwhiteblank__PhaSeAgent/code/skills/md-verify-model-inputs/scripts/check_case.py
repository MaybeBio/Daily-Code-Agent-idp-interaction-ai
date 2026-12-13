"""Compare forces and energy conventions on one synthetic LJ pair."""

from math import isclose


def lj_at(separation, epsilon, sigma, cutoff, *, shifted=False):
    if separation >= cutoff:
        return 0.0, 0.0
    q6 = (sigma / separation) ** 6
    energy = 4 * epsilon * (q6 * q6 - q6)
    if shifted:
        qc6 = (sigma / cutoff) ** 6
        energy -= 4 * epsilon * (qc6 * qc6 - qc6)
    radial_force = 24 * epsilon * (2 * q6 * q6 - q6) / separation
    return energy, radial_force


def main():
    coordinates = [(20, 1.2), (10, 0.0)]
    topology_ids = (10, 20)
    by_id = dict(coordinates)
    ordered = tuple(by_id[atom] for atom in topology_ids)
    assert ordered == (0.0, 1.2)
    r = ordered[1] - ordered[0]
    base_energy, base_force = lj_at(r, 1.0, 1.0, 2.5)
    shifted_energy, shifted_force = lj_at(r, 1.0, 1.0, 2.5, shifted=True)
    _, mismatched_force = lj_at(r, 2.0, 1.0, 2.5, shifted=True)
    assert not isclose(base_energy, shifted_energy)
    assert isclose(base_force, shifted_force)
    assert isclose(mismatched_force, 2 * base_force)
    print(f"IDs 10, 20 map to {ordered} in topology order")
    print(f"Shifted-minus-base energy: {shifted_energy - base_energy:+.6f}; radial force agrees: {base_force:+.6f}")
    print(f"Doubling epsilon changes the radial force to {mismatched_force:+.6f}")


if __name__ == "__main__":
    main()
