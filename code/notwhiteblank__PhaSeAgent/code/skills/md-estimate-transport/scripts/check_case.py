"""Calculate illustrative transport diagnostics from fabricated series."""

from math import isclose


def diffusion_from_slope(start, end, dimensions):
    t0, msd0 = start
    t1, msd1 = end
    return (msd1 - msd0) / (t1 - t0) / (2 * dimensions)


def trapezoid_integral(points):
    return sum((t1 - t0) * (c0 + c1) / 2
               for (t0, c0), (t1, c1) in zip(points, points[1:]))


def main():
    early = diffusion_from_slope((0, 0), (1, 0.6), 3)
    middle = diffusion_from_slope((2, 2.4), (4, 4.8), 3)
    late = diffusion_from_slope((4, 4.8), (6, 7.2), 3)
    assert all(isclose(a, b) for a, b in zip((early, middle, late), (0.1, 0.2, 0.2)))
    vacf = [(0, 3.0), (1, 0.0), (2, -0.6), (3, -0.6)]
    early_integral = trapezoid_integral(vacf[:2]) / 3
    later_integral = trapezoid_integral(vacf) / 3
    assert isclose(early_integral, 0.5) and isclose(later_integral, 0.2)
    print(f"3D MSD endpoint-slope diagnostic: early={early:.2f}, middle={middle:.2f}, late={late:.2f}")
    print(f"3D dot-product VACF integral: early={early_integral:.2f}, through negative tail={later_integral:.2f}")
    print("Both examples expose window sensitivity. These synthetic values are not converged transport estimates.")


if __name__ == "__main__":
    main()
