"""Classify synthetic restart boundaries using lineage and frame witnesses."""

from dataclasses import dataclass


@dataclass(frozen=True)
class Frame:
    step: int
    time_ps: float
    witness: str


def seam(previous, next_frame, *, checkpoint_matches, stride):
    if not checkpoint_matches:
        return "lineage unverified"
    if next_frame.step == previous.step:
        return "duplicate boundary" if next_frame == previous else "inconsistent overlap"
    if next_frame.step < previous.step or next_frame.time_ps <= previous.time_ps:
        return "inconsistent time axis"
    if next_frame.step - previous.step > stride:
        return "missing scheduled frames"
    return "compatible next frame"


def main():
    previous = Frame(1000, 2.0, "frame-at-1000")
    cases = [
        (previous, True, "duplicate boundary"),
        (Frame(1000, 2.0, "different-frame"), True, "inconsistent overlap"),
        (Frame(1010, 2.02, "next"), True, "compatible next frame"),
        (Frame(1030, 2.06, "later"), True, "missing scheduled frames"),
        (previous, False, "lineage unverified"),
    ]
    for next_frame, checkpoint_matches, expected in cases:
        outcome = seam(previous, next_frame, checkpoint_matches=checkpoint_matches, stride=10)
        assert outcome == expected
        print(f"Next step {next_frame.step}, checkpoint matches={checkpoint_matches}: {outcome}")


if __name__ == "__main__":
    main()
