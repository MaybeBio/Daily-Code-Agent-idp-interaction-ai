"""
Convenience wrapper for running the demo from a clone of the repository.

The demo itself now lives inside the installed package, as
``madrigal_predictor.demo``, so that ``pip install madrigal-predictor`` is on
its own enough to run it:

    madrigal-demo

This script is exactly equivalent, for people who already have the repository
checked out:

    python demo/run_demo.py

Both write their results to ``madrigal_demo_output/`` in the current working
directory. The sequences are bundled inside the package, so nothing is
downloaded. See demo/README.md for the expected output and runtime, and to
change the threshold or the minimum reported domain length.
"""

try:
    from madrigal_predictor.demo import main
except ImportError:
    raise SystemExit(
        "This demo needs madrigal-predictor 0.1.2 or newer.\n"
        "Upgrade with:  pip install --upgrade madrigal-predictor\n"
        "Then run:      madrigal-demo"
    )

if __name__ == "__main__":
    raise SystemExit(main())
