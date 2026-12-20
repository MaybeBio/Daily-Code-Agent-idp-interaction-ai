#!/usr/bin/env python3
"""
HSV-CNS-Interactome: Full Pipeline Runner
==========================================
Executes all six analysis phases sequentially and reports status.

Usage:
    python run_all.py              # Run all phases
    python run_all.py --phase 3    # Run from phase 3 onward
    python run_all.py --check      # Verify all outputs exist without running
"""

import argparse
import importlib.util
import os
import sys
import time
from pathlib import Path

PHASES = [
    {
        "num": 1,
        "name": "IDR Prediction & Charge Patterning",
        "script": "phase1/phase1_complete.py",
        "key_outputs": [
            "phase1/results/phase1_complete_summary.json",
            "phase1/results/disorder_summary_v3.json",
            "phase1/results/cider_charge_patterning.json",
        ],
    },
    {
        "num": 2,
        "name": "SLiM Scanning & Conservation",
        "script": "phase2/phase2_complete.py",
        "key_outputs": [
            "phase2/results/phase2_complete_summary.json",
            "phase2/results/slim_hits_high_confidence.csv",
            "phase2/results/conservation_analysis.json",
        ],
    },
    {
        "num": 3,
        "name": "Structural Context & Interactome",
        "script": "phase3/phase3_structural.py",
        "key_outputs": [
            "phase3/results/phase3_structural_summary.json",
            "phase3/results/interactome.graphml",
            "phase3/results/interactome_edges.csv",
        ],
    },
    {
        "num": 4,
        "name": "Network Analysis & Perturbation",
        "script": "phase4/phase4_complete.py",
        "key_outputs": [
            "phase4/results/phase4_complete_summary.json",
            "phase4/results/community_detection.json",
            "phase4/results/heat_diffusion_perturbation.json",
        ],
    },
    {
        "num": 5,
        "name": "Competitive Binding & Switches",
        "script": "phase5/phase5_switches.py",
        "key_outputs": [
            "phase5/results/phase5_summary.json",
            "phase5/results/switch_candidates.csv",
            "phase5/results/hypothesis_h3_cns_switches.json",
        ],
    },
    {
        "num": 6,
        "name": "Cross-Phase Integration",
        "script": "phase6/phase6_integration.py",
        "key_outputs": [
            "phase6/results/final_project_summary.json",
            "phase6/results/hypothesis_summary.json",
            "phase6/results/table1_protein_summary.csv",
        ],
    },
]

ROOT = Path(__file__).parent


def check_outputs():
    """Verify all expected outputs exist."""
    all_ok = True
    for phase in PHASES:
        missing = []
        for out in phase["key_outputs"]:
            if not (ROOT / out).exists():
                missing.append(out)
        status = "PASS" if not missing else "MISSING"
        print(f"  Phase {phase['num']}: {phase['name']} ... {status}")
        if missing:
            all_ok = False
            for m in missing:
                print(f"    - {m}")
    return all_ok


def run_phase(phase):
    """Run a single phase script."""
    script = ROOT / phase["script"]
    if not script.exists():
        print(f"  ERROR: Script not found: {phase['script']}")
        return False

    print(f"\n{'='*60}")
    print(f"  Phase {phase['num']}: {phase['name']}")
    print(f"  Script: {phase['script']}")
    print(f"{'='*60}")

    start = time.time()
    spec = importlib.util.spec_from_file_location(f"phase{phase['num']}", script)
    module = importlib.util.module_from_spec(spec)

    old_cwd = os.getcwd()
    os.chdir(ROOT)
    try:
        spec.loader.exec_module(module)
        elapsed = time.time() - start
        print(f"  Completed in {elapsed:.1f}s")
        return True
    except Exception as e:
        elapsed = time.time() - start
        print(f"  FAILED after {elapsed:.1f}s: {e}")
        return False
    finally:
        os.chdir(old_cwd)


def main():
    parser = argparse.ArgumentParser(description="HSV-CNS-Interactome Pipeline Runner")
    parser.add_argument("--phase", type=int, default=1, help="Start from phase N (default: 1)")
    parser.add_argument("--check", action="store_true", help="Check outputs without running")
    args = parser.parse_args()

    print("HSV-CNS-Interactome Analysis Pipeline")
    print(f"Root: {ROOT}\n")

    if args.check:
        print("Checking outputs...")
        ok = check_outputs()
        sys.exit(0 if ok else 1)

    phases_to_run = [p for p in PHASES if p["num"] >= args.phase]
    print(f"Running phases {args.phase}–6 ({len(phases_to_run)} phases)\n")

    total_start = time.time()
    results = []
    for phase in phases_to_run:
        ok = run_phase(phase)
        results.append((phase["num"], phase["name"], ok))
        if not ok:
            print(f"\nPhase {phase['num']} failed. Stopping.")
            break

    total_elapsed = time.time() - total_start
    print(f"\n{'='*60}")
    print("Pipeline Summary")
    print(f"{'='*60}")
    for num, name, ok in results:
        print(f"  Phase {num}: {name} ... {'PASS' if ok else 'FAIL'}")
    print(f"\nTotal time: {total_elapsed:.1f}s")

    print("\nVerifying outputs...")
    check_outputs()


if __name__ == "__main__":
    main()
