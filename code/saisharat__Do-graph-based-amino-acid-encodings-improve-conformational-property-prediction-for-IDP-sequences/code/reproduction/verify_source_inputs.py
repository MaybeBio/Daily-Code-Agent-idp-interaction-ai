"""Verify separately acquired source files without copying or redistributing them."""
import argparse
import hashlib
from pathlib import Path

EXPECTED = {
    "idp": "7aa6926bf1ff6b9cc3621ae5bb0ff6f3e268c1102aa807c4bf890325e9ca0060",
    "idrome": "5e23c5e6d0a3eca0db069899233f01f32e62cce0239f82b29a2f7e5f09ef1a6d",
    "calvados": "fb8851e7889ad5efc9f2f54da574617775a70297e9e92645deaf26d8747c8f73",
}

def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in EXPECTED:
        p.add_argument("--" + key, type=Path)
    args = p.parse_args()
    seen = False
    for key, expected in EXPECTED.items():
        f = getattr(args, key)
        if f is None:
            continue
        seen = True
        actual = digest(f)
        if actual != expected:
            raise SystemExit(f"{key}: SHA-256 mismatch; expected {expected}, observed {actual}")
        print(f"{key}: PASS {actual}")
    if not seen:
        p.error("Provide at least one source file.")
