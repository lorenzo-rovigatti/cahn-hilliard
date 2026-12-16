#!/usr/bin/env python3
"""
Generate the reference files used by the regression tests of test_wertheim.py.

Only run this script when a change of the results is intended (and understood). The binaries are taken from
$CH_BUILD_DIR/bin (default: <repo>/build/bin).
"""

import sys
import tempfile
from pathlib import Path

from helpers import BUILD_DIR, REF, binary
from test_wertheim import generate_regression_references


def main():
    if not binary(2).exists():
        print(f"Error: {binary(2)} not found. Build the code or set CH_BUILD_DIR")
        return 1

    REF.mkdir(parents=True, exist_ok=True)
    print(f"Generating the Wertheim reference files in {REF} using the binaries in {BUILD_DIR / 'bin'}")
    with tempfile.TemporaryDirectory() as tmp_dir:
        for ref_file in generate_regression_references(Path(tmp_dir)):
            print(f"  {ref_file.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
