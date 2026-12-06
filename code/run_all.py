#!/usr/bin/env python3
"""Reproduce every number and figure in the paper from this deposit.

    python3 code/run_all.py

Runs the eleven analysis and figure scripts in order, writing JSON to
data/tables/ and figures to figures/full_paper/. A transcript is written to
docs/run_all_output.txt.

Requires numpy, scipy and matplotlib.
"""
import os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
ORDER = ["analysis_lineage_permutation_bootstrap.py",
         "analysis_logo_profiles_architecture.py",
         "analysis_hregion.py", "analysis_cregion.py", "analysis_independence.py", "make_figure1.py",
         "f1.py", "f2.py", "f3.py", "f4.py", "f567.py"]
fail = 0
log = open(os.path.join(os.path.dirname(HERE), "docs", "run_all_output.txt"), "w")
for s in ORDER:
    print(f"{s:46s}", end="", flush=True)
    r = subprocess.run([sys.executable, "-I", os.path.join(HERE, s)],
                       capture_output=True, text=True)
    if r.returncode == 0:
        print("ok")
        log.write(f"\n===== {s} =====\n" + r.stdout)
    else:
        print("FAILED"); print(r.stderr.strip()[-600:]); fail += 1
log.close()
print("\nFull output written to docs/run_all_output.txt")
sys.exit(1 if fail else 0)
