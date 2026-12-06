"""Path resolution for this deposit.

Every path is resolved relative to this file, so the scripts run from any
working directory.
"""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data") + os.sep
SIGNALP = os.path.join(DATA, "signalp") + os.sep
SEQS = os.path.join(DATA, "sequences") + os.sep
TABLES = os.path.join(DATA, "tables") + os.sep
OUT = TABLES   # analysis JSON lives with the other tables
FIGROOT = os.path.join(ROOT, "figures") + os.sep
FIGDIR = os.path.join(ROOT, "figures", "full_paper") + os.sep
os.makedirs(FIGDIR, exist_ok=True)
os.makedirs(FIGROOT, exist_ok=True)
