#!/usr/bin/env python3
"""Reproduce every figure, table and number of the revised manuscript NPB-D-26-02640.

Usage: python run_all.py [--quick | --full] [--figures] [--tables] [--validation]
  --quick       tests + numbers + reduced scans + figures + tables   (~10 min)
  --full        everything with the full scan grids                  (~25 min)
  --figures     only figures/make_fig0*.py
  --tables      only tables/make_tables.py
  --validation  only tests and validation scripts
Without a selector flag, --quick is assumed.  A log is written to
logs/run_all_<mode>_<timestamp>.log.
"""
import datetime
import os
import platform
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
args = set(sys.argv[1:])
mode = "full" if "--full" in args else "quick"
sel = {a for a in args if a in ("--figures", "--tables", "--validation")}
if not sel:
    sel = {"--figures", "--tables", "--validation"}
os.makedirs(os.path.join(ROOT, "logs"), exist_ok=True)
stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
logp = os.path.join(ROOT, "logs", f"run_all_{mode}_{stamp}.log")
log = open(logp, "w")


def say(s):
    print(s, flush=True)
    log.write(s + "\n"); log.flush()


def run(cmd, cwd=ROOT):
    t0 = time.time()
    shown = ["python3" if c == sys.executable else c for c in cmd]
    say(f"\n$ {' '.join(shown)}   (cwd={os.path.relpath(cwd, ROOT) or '.'})")
    p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    say(p.stdout.rstrip()); say(p.stderr.rstrip()) if p.returncode else None
    say(f"-> exit {p.returncode}, {time.time() - t0:.1f} s")
    return p.returncode


import importlib.metadata as md  # noqa: E402
say(f"run_all.py mode={mode} selectors={sorted(sel)} started {stamp}")
say(f"python {sys.version.split()[0]} on {platform.platform()}")
for pkg in ("numpy", "scipy", "mpmath", "sympy", "matplotlib", "pandas", "pytest"):
    try:
        say(f"  {pkg} {md.version(pkg)}")
    except md.PackageNotFoundError:
        say(f"  {pkg} not installed")
py = [sys.executable]
q = [] if mode == "full" else ["--quick"]
codes = {}
if "--validation" in sel:
    codes["pytest"] = run(py + ["-m", "pytest", "-v", "tests"])
    codes["numbers"] = run(py + ["validation/reproduce_numbers.py"])
    codes["numerical statements"] = run(py + ["validation/numerical_statements.py"] + q)
    codes["precision"] = run(py + ["validation/precision_study.py"] + q)
    if not q:
        codes["reference convergence"] = run(py + ["validation/reference_convergence.py"])
    codes["methods A/B"] = run(py + ["validation/methods_AB_table.py"])
    codes["symbolic"] = run(py + ["validation/symbolic_checks.py"])
    codes["table2 entry"] = run(py + ["validation/table2_entry_check.py"] + q)
    codes["discrepancies"] = run(py + ["validation/discrepancy_report.py"])
if "--tables" in sel:
    codes["tables"] = run(py + ["tables/make_tables.py"])
if "--figures" in sel:
    for i in range(1, 5):
        codes[f"fig{i}"] = run(py + [f"make_fig0{i}.py"], cwd=os.path.join(ROOT, "figures"))
say("\nSummary: " + ", ".join(f"{k}={'OK' if v == 0 else 'FAILED'}" for k, v in codes.items()))
say(f"log: {os.path.relpath(logp, ROOT)}")
sys.exit(max(codes.values()) if codes else 0)
