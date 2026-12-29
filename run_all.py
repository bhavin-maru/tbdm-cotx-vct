"""
Single-command master reproducibility script for TB-DM-COTX v2.2.0.
Usage: python run_all.py
"""

import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable


def _run(script, args=None):
    cmd = [PY, os.path.join(ROOT, script)] + (args or [])
    print(f"\n>>> Running {' '.join(cmd[1:])} ...")
    subprocess.run(cmd, check=True)


def main():
    _run("run_tbdm_trials.py", ["--skip-gsa"])
    _run("finish_gsa_and_bundle.py")
    _run("visualize_tbdm.py")
    _run("export_tables_docx.py")
    _run("generate_report.py")
    print("\nAll TB-DM-COTX v2.2.0 results, 600-DPI figures, CSV tables, Word tables, and report reproduced successfully.")


if __name__ == "__main__":
    main()
