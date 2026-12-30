"""Recreate the revised fits and diagnostics in a fresh, writable working copy.
The unchanged linear estimates, predictions and draws come from v110_statistics_input.
The solver scripts generate files under results/. No network calls are made.
"""
import os,sys,subprocess
from pathlib import Path
HERE = Path(__file__).resolve().parent

def run():
    env = os.environ.copy()
    env.pop("FIT_POLISH_CACHE", None)
    for stage in ("multistart.py cv", "fold_guard.py", "mesh_audit.py",
                  "multistart.py boot", "polish_draws.py", "verify_statistics.py"):
        print("Running",stage,flush=True)
        if stage == "polish_draws.py":
            # Only after completing all fresh draws, discard the previous intermediate.
            (HERE/"results"/"unpolished_draws.csv").unlink(missing_ok=True)
        subprocess.run([sys.executable, "-B", *stage.split()], cwd=HERE, env=env, check=True)
if __name__ == "__main__":
    run()
