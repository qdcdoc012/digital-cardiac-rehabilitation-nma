"""Run a statistical analysis from the repository root using its bundled inputs."""
import argparse
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
STEPS = {
    "primary": [("primary", "analysis.py")],
    "network": [("net", "prepare.py"), ("net", "analysis.py"), ("net", "verify.py")],
    "regression": [("regression", "run.py"), ("regression", "verify.py")],
    "component": [("comp", "cnma.py"), ("comp", "profile_fit.py"), ("comp", "extended.py")],
    "sensitivity": [("sens", "sensitivity.py")],
    "certainty": [("cert", "model.py"), ("cert", "assess.py")],
    "mcmc": [("regression", "mcmc.py")],
}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analysis", choices=["all", *STEPS])
    args = parser.parse_args()
    groups = [name for name in STEPS if name != "mcmc"] if args.analysis == "all" else [args.analysis]
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MPLBACKEND="Agg")
    for group in groups:
        for directory, script in STEPS[group]:
            print(f"Running {directory}/{script}", flush=True)
            subprocess.run([sys.executable, script], cwd=ROOT / directory, env=env, check=True)

if __name__ == "__main__":
    main()
