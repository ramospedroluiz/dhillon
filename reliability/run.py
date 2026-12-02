"""Reproduce the simulations, engine analysis and manuscript tables."""

from pathlib import Path
import subprocess
import sys

if __name__ == "__main__":
    folder = Path(__file__).resolve().parent / "scripts"
    for name in ("verify_numerics", "simulation", "application", "make_tables"):
        print(f"Running {name}", flush=True)
        subprocess.run([sys.executable, str(folder / (name + ".py"))], check=True)
