"""Run both suites without updating any published data. Author: GPT Astra."""
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent / "experiments"
    failed = []
    for folder, script in (("SOSLab", "test_lab.py"),
                           ("CartPendulumSOS", "test_pendulum.py")):
        print(f"\n--- {folder} ---", flush=True)
        result = subprocess.run([sys.executable, "-B", script], cwd=root / folder)
        if result.returncode:
            failed.append(folder)
    if failed:
        sys.exit("Tests failed: " + ", ".join(failed))
    print("\nBoth suites passed.")


if __name__ == "__main__":
    main()
