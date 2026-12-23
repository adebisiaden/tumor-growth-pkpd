"""Regenerate every file in results/."""
import subprocess
import sys
from pathlib import Path

for script in ("compare_paper.py", "run_sensitivity.py", "run_population.py"):
    print(f"== {script}", flush=True)
    subprocess.run([sys.executable, str(Path(__file__).parent / "scripts" / script)], check=True)
