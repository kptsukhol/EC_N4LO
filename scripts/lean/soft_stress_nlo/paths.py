"""Task-local scratch directory; no owner paths or job controls."""
from pathlib import Path
import os

def workdir() -> Path:
    path=Path(os.environ.get("SOFT_STRESS_NLO_RUN",Path(__file__).resolve().parents[3]/"local/runs/lean/soft_stress_nlo"))
    path.mkdir(parents=True,exist_ok=True)
    return path
