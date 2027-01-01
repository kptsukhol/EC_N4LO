"""Paths for the bounded analytic integration. Output never defaults into the repo."""
import os
from pathlib import Path
ROOT=Path(os.environ.get("RV_EXACT_REPO",str(Path(__file__).resolve().parents[3]))).resolve()
if "RV_EXACT_OUT" not in os.environ:
    raise RuntimeError("Use run.py --out NEW_DIRECTORY; do not import this calculation without task-owned scratch")
OUT=Path(os.environ["RV_EXACT_OUT"]).resolve()
SOURCE=ROOT/"results/lean/nnlo_detector_rv_moment/rv_expanded_coefficients.json"
RR_SOURCE=ROOT/"results/lean/nnlo_detector_rr_analytic/rr_laurent.json"
