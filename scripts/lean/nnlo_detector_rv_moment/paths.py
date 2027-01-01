"""Task-owned result location. Override with DETECTOR_RV_RESULT_DIR for scratch."""
from pathlib import Path
import os
ROOT=Path(__file__).resolve().parents[3]
RESULT=Path(os.environ.get('DETECTOR_RV_RESULT_DIR',str(ROOT/'results/lean/nnlo_detector_rv_moment')))
RESULT.mkdir(parents=True,exist_ok=True)
