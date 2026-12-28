#!/bin/bash
/root/miniforge3/envs/panpath-ml/bin/python - <<'PY'
import scipy
from scipy.optimize import minimize
print("scipy", scipy.__version__)
PY
echo "--- long read simulators ---"
which badread pbsim pbsim3 2>/dev/null || echo "none on PATH"
/root/miniforge3/envs/panpath-graph/bin/pip list 2>/dev/null | grep -iE 'badread|pbsim' || echo "no badread/pbsim package"
