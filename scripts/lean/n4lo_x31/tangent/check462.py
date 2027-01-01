"""Auxiliary first positive moment to test the endpoint projection for tagged row 462."""
import json
from .__main__ import dx, encode
from .reduce import ordinary, known

keys = ('x1', 's45', 's345', 's23', 's1345', 's1235')
assert known(keys, 0)[0] == 462
weights = ordinary(keys, 0, 1)
print(json.dumps(dict(weights=encode(weights),
                      x1={i: str(v) for i, v in dx(weights, 1).items()}), indent=2))
