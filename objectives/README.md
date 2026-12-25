# Additional repair objectives

These are the study implementations for the last three rows of the matched comparison. The [initial implementations](../baselines/METHODS.md) cover Priority, Weighted and Lower. All six are adaptations to a common constrained yaw problem. The files in this directory contain the core modules used in the comparison. They omit server orchestration, private inputs and saved witnesses.

## Inputs and functions

Use Python 3.11 with assertions enabled. The numerical proposal in the two quadratic programs used NumPy 2.2.0, SciPy 1.15.3 and Clarabel 0.11.1. The exact arithmetic in the lexicographic solver uses the standard library.

- [common.py](common.py) loads an already aligned component record. The fields are playback and delay knots t and d in units of 40 ms, world target g, retimed head yaw h, optimal per-column peak errors r, sensitivity s, spread w and input preview q. Angles are in degrees. The loader expects the matching input digest in meta.Q_sha256.
- [methods.py](methods.py) constructs the physical constraint graph, mesh area weights and an integer representation of the common model. [util38.py](util38.py) joins the grid and model. The triangle diagonal runs from the earlier, smaller-delay corner to the later, larger-delay corner.
- [lex38.py](lex38.py) minimizes the complete descending list of absolute corrections. Its verifier checks the forced levels. See [exact stage computation](lexprotocol.md).
- [qp38.py](qp38.py) implements L and N, including exact active-set refinement and rational certificates. See the [objective and audit details](qpprotocol.md).
- [metrics.py](metrics.py) checks the geometry and scores one component. The [report protocol](../matched/reportprotocol.md) defines window aggregation.

## Interface for a prepared record

The excerpt assumes that a private input record is already loaded as a dictionary named `record`. Work from this directory so the helper modules resolve locally. The sample shows the interface only. This release omits the knot arrays, trajectories and full preview surfaces required here.

```python
import json
import lex38, qp38
from util38 import grid, build, serial

z = grid(record)
model = build(z)
for name in ("L", "Lex", "N"):
    solver = lex38 if name == "Lex" else qp38
    args = (model,) if name == "Lex" else (model, z.n, name)
    x, proof = solver.solve(*args)
    checks = solver.audit(*args, x, json.loads(serial(proof)))
    assert checks["verified"]
```

The solver returns a flattened vector in playback-major order. The solver modules take neither the proposed surface P nor its edit radius. The field names and numeric suffixes in the modules and technical notes are retained for correspondence with the archived comparison.
