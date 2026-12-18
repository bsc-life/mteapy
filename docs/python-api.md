# Python API

```python
from mteapy.tide import compute_TIDE, compute_TIDEe
from mteapy.cellfie import compute_CellFie
from mteapy.context_scoring import compute_TAS
from mteapy.utils import mask_lfc_values
```

## Context-aware scoring

```{eval-rst}
.. automodule:: mteapy.context_scoring
   :members: compute_TAS, score_tasks_report, score_tasks_matrix, score_task, assess_reaction, write_evidence_npz,
             ReactionEvidence, TaskActivityReport, RouteReport
```

## CellFie

```{eval-rst}
.. automodule:: mteapy.cellfie
   :members: compute_CellFie
```

## TIDE

```{eval-rst}
.. automodule:: mteapy.tide
   :members: compute_TIDE, compute_TIDEe
```

## Utilities

```{eval-rst}
.. automodule:: mteapy.utils
   :members: mask_lfc_values, to_scale, from_scale, check_expression_scale
```
