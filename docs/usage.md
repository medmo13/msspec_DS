# Usage & Parameters

```python
from msspec.calculator import MSSPEC

calc = MSSPEC(spectroscopy="PED", algorithm="domain_sweep")
calc.calculation_parameters.sweep_order = 6
calc.calculation_parameters.sweep_beta = 0.8
calc.calculation_parameters.sweep_group_atoms = 0
calc.calculation_parameters.sweep_overlap = 0
calc.calculation_parameters.sweep_adaptive = False
```

## Sweep Devices (`sweep_device`)

- `'cpu'` *(default)*: Off-diagonal rows recomputed at every sweep pass.
- `'cpu_stored'`: Rows cached in host RAM (`gpu/build.sh`).
- `'gpu'`: Rows stored in free GPU VRAM with remaining blocks streamed (`gpu/build.sh`).
