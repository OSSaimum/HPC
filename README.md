# 1D3V hybrid PIC

The solver evolves one spatial coordinate and three ion velocity components on a periodic domain. It uses a Boris mover, cloud-in-cell deposition and interpolation, and a staggered Yee field grid. The field equations use normalized units with ion charge and permeability set to one and treat the electrons as a massless, quasineutral, isothermal fluid.

## Build and use from Python

From this directory, build the extension with the Python interpreter you will import it from. That environment needs pybind11 and NumPy.

```sh
cmake -S . -B build -DPython_EXECUTABLE="$CONDA_PREFIX/bin/python"
cmake --build build
PYTHONPATH="$PWD/build" "$CONDA_PREFIX/bin/python"
```

In row `i` of both field arrays, `Ey`, `Ez`, and `Bx` are at node `i*dx`. `Ex`, `By`, and `Bz` are at `(i+0.5)*dx`. Each row has columns `x, y, z`. Supply a spatially constant `Bx` for a divergence-free 1D field. Each particle weight is the number of ions it represents in the unit transverse area.

```python
import numpy as np
from pic1d import Grid1D, OhmParams, Population, Step, StepParams, YeeFields, advance, init_state

grid = Grid1D(length=1.0, n_cells=32)
x = np.arange(grid.n_cells) * grid.dx
E = np.zeros((grid.n_cells, 3))
B = np.tile([1.0, 0.0, 0.0], (grid.n_cells, 1))
ions = Population(x, np.zeros_like(E), np.full(grid.n_cells, grid.dx))

ohm = OhmParams()
params = StepParams(Step(dt=0.01, q_over_m=1.0), ohm)
state = init_state(ions, YeeFields(grid, E, B), params)
for _ in range(10):
    state = advance(state, params)
```

`init_state` deposits the ions and diagnoses the initial electric field through Ohm's law. The preset above is a uniform equilibrium.

## Time levels

The two predictions start from the same time-`n` ions. Each prediction averages the time-`n` and predicted fields. The mover gathers those averaged fields at the predicted half-step particle position. The corrector uses the second prediction's ions and moments. Every Faraday update starts from `B_n`.

| Stage | Electric field driving Faraday | Moments used in Ohm's law | Ions and moments returned |
|---|---|---|---|
| `predictor1` | `E_n` | Time `n` | First push and its deposit |
| `predictor2` | Average of `E_n` and `E_p1` | First prediction | Second push and its deposit |
| `corrector` | Average of `E_n` and `E_p2` | Second prediction | Second prediction |

This interprets the repeated first-prediction subscripts in the second deposition line on page 167 of the course slides as the second push. The three stage functions are also exposed in Python.

## Verification

Open [coupled_step.ipynb](coupled_step.ipynb) from this directory and run all cells with the Anaconda kernel. It checks the stage ordering, uniform equilibrium, weight conservation, mesh divergence, and wave amplitude and phase. The wave tests show how the solution changes with timestep and wavelength. Use those checks to choose a timestep for the case you are running.
