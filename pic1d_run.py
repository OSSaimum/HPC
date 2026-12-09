"""Diagnostics and HDF5 checkpoints for a coupled PIC run."""

from dataclasses import dataclass
from pathlib import Path
from tempfile import NamedTemporaryFile

import h5py
import numpy as np

from pic1d import Grid1D, HybridState, OhmParams, Population, Step, StepParams, YeeFields, init_state


@dataclass(frozen=True)
class Checkpoint:
    state: HybridState
    params: StepParams
    time: float


def diagnostics(state, params):
    """Report density and magnetic divergence on the periodic mesh."""
    density = np.asarray(state.moments.n)
    bx = np.asarray(state.fields.B)[:, 0]
    div_b = (np.roll(bx, -1) - bx) / state.fields.grid.dx
    return {
        "min_density": float(density.min()),
        "floor_nodes": int(np.count_nonzero(density < params.ohm.n_floor)),
        "max_div_b": float(np.max(np.abs(div_b))),
    }


def save_checkpoint(path, checkpoint):
    """Write a full timestep, replacing the destination only after a complete write."""
    path = Path(path)
    state = checkpoint.state
    params = checkpoint.params
    grid = state.fields.grid

    with NamedTemporaryFile(dir=path.parent, prefix=f".{path.name}.", delete=False) as file:
        temporary_path = Path(file.name)
    try:
        with h5py.File(temporary_path, "w") as file:
            file.attrs["format_version"] = 1
            file.attrs["time"] = checkpoint.time
            file.attrs["length"] = grid.length
            file.attrs["n_cells"] = grid.n_cells
            file.attrs["dt"] = params.ion_step.dt
            file.attrs["q_over_m"] = params.ion_step.q_over_m
            file.attrs["te"] = params.ohm.te
            file.attrs["eta"] = params.ohm.eta
            file.attrs["nu"] = params.ohm.nu
            file.attrs["n_floor"] = params.ohm.n_floor

            ions = file.create_group("ions")
            ions["x"] = np.asarray(state.ions.x, dtype=np.float64)
            ions["v"] = np.asarray(state.ions.v, dtype=np.float64).reshape(-1, 3)
            ions["weights"] = np.asarray(state.ions.weights, dtype=np.float64)

            fields = file.create_group("fields")
            fields["E"] = np.asarray(state.fields.E, dtype=np.float64)
            fields["B"] = np.asarray(state.fields.B, dtype=np.float64)
            fields.attrs["component_order"] = "x, y, z"
            fields["E"].attrs["locations"] = "center, node, node"
            fields["B"].attrs["locations"] = "node, center, center"
        temporary_path.replace(path)
    finally:
        temporary_path.unlink(missing_ok=True)


def load_checkpoint(path):
    """Restore a checkpoint and recompute the deposited moments and diagnostic E."""
    with h5py.File(path, "r") as file:
        attrs = file.attrs
        if attrs.get("format_version") != 1:
            raise ValueError("unrecognized PIC checkpoint format")

        grid = Grid1D(length=float(attrs["length"]), n_cells=int(attrs["n_cells"]))
        step = Step(dt=float(attrs["dt"]), q_over_m=float(attrs["q_over_m"]))
        ohm = OhmParams()
        ohm.te = float(attrs["te"])
        ohm.eta = float(attrs["eta"])
        ohm.nu = float(attrs["nu"])
        ohm.n_floor = float(attrs["n_floor"])
        params = StepParams(step, ohm)
        time = float(attrs["time"])

        ions = Population(file["ions/x"][...], file["ions/v"][...], file["ions/weights"][...])
        fields = YeeFields(grid, file["fields/E"][...], file["fields/B"][...])

    return Checkpoint(init_state(ions, fields, params), params, time)
