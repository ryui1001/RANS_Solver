"""Derive visualization fields from solver dumps using internal-face Green-Gauss.

Role: calculate cell-centered visualization quantities without changing solver output.
Public API & Equations: ``green_gauss_gradient`` and ``derived_cells``; see equations below.
Design Reference: field-visualization Task 5, Green-Gauss and derived-field contract.

Green-Gauss uses the arithmetic mean of both cells on internal faces and omits all
boundary faces because no boundary value is assumed. Consequently, linear-field
exactness applies only to cells that do not touch any boundary face; gradients on
boundary-adjacent cells are incomplete and must not be interpreted as exact.

For ``nu_ratio``, cells with zero molecular viscosity are represented by NaN rather
than an infinite ratio. Other values, including existing NaNs, are not repaired or
clipped.
"""

from __future__ import annotations

import numpy as np

from processing.field_io import FieldDump


def green_gauss_gradient(
    fd: FieldDump, values: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Return x/y Green-Gauss gradients, using internal faces only.

    Each internal face contributes the mean of its owner and neighbour values
    times its oriented area vector to the owner, and the opposite contribution
    to the neighbour. Boundary faces contribute zero; therefore exact recovery
    of a linear field is expected only in cells not touching a boundary face.
    """
    owner = fd.faces["owner"].astype(np.intp)
    neighbour = fd.faces["neighbour"].astype(np.intp)
    internal = neighbour >= 0
    owner_internal = owner[internal]
    neighbour_internal = neighbour[internal]
    face_values = 0.5 * (values[owner_internal] + values[neighbour_internal])

    sum_x = np.zeros(fd.n_cells, dtype=np.float64)
    sum_y = np.zeros(fd.n_cells, dtype=np.float64)
    area_x = fd.faces["area_x"][internal]
    area_y = fd.faces["area_y"][internal]
    np.add.at(sum_x, owner_internal, face_values * area_x)
    np.add.at(sum_x, neighbour_internal, -face_values * area_x)
    np.add.at(sum_y, owner_internal, face_values * area_y)
    np.add.at(sum_y, neighbour_internal, -face_values * area_y)

    volume = fd.cells["volume"]
    return sum_x / volume, sum_y / volume


def derived_cells(fd: FieldDump) -> dict[str, np.ndarray]:
    """Return the six visualization fields derived from a field dump.

    ``speed = sqrt(u² + v²)``, ``mach = speed / a``,
    ``cp = (p - p_inf) / q_inf``, ``grad_p_norm = |grad(p)|``,
    ``vorticity_z = dv/dx - du/dy``, and ``nu_ratio = mu_t / mu_mol``.
    Free-stream pressure and dynamic pressure are read only from ``meta``.
    Where ``mu_mol`` is zero, ``nu_ratio`` is NaN rather than infinity.
    """
    cells = fd.cells
    speed = np.sqrt(cells["u"] ** 2 + cells["v"] ** 2)
    mach = speed / cells["a"]
    freestream = fd.meta["freestream"]
    cp = (cells["p"] - freestream["p_inf"]) / freestream["q_inf"]

    grad_p_x, grad_p_y = green_gauss_gradient(fd, cells["p"])
    _, grad_u_y = green_gauss_gradient(fd, cells["u"])
    grad_v_x, _ = green_gauss_gradient(fd, cells["v"])
    grad_p_norm = np.sqrt(grad_p_x**2 + grad_p_y**2)
    vorticity_z = grad_v_x - grad_u_y
    nu_ratio = np.divide(
        cells["mu_t"],
        cells["mu_mol"],
        out=np.full(fd.n_cells, np.nan, dtype=np.float64),
        where=cells["mu_mol"] != 0.0,
    )
    return {
        "mach": mach,
        "cp": cp,
        "speed": speed,
        "grad_p_norm": grad_p_norm,
        "vorticity_z": vorticity_z,
        "nu_ratio": nu_ratio,
    }
