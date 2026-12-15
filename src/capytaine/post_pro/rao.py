# Copyright 2026 Capytaine developers
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
"""Experimental function to compute the Response Amplitude Operator."""

import logging

import numpy as np
import xarray as xr
from capytaine.post_pro.impedance import rao_transfer_function

LOG = logging.getLogger(__name__)


def _solve_or_nan(H, f):
    """Solve the stacked linear systems H @ x = f, with NaN for the singular matrices.

    For instance, at zero frequency, the transfer function reduces to the hydrostatic stiffness,
    which is singular for a freely floating body (no stiffness in surge, sway and yaw).
    """
    try:
        return np.linalg.solve(H, f[..., np.newaxis])[..., 0]
    except np.linalg.LinAlgError:
        n = H.shape[-1]
        H_flat = H.reshape(-1, n, n)
        f_flat = f.reshape(-1, n)
        x = np.full(f_flat.shape, np.nan + 1j*np.nan)
        nb_singular = 0
        for i in range(len(H_flat)):
            try:
                x[i, :] = np.linalg.solve(H_flat[i], f_flat[i])
            except np.linalg.LinAlgError:
                nb_singular += 1
        LOG.warning(f"The RAO could not be computed for {nb_singular} case(s) out of {len(H_flat)}, "
                    "because the transfer function matrix is singular (e.g. at zero frequency without stiffness in some dofs). "
                    "The RAO has been replaced by NaN for these cases.")
        return x.reshape(f.shape)


# Naming: does not follow the `compute_<quantity>` scheme of the other post-processing functions.
# Might be renamed `compute_rao` in the future, keeping `rao` as an alias.
def rao(dataset, wave_direction=None, dissipation=None, stiffness=None):
    """Response Amplitude Operator.

    Parameters
    ----------
    dataset: xarray Dataset
        The hydrodynamical dataset.
        This function supposes that variables named 'inertia_matrix' and 'hydrostatic_stiffness' are in the dataset.
        Other variables can be computed by Capytaine, by those two should be manually added to the dataset.
    wave_direction: float, optional
        Select a wave directions for the computation. (Not recommended, kept for legacy.)
        Default: all wave directions in the dataset.
    dissipation: array, optional
        An optional dissipation matrix (e.g. Power Take Off) to be included in the RAO.
        Default: none.
    stiffness: array, optional
        An optional stiffness matrix (e.g. mooring stiffness) to be included in the RAO.
        Default: none.

    Returns
    -------
    xarray DataArray
        The RAO as an array depending of omega and the degree of freedom.
    """

    # ASSEMBLE MATRICES
    H = rao_transfer_function(dataset, dissipation, stiffness)
    fex = dataset.excitation_force

    LOG.info("Compute RAO.")

    # SOLVE LINEAR SYSTEMS
    # Match dimensions of the arrays to be sure to solve the right systems.
    H, fex = xr.broadcast(H, fex, exclude=["radiating_dof", "influenced_dof"])
    H = H.transpose(..., 'influenced_dof', 'radiating_dof')
    fex = fex.transpose(...,  'influenced_dof')
    # Such that H @ X = Fex

    if wave_direction is not None:  # Legacy behavior for backward compatibility
        H = H.sel(wave_direction=wave_direction)
        fex = fex.sel(wave_direction=wave_direction)

    # Solve and add coordinates
    rao_dims = [d for d in H.dims if d != 'influenced_dof']
    rao_coords = {c: H.coords[c] for c in H.coords if c != 'influenced_dof'}
    rao = xr.DataArray(_solve_or_nan(H.values, fex.values), coords=rao_coords, dims=rao_dims)

    return rao
