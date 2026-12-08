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
"""Computation of the Kochin function."""

import logging
import numpy as np

LOG = logging.getLogger(__name__)

def compute_kochin(result, theta, ref_point=(0.0, 0.0)):
    """Compute the far field coefficient

    Parameters
    ----------
    result: LinearPotentialFlowResult
        solved potential flow problem
    theta: float or 1-dim array of floats
        angles at which the coefficient is computed
    ref_point: couple of float, optional
        point of reference around which the far field coefficient is computed

    Returns
    -------
    H: same type as theta
        values of the Kochin function
    """

    if result.forward_speed != 0.0:
        LOG.warning("Kochin functions with forward speed have never been validated.")

    if float(result.wavenumber) in {0.0, np.inf}:
        raise ValueError(f"The Kochin function of {result} is not defined for zero or infinite frequency.")

    if result.sources is None:
        raise ValueError(f"""The values of the sources of {result} cannot been found.
        They have not been stored by the solver either because the direct method has been used or the option keep_details=True have not been set.
        Please re-run the resolution with `method='indirect'` and `keep_details=True`.""")

    k = result.wavenumber
    h = result.water_depth

    # omega_bar.shape = (nb_faces_including_lid, 2) @ (2, nb_theta)
    omega_bar = (result.body.mesh_including_lid.faces_centers[:, 0:2] - ref_point) @ (np.cos(theta), np.sin(theta))

    if 0 <= k*h < 20:
        cih = np.cosh(k*(result.body.mesh_including_lid.faces_centers[:, 2]+h))/np.cosh(k*h)
    else:
        cih = np.exp(k*result.body.mesh_including_lid.faces_centers[:, 2])

    # cih.shape = (nb_faces_including_lid,)
    # omega_bar.T.shape = (nb_theta, nb_faces_including_lid)
    # result.body.mesh.faces_areas.shape = (nb_faces_including_lid,)
    zs = cih * np.exp(-1j * k * omega_bar.T) * result.body.mesh_including_lid.faces_areas

    # zs.shape = (nb_theta, nb_faces_including_lid)
    # result.sources.shape = (nb_faces_including_lid,)
    return zs @ result.sources/(4*np.pi)
