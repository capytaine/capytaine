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
"""Test related to the computation of Kochin functions."""

import numpy as np
from numpy import pi
import pandas as pd
import xarray as xr
import pytest

import capytaine as cpt
import capytaine_test_helpers as helpers
from capytaine.io.xarray import kochin_data_array


def test_kochin_array_diffraction():
    body = helpers.small_sphere_body()
    solver = helpers.solver()
    pb_diff = cpt.DiffractionProblem(body=body, wavelength=2.0, wave_direction=0.0)
    res_diff = solver.solve(pb_diff)
    kds_diff = kochin_data_array([res_diff], np.linspace(0.0, np.pi, 3))
    assert "kochin_diffraction" in kds_diff
    assert "kochin_radiation" not in kds_diff
    assert kds_diff.sizes == ({'wavelength': 1, 'wave_direction': 1, 'theta': 3})

def test_kochin_array_radiation():
    body = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    pb_rad = cpt.RadiationProblem(body=body, wavelength=2.0, radiating_dof="Heave")
    res_rad = solver.solve(pb_rad)
    kds_rad = kochin_data_array([res_rad], np.linspace(0.0, np.pi, 3))
    assert "kochin_diffraction" not in kds_rad
    assert "kochin_radiation" in kds_rad
    assert kds_rad.sizes == ({'wavelength': 1, 'radiating_dof': 1, 'theta': 3})

def test_kochin_array_both_radiation_and_diffraction():
    body = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    pb_diff = cpt.DiffractionProblem(body=body, wavelength=2.0, wave_direction=0.0)
    pb_rad = cpt.RadiationProblem(body=body, wavelength=2.0, radiating_dof="Heave")
    res_both = solver.solve_all([pb_rad, pb_diff])
    kds_both = kochin_data_array(res_both, np.linspace(0.0, np.pi, 3))
    assert "kochin_diffraction" in kds_both
    assert "kochin_radiation" in kds_both
    assert kds_both.sizes == ({'wavelength': 1, 'wave_direction': 1, 'radiating_dof': 1, 'theta': 3})

def test_kochin_array_diffraction_with_forward_speed():
    body = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    pb_diff = [cpt.DiffractionProblem(body=body, wavelength=2.0, wave_direction=0.0, forward_speed=u) for u in [0.0, 1.0]]
    res_diff = solver.solve_all(pb_diff)
    kds_diff = kochin_data_array(res_diff, np.linspace(0.0, np.pi, 3))
    assert "kochin_diffraction" in kds_diff
    assert "kochin_radiation" not in kds_diff
    assert kds_diff.sizes == ({'wavelength': 1, 'wave_direction': 1, 'forward_speed': 2, 'theta': 3})
    # The Kochin function is not implemented with forward speed
    assert np.all(np.isfinite(kds_diff["kochin_diffraction"].sel(forward_speed=0.0)))
    assert np.all(np.isnan(kds_diff["kochin_diffraction"].sel(forward_speed=1.0)))

def test_kochin_array_radiation_with_forward_speed():
    body = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    pb_rad = [cpt.RadiationProblem(body=body, wavelength=2.0, radiating_dof="Heave", forward_speed=u, wave_direction=pi) for u in [0.0, 1.0]]
    res_rad = solver.solve_all(pb_rad)
    kds_rad = kochin_data_array(res_rad, np.linspace(0.0, np.pi, 3))
    assert "kochin_diffraction" not in kds_rad
    assert "kochin_radiation" in kds_rad
    assert kds_rad.sizes == ({'wavelength': 1, 'radiating_dof': 1, 'forward_speed': 2, 'theta': 3})
    # The Kochin function is not implemented with forward speed
    assert np.all(np.isfinite(kds_rad["kochin_radiation"].sel(forward_speed=0.0)))
    assert np.all(np.isnan(kds_rad["kochin_radiation"].sel(forward_speed=1.0)))

def test_kochin_array_both_radiation_and_diffraction_with_forward_speed():
    body = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    pb_diff = [cpt.DiffractionProblem(body=body, wavelength=2.0, wave_direction=pi, forward_speed=u) for u in [0.0, 1.0]]
    pb_rad = [cpt.RadiationProblem(body=body, wavelength=2.0, radiating_dof="Heave", wave_direction=pi, forward_speed=u) for u in [0.0, 1.0]]
    res_both = solver.solve_all(pb_rad + pb_diff)
    kds_both = kochin_data_array(res_both, np.linspace(0.0, np.pi, 3))
    assert "kochin_diffraction" in kds_both
    assert "kochin_radiation" in kds_both
    assert kds_both.sizes == ({'wavelength': 1, 'wave_direction': 1, 'radiating_dof': 1, 'forward_speed': 2, 'theta': 3})

def test_fill_dataset_with_kochin_functions():
    body = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()

    test_matrix = xr.Dataset(coords={
        'omega': [1.0],
        'theta': [0.0, pi/2],
        'radiating_dof': ["Heave"],
    })
    ds = solver.fill_dataset(test_matrix, body)
    assert 'theta' in ds.coords
    assert 'kochin_radiation' in ds
    assert 'kochin_diffraction' not in ds

    # Because of the symmetries of the body
    assert np.isclose(ds['kochin_radiation'].sel(radiating_dof="Heave", theta=0.0),
                      ds['kochin_radiation'].sel(radiating_dof="Heave", theta=pi/2))

    test_matrix = xr.Dataset(coords={
        'omega': [1.0],
        'radiating_dof': ["Heave"],
        'wave_direction': [-pi/2, 0.0],
        'theta': [0.0, pi/2],
    })
    ds = solver.fill_dataset(test_matrix, body)
    assert 'theta' in ds.coords
    assert 'kochin_radiation' in ds
    assert 'kochin_diffraction' in ds

    # Because of the symmetries of the body
    assert np.isclose(ds['kochin_diffraction'].sel(wave_direction=-pi/2, theta=0.0),
                      ds['kochin_diffraction'].sel(wave_direction=0.0, theta=pi/2))

def test_kochin_mesh_lid():
    body_without_lid = helpers.small_sphere_body(lid=False)
    body_with_lid = helpers.small_sphere_body(lid=True)
    omega = 0.3
    problem_without_lid = cpt.RadiationProblem(body=body_without_lid, radiating_dof='Surge', omega=omega)
    problem_with_lid = cpt.RadiationProblem(body=body_with_lid, radiating_dof='Surge', omega=omega)
    solver = helpers.solver()
    res_without_lid = solver.solve(problem_without_lid)
    res_with_lid = solver.solve(problem_with_lid)
    theta = 0.2
    H_without_lid = cpt.post_pro.compute_kochin(res_without_lid, theta)
    H_with_lid = cpt.post_pro.compute_kochin(res_with_lid, theta)
    assert np.isclose(H_without_lid, H_with_lid, atol=1e-05)


@pytest.mark.parametrize("wavenumber", [0.0, np.inf])
def test_kochin_zero_and_infinite_frequency_raises(wavenumber):
    from capytaine.post_pro.kochin import compute_kochin
    body = helpers.small_sphere_body(["Heave"])
    pb = cpt.RadiationProblem(body=body, wavenumber=wavenumber, radiating_dof="Heave")
    res = helpers.solver().solve(pb, keep_details=True)
    with pytest.raises(ValueError, match="zero or infinite frequency"):
        compute_kochin(res, np.linspace(0.0, np.pi, 3))


def test_kochin_in_fill_dataset_with_zero_and_infinite_frequency(caplog):
    body = helpers.small_sphere_body(["Heave"])
    test_matrix = xr.Dataset(coords={
        "wavenumber": [0.0, 1.0, np.inf],
        "radiating_dof": ["Heave"],
        "theta": np.linspace(0.0, np.pi, 3),
    })
    with caplog.at_level("WARNING"):
        ds = helpers.solver().fill_dataset(test_matrix, body)
    assert "Kochin function could not be computed for 2 result(s)" in caplog.text
    kochin = ds["kochin_radiation"]
    assert np.all(np.isnan(kochin.sel(wavenumber=0.0).values))
    assert np.all(np.isnan(kochin.sel(wavenumber=np.inf).values))
    assert not np.any(np.isnan(kochin.sel(wavenumber=1.0).values))


def test_kochin_array_with_failed_resolutions(caplog):
    body = helpers.small_sphere_body(["Heave"])
    pbs = [cpt.RadiationProblem(body=body, wavenumber=k, radiating_dof="Heave") for k in (1.0, 2.0)]
    pbs += [cpt.DiffractionProblem(body=body, wavenumber=k, wave_direction=0.0) for k in (1.0, 2.0)]
    results = helpers.broken_bem_solver().solve_all(pbs, keep_details=True)  # Fails for wavenumber 1.0
    with caplog.at_level("WARNING"):
        kds = kochin_data_array(results, np.linspace(0.0, np.pi, 3))
    assert "Kochin function could not be computed for 2 result(s)" in caplog.text
    for var in ("kochin_radiation", "kochin_diffraction"):
        assert np.all(np.isnan(kds[var].sel(wavenumber=1.0).values))
        assert not np.any(np.isnan(kds[var].sel(wavenumber=2.0).values))


def test_kochin_array_without_sources(caplog):
    body = helpers.small_sphere_body(["Heave"])
    pbs = [cpt.RadiationProblem(body=body, wavenumber=k, radiating_dof="Heave") for k in (1.0, 2.0)]
    results = helpers.solver().solve_all(pbs, keep_details=False)
    with caplog.at_level("WARNING"):
        kds = kochin_data_array(results, np.linspace(0.0, np.pi, 3))
    kochin_warnings = [r for r in caplog.records if "Kochin function could not be computed" in r.message]
    assert len(kochin_warnings) == 1
    assert "for 2 result(s)" in kochin_warnings[0].message
    assert "cannot been found" in kochin_warnings[0].message
    assert np.all(np.isnan(kds["kochin_radiation"].values))


def test_kochin_function_with_forward_speed():
    body = helpers.small_sphere_body(["Heave"])
    result = helpers.solver().solve(cpt.DiffractionProblem(body=body, omega=1.0, wave_direction=0.0, forward_speed=1.0))
    with pytest.raises(NotImplementedError, match="forward speed"):
        cpt.post_pro.compute_kochin(result, 0.0)


def test_fill_dataset_with_kochin_functions_and_forward_speed(caplog):
    test_matrix = xr.Dataset(coords={
        'omega': [1.0], 'theta': [0.0, pi/2], 'wave_direction': [0.0], 'radiating_dof': ["Heave"], 'forward_speed': [0.0, 1.0],
    })
    with caplog.at_level("WARNING"):
        ds = helpers.solver().fill_dataset(test_matrix, helpers.small_sphere_body(["Heave"]))
    assert "not implemented with forward speed" in caplog.text
    for kochin in ["kochin_diffraction", "kochin_radiation"]:
        assert np.all(np.isfinite(ds[kochin].sel(forward_speed=0.0)))
        assert np.all(np.isnan(ds[kochin].sel(forward_speed=1.0)))
    # The other outputs are still available for all forward speeds
    for var in ["added_mass", "radiation_damping", "diffraction_force"]:
        assert ds[var].sizes["forward_speed"] == 2
        assert np.all(np.isfinite(ds[var]))


@pytest.mark.parametrize("forward_speed", [1.0, [1.0]])
def test_fill_dataset_with_kochin_functions_and_single_forward_speed(forward_speed):
    test_matrix = xr.Dataset(coords={
        'omega': [1.0], 'theta': [0.0, pi/2], 'wave_direction': [0.0], 'radiating_dof': ["Heave"], 'forward_speed': forward_speed,
    })
    ds = helpers.solver().fill_dataset(test_matrix, helpers.small_sphere_body(["Heave"]))
    assert ds.coords["forward_speed"] == 1.0
    for kochin in ["kochin_diffraction", "kochin_radiation"]:
        assert ds[kochin].sizes["theta"] == 2
        assert np.all(np.isnan(ds[kochin]))
    for var in ["added_mass", "radiation_damping", "diffraction_force"]:
        assert np.all(np.isfinite(ds[var]))


@pytest.mark.parametrize("water_depth", [np.inf, 4.0])
def test_kochin_function_and_far_field_potential(water_depth):
    """Asymptotic expression of the potential given in the theory manual (with its generalization to finite depth)."""
    body = helpers.small_sphere_body(["Surge"])
    solver = helpers.solver()
    result = solver.solve(cpt.RadiationProblem(body=body, wavenumber=1.0, water_depth=water_depth, radiating_dof="Surge"))
    k, h = 1.0, water_depth
    theta = np.array([0.0, 1.0, 2.5])
    rho = 1000.0
    points = np.stack([rho*np.cos(theta), rho*np.sin(theta), np.zeros(3)], axis=1)
    depth_factor = 1.0 if h == np.inf else 1/(np.tanh(k*h) + k*h/np.cosh(k*h)**2)
    kochin = cpt.post_pro.compute_kochin(result, theta)
    expected = -2*np.sqrt(2*pi*k/rho) * np.exp(1j*k*rho) * np.exp(1j*pi/4) * kochin * depth_factor
    np.testing.assert_allclose(solver.compute_potential(points, result), expected, rtol=1e-2)
