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
"""Tests for the pressure-on-hull export added to `fill_dataset`/`assemble_dataset`
via the `keep_details` keyword (`pressure_hull_diffraction`, `pressure_hull_incident`,
`pressure_hull_radiation` dataset variables, and `LinearPotentialFlowResult.pressure_on_hull`).
"""
import pytest

import numpy as np
import xarray as xr

import capytaine as cpt
import capytaine_test_helpers as helpers

from capytaine.meshes.symmetric_meshes import ReflectionSymmetricMesh
from capytaine.meshes.predefined import mesh_horizontal_cylinder, mesh_rectangle


#######################################################################
#                       fill_dataset(keep_details=...)                #
#######################################################################

def test_pressure_variables_present_with_keep_details():
    sphere = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    test_matrix = xr.Dataset(coords={
        'omega': [1.0, 2.0], 'wave_direction': [0.0], 'radiating_dof': ['Heave'],
    })
    dataset = solver.fill_dataset(test_matrix, sphere, keep_details=True)

    for var in ("pressure_hull_diffraction", "pressure_hull_incident", "pressure_hull_radiation"):
        assert var in dataset
        assert dataset[var].sizes["hull_face"] == sphere.mesh.nb_faces


def test_pressure_variables_absent_by_default():
    sphere = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    test_matrix = xr.Dataset(coords={
        'omega': [1.0, 2.0], 'wave_direction': [0.0], 'radiating_dof': ['Heave'],
    })
    dataset = solver.fill_dataset(test_matrix, sphere)  # keep_details defaults to False

    for var in ("pressure_hull_diffraction", "pressure_hull_incident", "pressure_hull_radiation"):
        assert var not in dataset


def test_radiation_pressure_has_radiating_dof_dimension():
    sphere = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    sphere.add_translation_dof(direction=(1, 0, 0), name="Surge")
    test_matrix = xr.Dataset(coords={
        'omega': [1.0], 'radiating_dof': ['Heave', 'Surge'],
    })
    dataset = solver.fill_dataset(test_matrix, sphere, keep_details=True)

    assert "radiating_dof" in dataset["pressure_hull_radiation"].dims
    assert dataset["pressure_hull_radiation"].sizes["radiating_dof"] == 2

    heave_pressure = dataset["pressure_hull_radiation"].sel(radiating_dof="Heave").values
    surge_pressure = dataset["pressure_hull_radiation"].sel(radiating_dof="Surge").values
    assert not np.allclose(heave_pressure, surge_pressure)


def test_failed_results_do_not_crash_pressure_export():
    sphere = helpers.small_sphere_body(["Heave"])
    broken_bem_solver = helpers.broken_bem_solver()
    test_matrix = xr.Dataset(coords={
        "wavenumber": np.linspace(0.1, 5.0, 5), "wave_direction": [0.0], "radiating_dof": ["Heave"],
    })
    dataset = broken_bem_solver.fill_dataset(test_matrix, sphere, keep_details=True)

    assert np.any(np.isnan(dataset.added_mass.values))
    assert np.any(np.isnan(dataset["pressure_hull_radiation"].values))
    # Froude-Krylov pressure is computed analytically from the problem alone,
    # so it should stay finite even for the wavenumbers where the solve failed.
    assert np.all(np.isfinite(dataset["pressure_hull_incident"].values))


def test_pressure_ignored_for_infinite_free_surface():
    sphere = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    pb = cpt.RadiationProblem(body=sphere, free_surface=np.inf, radiating_dof="Heave")
    res = solver.solve(pb, keep_details=True)
    dataset = cpt.assemble_dataset([res])
    assert "pressure_hull_radiation" not in dataset


def test_keep_details_forced_by_kochin_export():
    sphere = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    test_matrix = xr.Dataset(coords={
        'omega': [1.0], 'wave_direction': [0.0], 'radiating_dof': ['Heave'],
        'theta': np.linspace(0, 2*np.pi, 5),
    })
    dataset = solver.fill_dataset(test_matrix, sphere, keep_details=False)
    assert "pressure_hull_radiation" in dataset
    assert "pressure_hull_diffraction" in dataset


def test_pressure_zero_and_infinite_frequency():
    sphere = helpers.small_sphere_body(["Heave"], lid=True)
    solver = helpers.solver()
    pbs = [cpt.RadiationProblem(body=sphere, wavenumber=0.0, radiating_dof="Heave"),
           cpt.RadiationProblem(body=sphere, wavenumber=1.0, radiating_dof="Heave"),
           cpt.RadiationProblem(body=sphere, wavenumber=np.inf, radiating_dof="Heave")]
    results = solver.solve_all(pbs, keep_details=True)
    dataset = cpt.assemble_dataset(results)
    for var in ["pressure_hull_radiation", "sources_hull_radiation", "sources_lid_radiation"]:
        assert np.allclose(dataset[var].sel(wavenumber=0.0).values, 0.0+0.0j)
    # Infinite values keep the sign of the real and imaginary parts of the finite factor (NaN for zero parts)
    inf_res = results[2]
    for var, finite_factor in [("pressure_hull_radiation", inf_res.pressure.value.value[sphere.hull_mask]),
                               ("sources_hull_radiation", inf_res.sources.value[sphere.hull_mask]),
                               ("sources_lid_radiation", inf_res.sources.value[~sphere.hull_mask])]:
        values = dataset[var].sel(wavenumber=np.inf, radiating_dof="Heave").values
        for part in (np.real, np.imag):
            nonzero = part(finite_factor) != 0
            assert np.all(np.isnan(part(values)[~nonzero]))
            assert np.all(np.isinf(part(values)[nonzero]))
            assert np.all(np.sign(part(values)[nonzero]) == np.sign(part(finite_factor)[nonzero]))


def test_pressure_zero_and_infinite_frequency_multibody():
    both = (helpers.small_sphere_body(["Heave"], name="a")
            + helpers.small_sphere_body(["Heave"]).translated_x(5.0, name="b"))
    problems = [cpt.RadiationProblem(body=both, omega=omega, radiating_dof=dof)
                for omega in [0.0, 1.0, np.inf] for dof in both.dofs]
    dataset = cpt.assemble_dataset(helpers.solver().solve_all(problems), hydrostatics=False)
    assert np.all(np.isfinite(dataset["added_mass"].values))
    assert dataset["pressure_hull_radiation"].sizes["omega"] == 3
    assert np.allclose(dataset["pressure_hull_radiation"].sel(omega=0.0).values, 0.0)


#######################################################################
#                 LinearPotentialFlowResult.pressure_on_hull          #
#######################################################################

def test_pressure_on_hull_matches_hull_mask():
    sphere = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    pb = cpt.RadiationProblem(body=sphere, omega=1.0, radiating_dof="Heave")
    res = solver.solve(pb, keep_details=True)
    np.testing.assert_array_equal(res.pressure_on_hull, res.pressure[sphere.hull_mask])
    assert res.pressure_on_hull.shape == (sphere.mesh.nb_faces,)


def test_pressure_on_hull_with_symmetric_mesh_and_lid():
    mesh = mesh_horizontal_cylinder(reflection_symmetry=True).immersed_part()
    lid_mesh = ReflectionSymmetricMesh(
            mesh_rectangle(size=(1.0, 10.0), faces_max_radius=0.5, center=(0, 0.5, -0.05)),
            plane=mesh.plane
            )
    body = cpt.FloatingBody(mesh=mesh, lid_mesh=lid_mesh, dofs=cpt.rigid_body_dofs())
    pb = cpt.RadiationProblem(body=body, wavelength=1.0, radiating_dof="Heave")
    solver = helpers.solver()
    res = solver.solve(pb, keep_details=True)

    ref_body = cpt.FloatingBody(mesh=mesh.merged(), lid_mesh=lid_mesh.merged(), dofs=cpt.rigid_body_dofs())
    ref_pb = cpt.RadiationProblem(body=ref_body, wavelength=1.0, radiating_dof="Heave")
    ref_res = solver.solve(ref_pb, keep_details=True)
    assert res.force["Heave"] == pytest.approx(ref_res.force["Heave"])
    np.testing.assert_allclose(
            np.sort_complex(res.pressure_on_hull),
            np.sort_complex(ref_res.pressure_on_hull),
            rtol=1e-3,
            )


#######################################################################
#                Assembly of the distributions on faces               #
#######################################################################

def test_face_distributions_with_gaps_in_the_test_matrix():
    body = helpers.small_sphere_body(["Heave", "Surge"], lid=True)
    problems = [
        cpt.RadiationProblem(body=body, omega=1.0, radiating_dof="Heave"),
        cpt.RadiationProblem(body=body, omega=1.0, radiating_dof="Surge"),
        cpt.RadiationProblem(body=body, omega=2.0, radiating_dof="Heave"),
        cpt.DiffractionProblem(body=body, omega=1.0, wave_direction=0.0),
        cpt.DiffractionProblem(body=body, omega=1.0, wave_direction=np.pi/3),
        cpt.DiffractionProblem(body=body, omega=2.0, wave_direction=0.0),
    ]
    results = helpers.solver().solve_all(problems, keep_details=True)
    dataset = cpt.assemble_dataset(results)

    for res in results:
        if isinstance(res.problem, cpt.RadiationProblem):
            sel = dict(omega=res.omega, radiating_dof=res.problem.radiating_dof)
            kind = "radiation"
        else:
            sel = dict(omega=res.omega, wave_direction=res.problem.wave_direction)
            kind = "diffraction"
        np.testing.assert_array_equal(dataset[f"pressure_hull_{kind}"].sel(**sel).values, res.pressure[body.hull_mask])
        np.testing.assert_array_equal(dataset[f"sources_hull_{kind}"].sel(**sel).values, res.sources[body.hull_mask])
        np.testing.assert_array_equal(dataset[f"sources_lid_{kind}"].sel(**sel).values, res.sources[~body.hull_mask])

    for var in ("pressure_hull_radiation", "sources_hull_radiation", "sources_lid_radiation"):
        assert np.all(np.isnan(dataset[var].sel(omega=2.0, radiating_dof="Surge").values))
    for var in ("pressure_hull_diffraction", "pressure_hull_incident", "sources_hull_diffraction", "sources_lid_diffraction"):
        assert np.all(np.isnan(dataset[var].sel(omega=2.0, wave_direction=np.pi/3).values))
    assert not np.any(np.isnan(dataset["pressure_hull_incident"].sel(omega=1.0).values))


def test_mixing_direct_and_indirect_results_raises():
    body = helpers.small_sphere_body(["Heave"])
    results = [
        helpers.solver(method="indirect").solve(cpt.RadiationProblem(body=body, omega=1.0), keep_details=True),
        helpers.solver(method="direct").solve(cpt.RadiationProblem(body=body, omega=2.0), keep_details=True),
    ]
    with pytest.raises(ValueError, match="direct and the indirect"):
        cpt.assemble_dataset(results)


def test_mixing_direct_and_indirect_results_without_details():
    body = helpers.small_sphere_body(["Heave"])
    results = [
        helpers.solver(method="indirect").solve(cpt.RadiationProblem(body=body, omega=1.0), keep_details=False),
        helpers.solver(method="direct").solve(cpt.RadiationProblem(body=body, omega=2.0), keep_details=False),
    ]
    dataset = cpt.assemble_dataset(results)
    assert dataset.sizes["omega"] == 2
    assert not np.any(np.isnan(dataset["added_mass"].values))
