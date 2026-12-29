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
import pytest

import numpy as np
import capytaine as cpt
import capytaine_test_helpers as helpers
import xarray as xr

from capytaine.bodies.multibodies import Multibody


def test_multibody_without_names():
    body_1 = cpt.FloatingBody(
            mesh=cpt.mesh_sphere(center=(0, 0, 0)).immersed_part(),
            dofs=cpt.rigid_body_dofs(rotation_center=(0, 0, 0)),
            name="body"
            )
    body_2 = cpt.FloatingBody(
            mesh=cpt.mesh_sphere(center=(2, 0, 0)).immersed_part(),
            dofs=cpt.rigid_body_dofs(rotation_center=(2, 0, 0)),
            name="body"
            )
    with pytest.raises(ValueError):
        Multibody([body_1, body_2],)


def test_multibody_resolution():
    body_1 = cpt.FloatingBody(
            mesh=cpt.mesh_sphere(center=(0, 0, 0)).immersed_part(),
            dofs=cpt.rigid_body_dofs(rotation_center=(0, 0, 0)),
            name="body_1",
            )
    body_2 = cpt.FloatingBody(
            mesh=cpt.mesh_sphere(center=(2, 0, 0)).immersed_part(),
            dofs=cpt.rigid_body_dofs(rotation_center=(2, 0, 0)),
            name="body_2",
            )
    multi = Multibody(
        [body_1, body_2],
        # own_dofs={
        #     "Heave": np.array([[0.0, 0.0, 1.0] for _ in range(body_1.mesh.nb_faces + body_2.mesh.nb_faces)])
        # }
    )
    solver = helpers.solver()
    res = solver.solve(cpt.DiffractionProblem(body=multi, omega=1.0, wave_direction=0.0))
    ref_res = solver.solve(cpt.DiffractionProblem(body=multi.as_FloatingBody, omega=1.0, wave_direction=0.0))
    assert all(np.isclose(ref_res.forces[k], res.forces[k]) for k in multi.dofs)

    res = solver.solve(cpt.RadiationProblem(body=multi, omega=1.0, radiating_dof="body_1__Heave"))
    ref_res = solver.solve(cpt.RadiationProblem(body=multi.as_FloatingBody, omega=1.0, radiating_dof="body_1__Heave"))
    assert all(np.isclose(ref_res.forces[k], res.forces[k]) for k in multi.dofs)

@pytest.mark.parametrize("omega", [1.0, np.inf])
def test_added_mass_of_mirrored_bodies(omega):
    # Two bodies mirror images of each other through the plane yOz
    mesh = helpers.small_sphere_mesh().translated_x(-2.0)
    a = cpt.FloatingBody(mesh=mesh, dofs=cpt.rigid_body_dofs(rotation_center=(-2.0, 0.0, 0.0)), name="a")
    b = cpt.FloatingBody(mesh=mesh.mirrored("yOz"), dofs=cpt.rigid_body_dofs(rotation_center=(2.0, 0.0, 0.0)), name="b")
    both = a + b
    problems = [cpt.RadiationProblem(body=both, omega=omega, radiating_dof=dof) for dof in both.dofs]
    results = helpers.solver().solve_all(problems)
    added_mass = np.array([[res.added_mass[dof] for dof in both.dofs] for res in results], dtype=float)
    # Exchange the bodies, the translations transform as vectors and the rotations as pseudo-vectors
    mirror = np.kron([[0.0, 1.0], [1.0, 0.0]], np.diag([-1.0, 1.0, 1.0, 1.0, -1.0, -1.0]))
    np.testing.assert_allclose(mirror @ added_mass @ mirror.T, added_mass, atol=1e-10 * np.abs(added_mass).max())


def test_assemble_regular_array():
    body = cpt.FloatingBody(mesh=cpt.mesh_sphere())
    body.add_all_rigid_body_dofs()
    array = body.assemble_regular_array(distance=2.0, nb_bodies=(2, 3))
    assert array.mesh.nb_faces == 6*body.mesh.nb_faces

    # Check name and order of the dofs
    assert list(array.dofs.keys())[0:3] == ["0_0__Surge", "0_0__Sway", "0_0__Heave"]
    assert "2_1__Heave" not in array.dofs.keys()

    # Check that the dofs corresponds to the right panels
    faces_1_0 = np.where(array.dofs["1_0__Heave"].evaluate_motion(array.mesh) != 0.0)[0]
    fc_1_0 = array.mesh.merged().faces_centers[faces_1_0, :]
    assert np.all(1.0 <= fc_1_0[:, 0]) and np.all(fc_1_0[:, 0] <= 3.0)  #   1 < x < 3
    assert np.all(-1.0 <= fc_1_0[:, 1]) and np.all(fc_1_0[:, 1] <= 1.0) #  -1 < y < 1


r = 1.0
locations = np.array([[1,0],[-1,0],[0,1]])*r*2
n_bodies = locations.shape[0]

@pytest.fixture
def fb_array():
    sphere = cpt.FloatingBody(cpt.mesh_sphere(radius=r, center=(0, 0, 0), resolution=(10, 4)))
    sphere.add_rotation_dof(rotation_center=(0, 0, 0), direction=(0, 1, 0))
    sphere = sphere.immersed_part()
    return sphere.assemble_arbitrary_array(locations)


def test_consistent_dofs_to_faces(fb_array):
    num_active_faces = []
    for dof_name, dof in fb_array.dofs.items():
        num_active_faces.append(np.count_nonzero(np.count_nonzero(dof.evaluate_motion(fb_array.mesh), axis=1)))

    ma = np.array(num_active_faces)

    tot_faces = fb_array.mesh.nb_faces
    exp_active_faces_per_dof = int(tot_faces/n_bodies)

    assert np.all(ma==exp_active_faces_per_dof)


def test_solve_hydrodynamics(fb_array):
    solver = helpers.solver()
    test_matrix = xr.Dataset(coords={
          'rho': 1e3,
          'water_depth': [np.inf],
          'omega': np.pi * 2 / 1,
          'wave_direction': 0,
          'radiating_dof': list(fb_array.dofs.keys()),
          })
    data = solver.fill_dataset(test_matrix, [fb_array],
                                 mesh=True,
                                 wavelength=True,
                                 wavenumber=True)
    assert data.influenced_dof.size == n_bodies
    assert data.radiating_dof.size == n_bodies
    assert data.added_mass.notnull().all()
    assert data.radiation_damping.notnull().all()
    assert data.diffraction_force.notnull().all()
    assert data.Froude_Krylov_force.notnull().all()


def test_clip_multibody():
    body_1 = cpt.FloatingBody(
        mesh=cpt.mesh_sphere(center=(0.0, 0.0, 0.0)),
        dofs=cpt.rigid_body_dofs(rotation_center=(0.0, 0.0, 0.0)),
        name="body_1"
    )
    body_2 = cpt.FloatingBody(
        mesh=cpt.mesh_sphere(center=(5.0, 0.0, 0.0)),
        dofs=cpt.rigid_body_dofs(rotation_center=(5.0, 0.0, 0.0)),
        name="body_2"
    )

    both = body_1 + body_2
    heave1 = both.dofs["body_1__Heave"].evaluate_motion(both.mesh)
    heave2 = both.dofs["body_2__Heave"].evaluate_motion(both.mesh)
    # heave1 and heave2 should be non-zero on half the faces
    assert np.count_nonzero(heave1[:, 2]) == both.mesh.nb_faces // 2
    assert np.count_nonzero(heave2[:, 2]) == both.mesh.nb_faces // 2

    immersed_both = both.immersed_part()
    heave1 = immersed_both.dofs["body_1__Heave"].evaluate_motion(immersed_both.mesh)
    heave2 = immersed_both.dofs["body_2__Heave"].evaluate_motion(immersed_both.mesh)
    # heave1 and heave2 should be non-zero on half the faces
    assert np.count_nonzero(heave1[:, 2]) == immersed_both.mesh.nb_faces // 2
    assert np.count_nonzero(heave2[:, 2]) == immersed_both.mesh.nb_faces // 2


# Outdated by v3
def test_clip_component_of_multibody():
    # https://github.com/capytaine/capytaine/issues/660
    body_1 = cpt.FloatingBody(
        mesh=cpt.mesh_sphere(center=(0.0, 0.0, 0.0)),
        dofs=cpt.rigid_body_dofs(rotation_center=(0.0, 0.0, 0.0)),
        name="body_1"
    )
    body_2 = cpt.FloatingBody(
        mesh=cpt.mesh_sphere(center=(5.0, 0.0, 0.0)),
        dofs=cpt.rigid_body_dofs(rotation_center=(5.0, 0.0, 0.0)),
        name="body_2"
    )
    both = body_1 + body_2
    body_2 = body_2.immersed_part()
    assert both.dofs["body_1__Heave"].evaluate_motion(both.mesh).shape[0] == both.mesh.nb_faces


@pytest.mark.parametrize("sym_2", [True, False])
@pytest.mark.parametrize("sym_1", [True, False])
@pytest.mark.parametrize("lid_2", [True, False])
@pytest.mark.parametrize("lid_1", [True, False])
def test_with_and_without_symmetry_with_and_without_lid(lid_1, lid_2, sym_1, sym_2):
    mesh_1 = cpt.mesh_horizontal_cylinder(reflection_symmetry=sym_1).immersed_part()
    body_1 = cpt.FloatingBody(
        mesh_1,
        lid_mesh=mesh_1.generate_lid(faces_max_radius=0.3) if lid_1 else None,
        dofs=cpt.rigid_body_dofs(rotation_center=(0, 0, 0)),
        name="body_1"
    )
    assert body_1.hull_mask.shape == (body_1.mesh_including_lid.nb_faces,)
    mesh_2 = cpt.mesh_horizontal_cylinder(center=(12, 0, 0), reflection_symmetry=sym_2).immersed_part()
    body_2 = cpt.FloatingBody(
        mesh_2,
        lid_mesh=mesh_2.generate_lid(faces_max_radius=0.3) if lid_2 else None,
        dofs=cpt.rigid_body_dofs(rotation_center=(12, 0, 0)),
        name="body_2"
    )
    assert body_2.hull_mask.shape == (body_2.mesh_including_lid.nb_faces,)
    both = cpt.Multibody([body_1, body_2])
    assert both.mesh.nb_faces == body_1.mesh.nb_faces + body_2.mesh.nb_faces
    def nb_faces(lid_mesh):
        if lid_mesh is None:
            return 0
        else:
            return lid_mesh.nb_faces
    assert nb_faces(both.lid_mesh) == nb_faces(body_1.lid_mesh) + nb_faces(body_2.lid_mesh)
    assert both.mesh_including_lid.nb_faces == body_1.mesh_including_lid.nb_faces + body_2.mesh_including_lid.nb_faces
    assert both.hull_mask.shape[0] == body_1.hull_mask.shape[0] + body_2.hull_mask.shape[0]
    assert np.allclose(both.mesh_including_lid.faces_centers[~both.hull_mask, 2], 0.0)
    pb = cpt.RadiationProblem(body=both, omega=1.0, radiating_dof='body_1__Surge')
    solver = helpers.solver()
    res = solver.solve(pb)
    both.dofs['body_1__Surge']
    assert res.forces['body_1__Surge'] == pytest.approx(2151.7+54.053j, rel=0.05)

def test_no_nested_multibody():
    bodies = []
    for x in [0.0, 5.0, 10.0]:
        bodies.append(cpt.FloatingBody(
            mesh=cpt.mesh_sphere(center=(x, 0, 0)),
            dofs=cpt.rigid_body_dofs(rotation_center=(x, 0, 0)),
            name=f"body_at_{x}"
        ))
    multi_012 = cpt.Multibody(bodies)
    multi_01_2 = (bodies[0] + bodies[1]) + bodies[2]
    multi_0_12 = bodies[0] + (bodies[1] + bodies[2])
    assert len(multi_012.bodies) == 3
    assert all(isinstance(b, cpt.FloatingBody) for b in multi_012.bodies)
    assert len(multi_01_2.bodies) == 3
    assert all(isinstance(b, cpt.FloatingBody) for b in multi_01_2.bodies)
    assert len(multi_0_12.bodies) == 3
    assert all(isinstance(b, cpt.FloatingBody) for b in multi_0_12.bodies)

def test_merge_multibody_to_add_dofs(caplog):
    body_1 = cpt.FloatingBody(
            mesh=cpt.mesh_sphere(center=(0, 0, 0)).immersed_part(),
            dofs=cpt.rigid_body_dofs(only=["Heave"]),
            name="body_1"
            )
    body_2 = cpt.FloatingBody(
            mesh=cpt.mesh_sphere(center=(2, 0, 0)).immersed_part(),
            dofs=cpt.rigid_body_dofs(only=["Heave"]),
            name="body_2"
            )
    both = (body_1 + body_2).as_FloatingBody
    both.add_translation_dof(name="Surge")
    assert set(both.dofs) == {'Surge', 'body_1__Heave', 'body_2__Heave'}
    assert 'rotation_center' not in caplog.text  # There should be no warning about missing rotation centers

def articulated_bodies():
    """Two rigid bodies with their own rigid-body dofs, and a global dof moving both of them."""
    mesh_1 = cpt.mesh_sphere(radius=1.0, center=(0, 0, 0), resolution=(4, 4))
    sphere = cpt.FloatingBody(
        mesh=mesh_1,
        lid_mesh=mesh_1.generate_lid(),
        dofs=cpt.rigid_body_dofs(rotation_center=(0, 0, 0)),
        center_of_mass=(0, 0, -0.2),
        name="sphere_1",
    )
    mesh_2 = cpt.mesh_sphere(radius=0.5, center=(-2, -3, 0), resolution=(4, 4))
    other_sphere = cpt.FloatingBody(
        mesh=mesh_2,
        lid_mesh=mesh_2.generate_lid(),
        dofs=cpt.rigid_body_dofs(rotation_center=(-2, -3, 0)),
        center_of_mass=(-2, -3, -0.1),
        name="sphere_2",
    )
    multi = Multibody([sphere, other_sphere])
    all_bodies = multi.as_FloatingBody  # Global dofs are not yet available on Multibody
    all_bodies.center_of_mass = (-1, -1, 0)  # Needed for the global dof
    all_bodies.add_translation_dof(name="Surge")
    return multi, all_bodies

def test_hydrostatics_of_articulated_bodies_can_be_computed():
    _, all_bodies = articulated_bodies()
    assert all_bodies.compute_rigid_body_inertia().shape == (13, 13)
    assert all_bodies.compute_hydrostatic_stiffness().shape == (13, 13)

@pytest.mark.xfail(strict=True, raises=AssertionError, reason="Multibody.as_FloatingBody uses the generalized dof formulas, "
                                                       "which do not recover the exact rigid-body values. "
                                                       "To be fixed by supporting global dofs in Multibody.")
@pytest.mark.parametrize("method", ["compute_hydrostatic_stiffness", "compute_rigid_body_inertia"])
def test_hydrostatics_of_articulated_bodies_values(method):
    multi, all_bodies = articulated_bodies()
    local_dofs = list(multi.dofs)
    computed = getattr(all_bodies, method)().sel(influenced_dof=local_dofs, radiating_dof=local_dofs)
    np.testing.assert_allclose(computed.values, getattr(multi, method)().values)


def test_immersed_part_of_multibody_forwards_its_arguments():
    mesh = cpt.mesh_sphere(radius=1.0, center=(0.0, 0.0, -0.5), resolution=(8, 8))
    body_1 = cpt.FloatingBody(mesh=mesh, dofs=cpt.rigid_body_dofs(), name="body_1")
    body_2 = body_1.translated_x(5.0, name="body_2")
    multi = Multibody([body_1, body_2], name="both")

    immersed = multi.immersed_part(free_surface=-0.5)
    assert immersed.name == "both"
    assert np.all(immersed.mesh.faces_centers[:, 2] <= -0.5)
    for b, b_ref in zip(immersed.bodies, [body_1, body_2]):
        assert b.mesh.nb_faces == b_ref.immersed_part(free_surface=-0.5).mesh.nb_faces

    immersed = multi.immersed_part(water_depth=1.0, name="other_name")
    assert immersed.name == "other_name"
    assert np.all(immersed.mesh.faces_centers[:, 2] >= -1.0)


def test_rigid_body_inertia_of_multibody_with_keyword_rho(caplog):
    body_1 = helpers.small_sphere_body("rigid", name="body_1")
    body_1.center_of_mass = (0.0, 0.0, 0.0)
    body_2 = body_1.translated_x(5.0, name="body_2")
    multi = Multibody([body_1, body_2])

    reference = multi.compute_rigid_body_inertia(rho=1025.0)
    with caplog.at_level("WARNING"):
        positional = multi.compute_rigid_body_inertia(1025.0)  # Deprecated
    assert "Deprecation warning" in caplog.text
    np.testing.assert_allclose(positional.values, reference.values)
    with pytest.raises(NotImplementedError):
        multi.compute_rigid_body_inertia(output_type="rigid_dofs")


def test_multibody_of_a_single_axisymmetric_body():
    mesh = cpt.mesh_sphere(resolution=(4, 8), axial_symmetry=True).immersed_part()
    assert isinstance(mesh, cpt.RotationSymmetricMesh)
    dofs = cpt.rigid_body_dofs(rotation_center=(0, 0, 0))
    body = cpt.FloatingBody(mesh=mesh, dofs=dofs, center_of_mass=(0, 0, -0.1), name="body")
    both = Multibody([body])
    assert isinstance(both.mesh, cpt.RotationSymmetricMesh)
    assert np.all(both.body_masks[0])

    # The hydrostatics in the dataset use a Multibody even for a single body
    ref_body = cpt.FloatingBody(mesh=mesh.merged(), dofs=dofs, center_of_mass=(0, 0, -0.1), name="body")
    dataset = cpt.io.xarray.compute_hydrostatics_dataset(body)
    ref_dataset = cpt.io.xarray.compute_hydrostatics_dataset(ref_body)
    for var in ["hydrostatic_stiffness", "inertia_matrix", "disp_mass", "center_of_buoyancy"]:
        ref = ref_dataset[var].values
        np.testing.assert_allclose(dataset[var].values, ref, atol=1e-8 * np.abs(ref).max(), err_msg=var)


def test_hydrostatics_of_axisymmetric_body_in_dataset():
    mesh = cpt.mesh_sphere(resolution=(4, 8), axial_symmetry=True).immersed_part()
    body = cpt.FloatingBody(mesh=mesh, dofs=cpt.rigid_body_dofs(rotation_center=(0, 0, 0)), center_of_mass=(0, 0, -0.1))
    test_matrix = xr.Dataset({"omega": [1.0], "radiating_dof": list(body.dofs)})
    dataset = helpers.solver().fill_dataset(test_matrix, body)
    assert "inertia_matrix" in dataset and "hydrostatic_stiffness" in dataset
