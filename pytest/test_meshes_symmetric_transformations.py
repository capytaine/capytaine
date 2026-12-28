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
"""Transformations of symmetric meshes give the same results as the same transformations of the merged mesh."""
from functools import lru_cache

import pytest

import numpy as np

import capytaine as cpt
from capytaine.meshes import Mesh, ReflectionSymmetricMesh, RotationSymmetricMesh


@lru_cache
def symmetric_meshes():
    sphere = cpt.mesh_sphere(radius=1.0, resolution=(6, 12))
    quarter = sphere.extract_wedge(n=4)
    third = sphere.extract_wedge(n=3)
    sixth = sphere.extract_wedge(n=6)
    meshes = {
        "reflection_xOz": ReflectionSymmetricMesh(sphere.clipped(origin=(0, 0, 0), normal=(0, 1, 0)), plane="xOz"),
        "reflection_yOz": ReflectionSymmetricMesh(sphere.clipped(origin=(0, 0, 0), normal=(1, 0, 0)), plane="yOz"),
        "nested_reflections": ReflectionSymmetricMesh(ReflectionSymmetricMesh(quarter, plane="xOz"), plane="yOz"),
        "nested_reflections_other_order": ReflectionSymmetricMesh(ReflectionSymmetricMesh(quarter, plane="yOz"), plane="xOz"),
        "rotation": RotationSymmetricMesh(third, n=3),
        "rotation_z-": RotationSymmetricMesh(third, n=3, axis="z-"),
        "dihedral": RotationSymmetricMesh(ReflectionSymmetricMesh(sixth, plane="xOz"), n=3),
        "reflection_of_rotation": ReflectionSymmetricMesh(RotationSymmetricMesh(sixth, n=3), plane="xOz"),
    }
    # Metadata to check that they stay on the right faces.
    return {name: mesh.with_metadata(original_center=mesh.faces_centers, original_normal=mesh.faces_normals)
            for name, mesh in meshes.items()}


MESHES = list(symmetric_meshes().keys())


@pytest.mark.parametrize("name", MESHES)
@pytest.mark.parametrize("transform", [
    *(lambda m, shift=shift: m.translated(shift)
      for shift in [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1), (0, -1, -1), (-1, -1, 0)]),
    lambda m: m.rotated_x(0.4),
    lambda m: m.rotated_z(0.4),
    lambda m: m.rotated_z(np.pi),
    lambda m: m.mirrored("xOz"),
    lambda m: m.mirrored("yOz"),
    lambda m: m.copy(),
    lambda m: m.extract_faces([1, 5, 9]),
])
def test_transformation(name, transform):
    mesh = symmetric_meshes()[name]
    new_mesh = transform(mesh)
    reference = transform(mesh.merged())
    np.testing.assert_allclose(new_mesh.faces_centers, reference.faces_centers, atol=1e-7)
    np.testing.assert_allclose(new_mesh.faces_normals, reference.faces_normals, atol=1e-7)
    np.testing.assert_allclose(new_mesh.faces_areas, reference.faces_areas, atol=1e-7)
    np.testing.assert_allclose(new_mesh.faces_metadata["original_center"], reference.faces_metadata["original_center"], atol=1e-7)


@pytest.mark.parametrize("name", MESHES)
@pytest.mark.parametrize("origin, normal", [
    ((0, 0, -0.2), (0, 0, 1)),
    ((0, 0, 0.1), (0, 0, -1)),
    ((0.2, 0, 0), (1, 0, 0)),
    ((0.2, 0, 0), (-1, 0, 0)),
    ((0, 0.2, 0), (0, 1, 0)),
    ((0, 0.2, 0), (0, -1, 0)),
    ((0.1, 0, 0), (1, 0, 1)),
    ((0, 0.1, 0), (0, 1, 1)),
    ((0.1, 0, 0), (1, 1, 0)),
])
def test_clipped(name, origin, normal):
    mesh = symmetric_meshes()[name]
    clipped = mesh.clipped(origin=origin, normal=normal)
    reference = mesh.merged().clipped(origin=origin, normal=normal)
    # The cut faces might be split differently, so only integrals over the surface are compared.
    assert np.all((clipped.vertices - origin) @ normal < 1e-6)
    for field in [lambda m: np.ones(m.nb_faces), lambda m: m.faces_centers.T, lambda m: m.faces_normals.T]:
        np.testing.assert_allclose(field(clipped) @ clipped.faces_areas, field(reference) @ reference.faces_areas, atol=1e-6)
    # The faces are planar: the normal does not change when a face is cut.
    np.testing.assert_allclose(clipped.faces_metadata["original_normal"], clipped.faces_normals, atol=1e-6)


@pytest.mark.parametrize("plane, normal, symmetry_is_kept", [
    ("xOz", (1, 0, 0), True), ("xOz", (0, 1, 0), False), ("xOz", (0, 0, 1), True), ("xOz", (1, 0, 1), True), ("xOz", (0, 1, 1), False),
    ("yOz", (1, 0, 0), False), ("yOz", (0, 1, 0), True), ("yOz", (0, 0, 1), True), ("yOz", (1, 0, 1), False), ("yOz", (0, 1, 1), True),
])
def test_reflection_symmetry_kept_by_clipping(plane, normal, symmetry_is_kept):
    clipped = symmetric_meshes()[f"reflection_{plane}"].clipped(origin=(0, 0, 0), normal=normal)
    assert isinstance(clipped, ReflectionSymmetricMesh if symmetry_is_kept else Mesh)


@pytest.mark.parametrize("name", MESHES)
@pytest.mark.parametrize("other", [
    lambda m: m.translated_z(-3.0),
    lambda m: m.translated_z(-3.0).mirrored("yOz"),
    lambda m: m.merged().translated_z(-3.0),
    lambda m: m.translated_x(5.0),
], ids=["same_symmetry", "mirrored", "merged", "translated_x"])
def test_join(name, other):
    mesh = symmetric_meshes()[name]
    other_mesh = other(mesh)
    # Metadata following the faces whatever their order
    mesh, other_mesh = (m.with_metadata(center=m.faces_centers) for m in (mesh, other_mesh))
    joined, masks = mesh.join_meshes(other_mesh, return_masks=True)
    np.testing.assert_allclose(joined.faces_metadata["center"], joined.faces_centers, atol=1e-7)
    # The faces of each of the initial meshes are still in the same order.
    np.testing.assert_allclose(joined.faces_centers[masks[0]], mesh.faces_centers, atol=1e-7)
    np.testing.assert_allclose(joined.faces_centers[masks[1]], other_mesh.faces_centers, atol=1e-7)
    np.testing.assert_allclose((mesh + other_mesh).faces_centers, joined.faces_centers)


@pytest.mark.parametrize("name", MESHES)
def test_join_keeps_nested_symmetries(name):
    mesh = symmetric_meshes()[name]
    joined = mesh + mesh.translated_z(-3.0) + mesh.translated_z(-6.0)
    assert joined.nb_faces == 3*mesh.nb_faces

    def structure(m):
        if isinstance(m, ReflectionSymmetricMesh):
            return ("reflection", m.plane, structure(m.half))
        elif isinstance(m, RotationSymmetricMesh):
            return ("rotation", m.n, m.axis, structure(m.wedge))
        else:
            return "mesh"
    assert structure(joined) == structure(mesh)


@pytest.mark.parametrize("name", MESHES)
def test_name_of_copy(name):
    mesh = symmetric_meshes()[name].copy(name="foo")
    assert mesh.name == "foo"
    assert mesh.copy().name == "foo"
    assert mesh.copy(name="bar").name == "bar"


def test_translated_axisymmetric_body():
    mesh = cpt.mesh_sphere(resolution=(4, 8), axial_symmetry=True).immersed_part()
    body = cpt.FloatingBody(mesh=mesh, lid_mesh=mesh.generate_lid(), dofs=cpt.rigid_body_dofs(rotation_center=(0, 0, 0)), center_of_mass=(0, 0, 0))
    translated = body.translated_y(-10.0)
    np.testing.assert_allclose(translated.mesh.faces_centers, body.mesh.faces_centers + (0, -10, 0), atol=1e-7)
    np.testing.assert_allclose(translated.lid_mesh.faces_centers, body.lid_mesh.faces_centers + (0, -10, 0), atol=1e-7)
    np.testing.assert_allclose(translated.center_of_mass, (0, -10, 0))
