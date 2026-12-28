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
"""Consistency of the vertices, faces and waterline of symmetric meshes with the ones of the merged mesh."""
from functools import lru_cache

import pytest

import numpy as np

import capytaine as cpt
import capytaine_test_helpers as helpers
from capytaine.meshes import ReflectionSymmetricMesh, RotationSymmetricMesh
from capytaine.meshes.geometry import connected_components, connected_components_of_waterline


@lru_cache
def floating_symmetric_meshes():
    sphere = cpt.mesh_sphere(radius=1.0, resolution=(6, 12)).immersed_part()
    half = sphere.clipped(origin=(0, 0, 0), normal=(1, 0, 0))
    quarter = half.clipped(origin=(0, 0, 0), normal=(0, 1, 0))
    return {
        "reflection": ReflectionSymmetricMesh(half, plane="yOz"),
        "nested_reflections": ReflectionSymmetricMesh(ReflectionSymmetricMesh(quarter, plane="xOz"), plane="yOz"),
        "rotation": RotationSymmetricMesh(sphere.extract_wedge(n=3), n=3),
        "rotation_z-": RotationSymmetricMesh(sphere.extract_wedge(n=3), n=3, axis="z-"),
        "dihedral": RotationSymmetricMesh(ReflectionSymmetricMesh(sphere.extract_wedge(n=6), plane="xOz"), n=3),
    }


ALL_MESHES = {
    **{f"panel_{k}": v for k, v in helpers.symmetric_meshes_of_single_panel().items()},
    **{f"immersed_{k}": v for k, v in helpers.symmetric_meshes().items()},
    **{f"floating_{k}": v for k, v in floating_symmetric_meshes().items()},
}


@pytest.mark.parametrize("name", ALL_MESHES.keys())
def test_faces_of_symmetric_mesh(name):
    mesh = ALL_MESHES[name]
    merged = mesh.merged()
    assert mesh.vertices.shape == (mesh.nb_vertices, 3)
    assert mesh.faces.shape == (mesh.nb_faces, 4)
    np.testing.assert_allclose(mesh.vertices[mesh.faces], merged.vertices[merged.faces], atol=1e-7)
    np.testing.assert_allclose(mesh.faces_centers, merged.faces_centers, atol=1e-7)


@pytest.mark.parametrize("name", floating_symmetric_meshes().keys())
def test_waterline_of_symmetric_mesh(name):
    mesh = floating_symmetric_meshes()[name]
    merged = mesh.merged()
    assert mesh.nb_edges_waterline == 12
    np.testing.assert_array_equal(mesh.waterline_faces_indices, merged.waterline_faces_indices)
    np.testing.assert_allclose(mesh.waterline_edges_centers, merged.waterline_edges_centers, atol=1e-7)
    np.testing.assert_allclose(mesh.waterline_edges_normals, merged.waterline_edges_normals, atol=1e-6)
    np.testing.assert_allclose(mesh.length_edges_waterline, merged.length_edges_waterline, atol=1e-7)


@pytest.mark.parametrize("name", floating_symmetric_meshes().keys())
def test_connected_components_of_symmetric_mesh(name):
    # The mesh is not split along its seams
    mesh = floating_symmetric_meshes()[name]
    assert [c.nb_faces for c in connected_components(mesh)] == [mesh.nb_faces]
    assert len(connected_components_of_waterline(mesh)) == 1


def test_connected_components_of_two_symmetric_bodies():
    mesh = ReflectionSymmetricMesh(helpers.small_sphere_mesh().translated_x(3.0), plane="yOz")
    assert len(connected_components(mesh)) == 2
    assert len(connected_components_of_waterline(mesh)) == 2
