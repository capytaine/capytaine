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
"""Tests on meshes with all kinds of symmetries, by comparison with the merged mesh.
See also the tests specific to `ReflectionSymmetricMesh` and `RotationSymmetricMesh` in their own files."""

import pytest

import numpy as np

import capytaine_test_helpers as helpers


ALL_MESHES = {
    **{f"panel_{k}": v for k, v in helpers.symmetric_meshes_of_single_panel().items()},
    **{f"immersed_{k}": v for k, v in helpers.symmetric_meshes().items()},
    **{f"sphere_{k}": v for k, v in helpers.symmetric_spheres().items()},
}


@pytest.mark.parametrize("name", ALL_MESHES.keys())
def test_faces_of_symmetric_mesh(name):
    mesh = ALL_MESHES[name]
    merged = mesh.merged()
    assert mesh.vertices.shape == (mesh.nb_vertices, 3)
    assert mesh.faces.shape == (mesh.nb_faces, 4)
    np.testing.assert_allclose(mesh.vertices[mesh.faces], merged.vertices[merged.faces], atol=1e-7)
    np.testing.assert_allclose(mesh.faces_centers, merged.faces_centers, atol=1e-7)


@pytest.mark.parametrize("name", helpers.symmetric_spheres().keys())
def test_waterline_of_symmetric_mesh(name):
    mesh = helpers.symmetric_spheres()[name].immersed_part()
    merged = mesh.merged()
    assert mesh.nb_edges_waterline == 12
    np.testing.assert_array_equal(mesh.waterline_faces_indices, merged.waterline_faces_indices)
    np.testing.assert_allclose(mesh.waterline_edges_centers, merged.waterline_edges_centers, atol=1e-7)
    np.testing.assert_allclose(mesh.waterline_edges_normals, merged.waterline_edges_normals, atol=1e-6)
    np.testing.assert_allclose(mesh.length_edges_waterline, merged.length_edges_waterline, atol=1e-7)
