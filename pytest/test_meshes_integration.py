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

@pytest.mark.parametrize("radius", [0.8, 1., 2.8])
def test_integration_on_circle(radius):
    mesh_sphere = cpt.mesh_sphere(radius=radius, resolution=(10, 50), axial_symmetry=True).immersed_part()
    integral_sphere = mesh_sphere.waterline_integral(np.ones(mesh_sphere.nb_edges_waterline))
    assert np.isclose(integral_sphere, 2*np.pi*radius, rtol=1e-3)


@pytest.mark.parametrize("l, L, h", [(2, 3, 4), (1, 1, 1), (4.8, 0.1, 2.1)])
def test_integration_on_rectangle(l, L, h):
    mesh_rectangle = cpt.mesh_parallelepiped(size=(l,L,h), reflection_symmetry=True).immersed_part()
    integral_rectangle = mesh_rectangle.waterline_integral(np.ones(mesh_rectangle.nb_edges_waterline))
    assert np.isclose(integral_rectangle, 2*(l+L))


def test_waterline_faces_indices():
    mesh = cpt.mesh_parallelepiped(size=(2, 3, 4), resolution=(4, 4, 4)).immersed_part()
    assert mesh.waterline_faces_indices.shape == (mesh.nb_edges_waterline,)
    faces = mesh.faces[mesh.waterline_faces_indices]
    assert np.all(faces == mesh.faces_waterline)
    # Both ends of each edge are vertices of the face containing it.
    assert all(set(edge) <= set(face) for edge, face in zip(mesh.edges_waterline, faces))
    assert np.allclose(mesh.faces_normals[mesh.waterline_faces_indices], mesh.waterline_edges_normals)


def test_waterline_faces_indices_of_submerged_mesh():
    mesh = cpt.mesh_sphere(center=(0, 0, -3)).immersed_part()
    assert mesh.waterline_faces_indices.shape == (0,)


def mesh_of_single_face(vertices):
    return cpt.Mesh(vertices=np.array(vertices, dtype=float), faces=[list(range(len(vertices)))], auto_clean=False, auto_check=False)


def test_waterline_ignores_diagonal():
    # Warped face, touching the free surface at two opposite vertices only
    mesh = mesh_of_single_face([(0, 0, 0), (1, -1, -0.1), (2, 0, 0), (1, 1, -0.1)])
    assert mesh.nb_edges_waterline == 0


def test_waterline_with_several_edges_in_a_face():
    # Vertical face with an additional vertex in the middle of its upper side
    mesh = mesh_of_single_face([(0, 0, 0), (1, 0, 0), (2, 0, 0), (1, 0, -1)])
    assert [set(edge) for edge in mesh.edges_waterline] == [{0, 1}, {1, 2}]
    assert list(mesh.waterline_faces_indices) == [0, 0]
    assert np.isclose(mesh.waterline_integral(np.ones(2)), 2.0)
    assert np.allclose(np.abs(mesh.waterline_edges_normals), [(0, 1, 0), (0, 1, 0)])


@pytest.mark.parametrize("i_first", range(4))
def test_waterline_of_quad_for_all_orders_of_vertices(i_first):
    vertices = [(0, 0, 0), (1, 0, 0), (1, 0, -1), (0, 0, -1)]
    mesh = mesh_of_single_face(vertices[i_first:] + vertices[:i_first])
    assert np.allclose(mesh.waterline_edges_centers, [(0.5, 0, 0)])


@pytest.mark.parametrize("i_first", range(3))
def test_waterline_of_triangle(i_first):
    vertices = [(0, 0, 0), (1, 0, 0), (0.5, 0, -1)]
    mesh = mesh_of_single_face(vertices[i_first:] + vertices[:i_first])
    assert np.allclose(mesh.waterline_edges_centers, [(0.5, 0, 0)])


@pytest.mark.parametrize("vertices", [
    [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)],
    [(0, 0, 0), (1, 0, 0), (1, 1, 0)],
], ids=["quad", "triangle"])
def test_waterline_ignores_horizontal_faces(vertices):
    assert mesh_of_single_face(vertices).nb_edges_waterline == 0


def test_waterline_of_cylinder_with_cap_on_free_surface():
    mesh = cpt.mesh_vertical_cylinder(radius=1.0, length=2.0, center=(0, 0, -1), resolution=(2, 8, 2))
    assert mesh.nb_edges_waterline == 8
    assert np.allclose(mesh.waterline_edges_normals[:, 2], 0.0)
