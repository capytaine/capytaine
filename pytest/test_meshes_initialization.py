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
import logging

import pytest
import numpy as np

from capytaine.meshes import Mesh


def test_single_face_mesh():
    v = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]])
    f = np.array([[0, 1, 2, 3]])
    mesh = Mesh(vertices=v, faces=f)
    assert mesh.nb_vertices == 4
    assert mesh.nb_faces == 1

    assert isinstance(mesh.faces_normals, np.ndarray)
    assert mesh.faces_normals.shape == (mesh.nb_faces, 3)
    assert np.allclose(mesh.faces_normals, np.array([[0.0, 0.0, 1.0]]))

    assert isinstance(mesh.faces_centers, np.ndarray)
    assert mesh.faces_centers.shape == (mesh.nb_faces, 3)
    assert np.allclose(mesh.faces_centers, np.array([0.5, 0.5, 0.0]))

    assert isinstance(mesh.faces_areas, np.ndarray)
    assert mesh.faces_areas.shape == (mesh.nb_faces,)
    assert np.allclose(mesh.faces_areas, np.array([1.0]))


def test_ignore_unused_vertices():
    v = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [2.0, 1.0, 0.0],
            [2.0, 3.0, 0.0],
            [2.0, 3.0, 8.0],
        ]
    )
    mesh = Mesh(vertices=v, faces=[[0, 1, 2, 3]])
    assert mesh.nb_faces == 1
    assert mesh.nb_vertices == 4


def test_ignore_duplicate_vertices():
    v = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ]
    )
    mesh = Mesh(vertices=v, faces=[[0, 1, 2, 3]])
    assert mesh.nb_faces == 1
    assert mesh.nb_vertices == 4


def test_ignore_duplicate_faces():
    v = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ]
    )
    mesh = Mesh(vertices=v, faces=[[0, 1, 2, 3], [1, 2, 3, 0]])
    assert mesh.nb_faces == 1
    assert mesh.nb_vertices == 4


def test_normal_orientation():
    v = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]])
    mesh1 = Mesh(vertices=v, faces=[[0, 1, 2, 3]])
    mesh2 = Mesh(vertices=v, faces=[[3, 2, 1, 0]])
    assert np.allclose(mesh1.faces_normals, -mesh2.faces_normals)


def test_areas_2():
    v = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 2.0, 0.0], [0.0, 2.0, 0.0]])
    mesh = Mesh(vertices=v, faces=[[0, 1, 2, 3]])
    assert np.allclose(mesh.faces_areas, [2.0])


def test_areas_4():
    v = np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 2.0, 0.0], [0.0, 2.0, 0.0]])
    mesh = Mesh(vertices=v, faces=[[0, 1, 2, 3]])
    assert np.allclose(mesh.faces_areas, [4.0])


def test_centers():
    v = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 2.0, 0.0]])
    mesh = Mesh(vertices=v, faces=[[0, 1, 2, 3]])
    assert np.allclose(
        mesh.faces_centers, [0.44444, 0.77777, 0.0], atol=1e-3
    )  # Center of mass of the panel
    assert np.allclose(
        mesh.faces_vertices_centers, [0.5, 0.75, 0.0], atol=1e-3
    )  # Mean of the vertices


def test_mesh_with_triangle():
    v = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]])
    f = np.array([[0, 1, 2, 2]])
    mesh = Mesh(vertices=v, faces=f)
    assert mesh.nb_faces == 1
    assert mesh.nb_vertices == 3
    assert np.allclose(mesh.faces_normals, np.array([[0.0, 0.0, 1.0]]))


def test_from_list_of_faces():
    # Alternative way to define a mesh: array of shape (nb_faces, 4, 3)
    mesh = Mesh.from_list_of_faces(
        [
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
            [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [1.0, 1.0, 0.0]],
            [[2.0, 0.0, 0.0], [3.0, 0.0, 0.0], [3.0, 1.0, 0.0], [2.0, 1.0, 0.0]],
        ]
    )
    assert mesh.nb_faces == 3
    assert mesh.nb_vertices == 8


def test_translation():
    v = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]])
    f = np.array([[0, 1, 2, 3]])
    mesh1 = Mesh(vertices=v, faces=f)
    mesh2 = mesh1.translated_x(1.0)
    assert mesh2.nb_faces == mesh1.nb_faces
    assert np.allclose(mesh2.faces_normals, mesh1.faces_normals)
    assert np.allclose(mesh2.faces_centers, np.array([1.5, 0.5, 0.0]))

    mesh3 = mesh1.translated_z(1.0)
    assert mesh2.nb_faces == mesh1.nb_faces
    assert np.allclose(mesh2.faces_normals, mesh1.faces_normals)
    assert np.allclose(mesh3.faces_centers, np.array([0.5, 0.5, 1.0]))


def test_rotation():
    # Test rotations around x-axis
    v = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]])
    f = np.array([[0, 1, 2, 3]])
    mesh1 = Mesh(vertices=v, faces=f)

    mesh2 = mesh1.rotated_x(angle=np.pi / 2)
    assert np.allclose(mesh2.faces_normals, np.array([[0.0, -1.0, 0.0]]))

    mesh3 = mesh1.rotated_x(angle=-np.pi / 2)
    assert np.allclose(mesh3.faces_normals, np.array([[0.0, 1.0, 0.0]]))

    mesh4 = mesh1.rotated_x(angle=np.pi)
    assert np.allclose(mesh4.faces_normals, np.array([[0.0, 0.0, -1.0]]))

def test_mirrored():
    v = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]])
    f = np.array([[0, 1, 2, 3]])
    mesh1 = Mesh(vertices=v, faces=f)

    mesh2 = mesh1.mirrored("xOz")
    assert np.all(mesh2.vertices[:, 1] <= 0.0)
    assert np.allclose(mesh2.faces_normals, np.array([[0.0, 0.0, 1.0]]))

    mesh3 = mesh1.mirrored("yOz")
    assert np.all(mesh3.vertices[:, 0] <= 0.0)
    assert np.allclose(mesh3.faces_normals, np.array([[0.0, 0.0, 1.0]]))


@pytest.mark.parametrize("plane", ["xOz", "yOz"])
def test_mirrored_non_planar_quad(plane):
    v = np.array([[1.0, 0.5, -1.0], [2.0, 0.5, -1.3], [2.0, 1.5, -1.0], [1.0, 1.7, -1.5]])
    mesh = Mesh(vertices=v, faces=[[0, 1, 2, 3]], auto_check=False)
    mirrored = mesh.mirrored(plane)
    reflection = np.array([1.0, -1.0, 1.0]) if plane == "xOz" else np.array([-1.0, 1.0, 1.0])
    np.testing.assert_allclose(mirrored.faces_centers, mesh.faces_centers * reflection, rtol=1e-14)
    np.testing.assert_allclose(mirrored.faces_normals, mesh.faces_normals * reflection, rtol=1e-14)
    np.testing.assert_allclose(mirrored.faces_areas, mesh.faces_areas, rtol=1e-14)
    np.testing.assert_allclose(mirrored.faces_radiuses, mesh.faces_radiuses, rtol=1e-14)


def test_radius_does_not_depend_on_first_vertex():
    # Planar trapezoid, whose vertices are not all at the same distance from the center
    v = np.array([[0.0, 0.0, 0.0], [3.0, 0.0, 0.0], [2.0, 1.0, 0.0], [1.0, 1.0, 0.0]])
    radii = [Mesh(vertices=v, faces=[list(np.roll([0, 1, 2, 3], k))]).faces_radiuses[0] for k in range(4)]
    center = Mesh(vertices=v, faces=[[0, 1, 2, 3]]).faces_centers[0]
    np.testing.assert_allclose(radii, np.linalg.norm(v - center, axis=1).max())


def test_add_meshes():
    mesh1 = Mesh.from_list_of_faces(
        [
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        ],
        faces_metadata={"foo": [1.0]}
    )

    mesh2 = Mesh.from_list_of_faces(
        [
            [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [1.0, 1.0, 0.0]],
        ],
        faces_metadata={"foo": [2.0]}
    )

    joined_mesh = mesh1 + mesh2
    assert joined_mesh.nb_faces == 2
    assert joined_mesh.nb_vertices == 6  # Duplicate vertices had been removed
    assert np.all(joined_mesh.faces_metadata["foo"] == np.array([1.0, 2.0]))


def test_join_meshes_with_metadata(caplog):
    v = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ]
    )
    f = [[0, 1, 2],]
    metadata_1 = {"foo": np.array([1.0]), "bar": np.array([2.0])}
    mesh_1 = Mesh(vertices=v, faces=f, faces_metadata=metadata_1)
    metadata_2 = {"foo": np.array([1.0])}
    mesh_2 = Mesh(vertices=v+np.array([0.0, 0.0, 1.0]), faces=f, faces_metadata=metadata_2)
    with caplog.at_level(logging.WARNING):
        joined = mesh_1 + mesh_2
    assert "foo" in joined.faces_metadata.keys()
    assert "bar" not in joined.faces_metadata.keys()
    assert "bar" in caplog.text


def test_join_meshes_return_masks():
    mesh1 = Mesh.from_list_of_faces(
        [
            [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 1.0, 0.0]],
        ]
    )
    mesh2 = Mesh.from_list_of_faces(
        [
            [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [2.0, 1.0, 0.0], [1.0, 1.0, 0.0]],
        ]
    )
    joined, masks = Mesh.join_meshes(mesh1, mesh2, name="bar", return_masks=True)
    assert np.allclose(joined.faces_centers[masks[0], :], mesh1.faces_centers[:, :])
    assert np.allclose(joined.faces_centers[masks[1], :], mesh2.faces_centers[:, :])


def test_leading_count_column_uniform_quads():
    """Test that leading count column is properly stripped for uniform quad meshes."""
    v = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.0, 1.0, 0.0],
        ]
    )
    # Both faces are quads with leading count=4
    f = np.array([[4, 0, 1, 2, 3], [4, 1, 4, 5, 2]])
    mesh = Mesh(vertices=v, faces=f, auto_clean=False, auto_check=False)

    # The count column should be stripped
    assert mesh.faces.shape == (2, 4)
    assert mesh._faces == [[0, 1, 2, 3], [1, 4, 5, 2]]
    assert mesh.nb_faces == 2


def test_leading_count_column_mixed_triangles_quads():
    """Test that leading count column is properly stripped for mixed triangle/quad meshes."""
    v = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [2.0, 1.0, 0.0],
            [2.0, 0.0, 0.0],
        ]
    )
    # First face: quad (4 vertices), Second face: triangle (3 vertices, padded)
    f = np.array([[4, 0, 1, 2, 3], [3, 1, 5, 4, 1]])
    mesh = Mesh(vertices=v, faces=f, auto_clean=False, auto_check=False)

    # The count column should be stripped
    assert mesh.faces.shape == (2, 4)
    assert mesh._faces == [[0, 1, 2, 3], [1, 5, 4, 1]]
    assert mesh.nb_faces == 2


def test_no_leading_count_column():
    """Test that faces without leading count column are processed correctly."""
    v = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ]
    )
    # Normal face definition without count column
    f = np.array([[0, 1, 2, 3]])
    mesh = Mesh(vertices=v, faces=f, auto_clean=False, auto_check=False)

    # Should remain unchanged
    assert mesh.faces.shape == (1, 4)
    assert mesh._faces == [[0, 1, 2, 3]]
    assert mesh.nb_faces == 1


def test_leading_count_column_triangles_only():
    """Test that leading count column works for triangle-only meshes."""
    v = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.5, 0.5, 1.0],
        ]
    )
    # Two triangles with leading count=3 (padded to make uniform array)
    f = np.array([[3, 0, 1, 4, 4], [3, 1, 2, 4, 4]])
    mesh = Mesh(vertices=v, faces=f, auto_clean=False, auto_check=False)

    # The count column should be stripped
    assert mesh.faces.shape == (2, 4)
    assert mesh._faces == [[0, 1, 4, 4], [1, 2, 4, 4]]
    assert mesh.nb_faces == 2


def test_faces_as_list_no_count_column():
    """Test that list input is not affected by count column detection."""
    v = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ]
    )
    # List input with values that could be misinterpreted as count
    f = [[4, 0, 1, 2], [3, 1, 2, 3]]
    mesh = Mesh(vertices=v, faces=f, auto_clean=False, auto_check=False)

    # List input should pass through unchanged
    assert mesh._faces == [[4, 0, 1, 2], [3, 1, 2, 3]]
    assert mesh.nb_faces == 2


def test_degenerate_vertices_indices_in_face(caplog):
    v = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ]
    )
    f = [[0, 1, 2], [0, 0, 1, 1]]
    metadata = {"scalar": np.array([1, 2]), "vector": np.array([[1, 1, 1], [2, 2, 2]])}
    with caplog.at_level(logging.DEBUG):
        mesh = Mesh(vertices=v, faces=f, faces_metadata=metadata)
    assert "Dropping 1 degenerate faces" in caplog.text
    assert mesh.faces_metadata["scalar"].shape == (1,)
    assert mesh.faces_metadata["vector"].shape == (1, 3)


def test_extract_faces_with_metadata():
    mesh = Mesh.from_list_of_faces(
        [
            [[float(i), 0.0, 0.0], [i+1.0, 0.0, 0.0], [i+1.0, 1.0, 0.0], [float(i), 1.0, 0.0]]
            for i in range(4)
        ],
        faces_metadata={"foo": np.arange(4.0)}
    )
    for faces_id in ([1, 3], np.array([1, 3]), slice(1, None, 2), np.array([False, True, False, True])):
        extracted = mesh.extract_faces(faces_id)
        assert extracted.nb_faces == 2
        assert np.allclose(extracted.faces_centers, mesh.faces_centers[[1, 3], :])
        assert np.allclose(extracted.faces_metadata["foo"], [1.0, 3.0])
