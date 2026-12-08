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
import xarray as xr

import capytaine as cpt
import capytaine_test_helpers as helpers

from capytaine.io.xarray import problems_from_dataset, separate_complex_values, merge_complex_values


#######################################################################
#                       Problems from datasets                        #
#######################################################################

def test_problems_from_dataset():
    sphere = helpers.small_sphere_body(["Heave"], name="sphere")
    dset = xr.Dataset(coords={'omega': [0.5, 1.0, 1.5],
                              'radiating_dof': ["Heave"],
                              'wave_direction': [0.0],
                              'water_depth': [np.inf]})

    problems = problems_from_dataset(dset, [sphere])
    assert cpt.RadiationProblem(body=sphere, omega=0.5, radiating_dof="Heave") in problems
    assert len(problems) == 6
    assert len([problem for problem in problems if isinstance(problem, cpt.DiffractionProblem)]) == 3

    shifted_sphere = sphere.translated_y(5.0, name="shifted_sphere")
    dset = xr.Dataset(coords={'omega': [0.5, 1.0, 1.5],
                              'radiating_dof': ["Heave"],
                              'wave_direction': [0.0]})
    with pytest.raises(DeprecationWarning):
        problems_from_dataset(dset, [sphere, shifted_sphere])


def test_problems_from_dataset_incomplete_test_matrix():
    body = helpers.small_sphere_body()
    test_matrix = xr.Dataset(coords={
        "omega": np.linspace(0, 1, 2),
        })
    with pytest.raises(ValueError):
        problems_from_dataset(test_matrix, body)


def test_problems_from_dataset_with_wavelength():
    sphere = helpers.small_sphere_body(["Heave"])
    dset = xr.Dataset(coords={'wavelength': [12.0], 'radiating_dof': ["Heave"]})
    problems = problems_from_dataset(dset, sphere)
    for pb in problems:
        assert np.isclose(pb.wavelength, 12.0)


def test_problems_from_dataset_with_too_many_frequencies():
    sphere = helpers.small_sphere_body(["Heave"])
    dset = xr.Dataset(coords={'wavelength': [12.0], 'period': [3.0], 'radiating_dof': ["Heave"]})
    with pytest.raises(ValueError, match="at most one"):
        problems_from_dataset(dset, sphere)


def test_problems_from_dataset_without_list():
    sphere = helpers.small_sphere_body(["Heave"])
    dset = xr.Dataset(coords={'omega': 1.5, 'radiating_dof': "Heave"})
    problems = problems_from_dataset(dset, sphere)
    assert all(pb.omega == 1.5 for pb in problems)
    assert all(pb.radiating_dof == "Heave" for pb in problems)


def test_problems_from_dataset_without_list_with_too_many_frequencies():
    sphere = helpers.small_sphere_body(["Heave"])
    dset = xr.Dataset(coords={'omega': 1.5, 'period': 1.5, 'radiating_dof': "Heave"})
    with pytest.raises(ValueError, match="at most one"):
        problems_from_dataset(dset, sphere)


#######################################################################
#                         Assemble dataframes                         #
#######################################################################

def test_assemble_dataframe():
    sphere = helpers.small_sphere_body()
    solver = helpers.solver()
    pb_1 = cpt.DiffractionProblem(body=sphere, wave_direction=1.0, omega=1.0)
    res_1 = solver.solve(pb_1)
    df1 = cpt.assemble_dataframe([res_1])
    assert "diffraction_force" in df1
    assert "added_mass" not in df1

    pb_2 = cpt.RadiationProblem(body=sphere, radiating_dof="Surge", omega=1.0)
    res_2 = solver.solve(pb_2)
    df2 = cpt.assemble_dataframe([res_2])
    assert "added_mass" in df2
    assert "diffraction_force" not in df2

    df12 = cpt.assemble_dataframe([res_1, res_2])
    assert "diffraction_force" in df12
    assert "added_mass" in df12


def test_assemble_dataframe_with_infinite_free_surface():
    sphere = helpers.small_sphere_body()
    solver = helpers.solver()
    pb = cpt.RadiationProblem(body=sphere, free_surface=np.inf)
    res = solver.solve(pb)
    df = cpt.assemble_dataframe([res])
    assert "free_surface" in df


#######################################################################
#                          Assemble matrices                          #
#######################################################################

def test_assemble_matrices():
    sphere = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    pbs = [cpt.DiffractionProblem(body=sphere, wave_direction=1.0, omega=1.0),
           cpt.RadiationProblem(body=sphere, wave_direction=1.0, radiating_dof="Heave")]
    res = solver.solve_all(pbs)
    A, B, F = cpt.assemble_matrices(res)
    assert A.shape == (1, 1)
    assert A.dtype == np.float64
    assert B.shape == (1, 1)
    assert B.dtype == np.float64
    assert F.shape == (1,)
    assert F.dtype == np.complex128


def test_assemble_matrices_rad_only():
    sphere = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    pbs = [cpt.RadiationProblem(body=sphere, wave_direction=1.0, radiating_dof="Heave")]
    res = solver.solve_all(pbs)
    A, B, F = cpt.assemble_matrices(res)
    assert A.shape == (1, 1)
    assert A.dtype == np.float64
    assert B.shape == (1, 1)
    assert B.dtype == np.float64
    assert F is None


def test_assemble_matrices_dif_only():
    sphere = helpers.small_sphere_body()
    solver = helpers.solver()
    pbs = [cpt.DiffractionProblem(body=sphere, wave_direction=1.0, omega=1.0)]
    res = solver.solve_all(pbs)
    A, B, F = cpt.assemble_matrices(res)
    assert A is None
    assert B is None
    assert F.shape == (1,)
    assert F.dtype == np.complex128


def test_assemble_matrices_no_data():
    with pytest.raises(ValueError):
        cpt.assemble_matrices([])


def test_assemble_matrices_frequency_order():
    sphere = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    # The matrices should be ordered like the input results, and not sorted by
    # increasing frequency as in `assemble_dataset`.
    # See https://github.com/capytaine/capytaine/issues/797
    omegas = [1.5, 0.5, 1.0]  # deliberately not sorted
    # Solve one by one to keep the results in the requested (unsorted) order.
    res = [solver.solve(cpt.RadiationProblem(body=sphere, radiating_dof="Heave", omega=omega))
           for omega in omegas]

    A, B, _ = cpt.assemble_matrices(res)

    expected_A = np.array([r.added_mass["Heave"] for r in res])
    expected_B = np.array([r.radiation_damping["Heave"] for r in res])
    np.testing.assert_allclose(A.squeeze(), expected_A)
    np.testing.assert_allclose(B.squeeze(), expected_B)

#######################################################################
#                          Assemble dataset                           #
#######################################################################

def test_assemble_dataset():
    sphere = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    pb_1 = cpt.DiffractionProblem(body=sphere, wave_direction=1.0, omega=1.0)
    res_1 = solver.solve(pb_1)
    ds1 = cpt.assemble_dataset([res_1])
    assert "diffraction_force" in ds1
    assert "added_mass" not in ds1

    pb_2 = cpt.RadiationProblem(body=sphere, radiating_dof="Heave", omega=1.0)
    res_2 = solver.solve(pb_2)
    ds2 = cpt.assemble_dataset([res_2])
    assert "added_mass" in ds2
    assert "diffraction_force" not in ds2

    ds12 = cpt.assemble_dataset([res_1, res_2])
    assert "diffraction_force" in ds12
    assert "added_mass" in ds12


def test_variables_attrs():
    sphere = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    pb = cpt.RadiationProblem(body=sphere, omega=1.0, radiating_dof="Heave")
    ds = cpt.assemble_dataset([solver.solve(pb)])
    assert 'long_name' in ds.omega.attrs
    assert 'long_name' in ds.wavenumber.attrs
    assert 'long_name' in ds.freq.attrs
    assert 'long_name' in ds.added_mass.attrs


def test_assemble_dataset_with_infinite_free_surface(caplog):
    sphere = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    pb = cpt.RadiationProblem(body=sphere, free_surface=np.inf)
    res = solver.solve(pb)
    with caplog.at_level("WARNING"):
        ds = cpt.assemble_dataset([res])
    assert "ignored" in caplog.text
    assert len(ds) == 0


def test_assemble_dataset_with_nans():
    sphere = helpers.small_sphere_body(["Heave"])
    pb = cpt.DiffractionProblem(body=sphere, wave_direction=1.0, omega=1.0)
    res = pb.make_results_container(forces={dof: np.nan for dof in pb.influenced_dofs})
    ds = cpt.assemble_dataset([res])
    assert 'diffraction_force' in ds
    assert np.all(np.isnan(ds.diffraction_force.values))


def test_fill_dataset():
    sphere = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    sphere.add_all_rigid_body_dofs()
    test_matrix = xr.Dataset(coords={'omega': [1.0, 2.0, 3.0], 'wave_direction': [0, np.pi/2], 'radiating_dof': ['Heave']})
    dataset = solver.fill_dataset(test_matrix, [sphere])
    assert dataset['added_mass'].data.shape == (3, 6, 1)
    assert dataset['Froude_Krylov_force'].data.shape == (3, 2, 6)


def test_fill_dataset_with_freqs():
    sphere = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    f_range = np.linspace(0.1, 1, 3)
    test_matrix = xr.Dataset(coords={'freq': f_range, 'wave_direction': [0, np.pi/2], 'radiating_dof': ['Heave']})
    dataset = solver.fill_dataset(test_matrix, [sphere])
    np.testing.assert_allclose(dataset.coords['freq'], f_range)
    assert set(dataset.added_mass.dims) == {'freq', 'radiating_dof', 'influenced_dof'}
    assert set(dataset.freq.dims) == {'freq'}
    assert set(dataset.wavelength.dims) == {'freq'}
    assert set(dataset.omega.dims)      == {'freq'}
    assert set(dataset.period.dims)     == {'freq'}


def test_fill_dataset_with_wavenumbers():
    sphere = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    k_range = np.linspace(1.0, 3.0, 3)
    test_matrix = xr.Dataset(coords={'wavenumber': k_range, 'wave_direction': [0, np.pi/2], 'radiating_dof': ['Heave']})
    dataset = solver.fill_dataset(test_matrix, [sphere])
    np.testing.assert_allclose(dataset.coords['wavenumber'], k_range)
    assert set(dataset.added_mass.dims) == {'wavenumber', 'radiating_dof', 'influenced_dof'}
    assert set(dataset.wavenumber.dims) == {'wavenumber'}
    assert set(dataset.wavelength.dims) == {'wavenumber'}
    assert set(dataset.omega.dims)      == {'wavenumber'}
    assert set(dataset.period.dims)     == {'wavenumber'}


def test_fill_dataset_with_periods():
    sphere = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    T_range = np.linspace(1.0, 3.0, 3)
    test_matrix = xr.Dataset(coords={'period': T_range, 'wave_direction': [0, np.pi/2], 'radiating_dof': ['Heave']})
    dataset = solver.fill_dataset(test_matrix, sphere)

    np.testing.assert_allclose(sorted(dataset.coords['period']), sorted(T_range))
    assert set(dataset.added_mass.dims) == {'period', 'radiating_dof', 'influenced_dof'}
    assert set(dataset.wavenumber.dims) == {'period'}
    assert set(dataset.wavelength.dims) == {'period'}
    assert set(dataset.omega.dims)      == {'period'}
    assert set(dataset.period.dims)     == {'period'}


def test_fill_dataset_with_wavenumbers_and_several_water_depths():
    sphere = helpers.small_sphere_body(["Heave"])
    solver = helpers.solver()
    k_range = np.linspace(1.0, 3.0, 3)
    test_matrix = xr.Dataset(coords={
        'wavenumber': k_range, 'radiating_dof': ['Heave'], 'water_depth': [4.0, 6.0],
    })
    dataset = solver.fill_dataset(test_matrix, sphere)

    np.testing.assert_allclose(dataset.coords['wavenumber'], k_range)
    assert set(dataset.added_mass.dims) == {'wavenumber', 'radiating_dof', 'influenced_dof', 'water_depth'}
    assert set(dataset.wavenumber.dims) == {'wavenumber'}
    assert set(dataset.wavelength.dims) == {'wavenumber'}
    assert set(dataset.omega.dims)      == {'wavenumber', 'water_depth'}
    assert set(dataset.period.dims)     == {'wavenumber', 'water_depth'}


def test_failed_resolution_in_dataset():
    sphere = helpers.small_sphere_body(["Heave"])
    broken_bem_solver = helpers.broken_bem_solver()
    test_matrix = xr.Dataset(coords={"wavenumber": np.linspace(0.1, 5.0, 5), "wave_direction": [0.0], "radiating_dof": ["Heave"]})
    ds = broken_bem_solver.fill_dataset(test_matrix, sphere)
    assert len(ds.wavenumber) == 5
    failed = ds.wavenumber < 2.0
    assert np.all(np.isnan(ds.added_mass.where(failed, drop=True).values))
    assert not np.any(np.isnan(ds.added_mass.where(~failed, drop=True).values))


#######################################################################
#                       separate_complex_values                       #
#######################################################################

def test_remove_complex_values():
    original_dataset = xr.Dataset(
        data_vars={
            'variable1': (['x', 'y'], np.random.rand(4, 5)),
            'variable2': (['x', 'y', 'z'], np.random.rand(4, 5, 3) + 1j * np.random.rand(4, 5, 3)),
            'variable3': (['y', 'z'], np.random.rand(5, 3) + 1j * np.random.rand(5, 3)),
        },
        coords={
            'x': (['x'], np.linspace(0, 10, 4))
        })

    real_dataset = separate_complex_values(original_dataset)
    assert np.allclose(real_dataset['variable3'].sel(complex='re').data,
                       np.real(original_dataset['variable3'].data),
                       atol=0.1)
    assert set(original_dataset.dims) == set(real_dataset.dims) - {'complex'}

    complex_dataset = merge_complex_values(real_dataset)
    assert set(original_dataset.dims) == set(complex_dataset.dims)


#######################################################################
#                        save_dataset_as_netcdf                       #
#######################################################################

@pytest.mark.parametrize("name", ["sphere", "bödy_é"])
def test_save_single_body_name_as_char_array(tmp_path, name):
    # A scalar NC_STRING is not read by some third-party tools such as BEMRosetta
    body = helpers.small_sphere_body("rigid", name=name)
    test_matrix = xr.Dataset(coords={'omega': [1.0], 'radiating_dof': ['Heave']})
    dataset = helpers.solver().fill_dataset(test_matrix, body, hydrostatics=False)
    assert dataset.body.ndim == 0
    path = tmp_path / "dataset.nc"
    cpt.io.xarray.save_dataset_as_netcdf(path, dataset)
    with xr.open_dataset(path, decode_cf=False) as raw:
        assert raw.body.dtype == "S1" and raw.body.ndim == 1
    with xr.open_dataset(path) as loaded:
        assert loaded.body.item() == name


def test_save_multibody_names(tmp_path):
    bodies = [helpers.small_sphere_body("rigid", name=n).translated_x(3*i, name=n) for i, n in enumerate("ab")]
    multibody = cpt.Multibody(bodies)
    test_matrix = xr.Dataset(coords={'omega': [1.0], 'radiating_dof': ['a__Heave']})
    dataset = helpers.solver().fill_dataset(test_matrix, multibody, hydrostatics=False)
    path = tmp_path / "dataset.nc"
    cpt.io.xarray.save_dataset_as_netcdf(path, dataset)
    with xr.open_dataset(path) as loaded:
        assert list(loaded.body.values) == ["a", "b"]
