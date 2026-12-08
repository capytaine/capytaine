import numpy as np
import xarray as xr
import capytaine as cpt

mesh_1 = cpt.mesh_sphere()
body_1 = cpt.FloatingBody(
            mesh=mesh_1,
            lid_mesh=mesh_1.generate_lid(faces_max_radius=1.0),  # Adjust to the desired mesh resolution or remove lid entirely
            dofs=cpt.rigid_body_dofs(rotation_center=(0, 0, 0)),
            center_of_mass=(0, 0, 0),  # Required for hydrostatics only
            name="boat_1"  # Required for multiple bodies only
        )

all_bodies = body_1

test_matrix = xr.Dataset({
        "omega": [0.0, float("inf")] + list(np.linspace(0.1, 1.5, 2)),
        "wave_direction": np.linspace(0, np.pi, 3),
        "radiating_dof": list(all_bodies.dofs),
        "water_depth": [np.inf],
        "rho": [1025],
        })

solver = cpt.BEMSolver()
dataset = solver.fill_dataset(test_matrix, all_bodies.immersed_part(), keep_details=True)
rao = cpt.post_pro.rao(dataset)
cpt.compute_near_field_mean_drift_force(dataset, all_bodies, rao=rao)

# Export to netcdf file
cpt.export_dataset("capy_dataset.nc", dataset)
