# Import required libraries
import pyvista as pv
import numpy as np
import glob
import pandas as pd
import os
import re

# ---- Function Definition ----
def plot_data_over_time(vtk_files_path, kp_val, kd_val, ke_val, step, ts, prefix, output_path, case_name, case_id):
    """
    Parse VTK time series in a folder like vtk_files_path/ with files:
    TAA_aneurysm_random_sigmoidal_4expressions_FINAL_<RUN>.<STEP>.vtk
    Auto-detects <RUN> so you don't need to hard-code it.
    """

    pattern = re.compile(rf"{re.escape(prefix)}(\d+)\.vtk$")
    timesteps = [int(m.group(1)) for fn in os.listdir(vtk_files_path) if (m := pattern.fullmatch(fn))]
    max_step = max(timesteps)
    out_dir = str(output_path)
    os.makedirs(out_dir, exist_ok=True)

    # Create a DataFrame header
    headers = [
        "radius", "dilatation",
        "ref_x", "ref_y", "ref_z",
        "u_x", "u_y", "u_z",
        "curr_x", "curr_y", "curr_z",
        "c_zzzz", "σ_zz", "c_θθθθ", "σ_θθ", "W"
    ]

    # (Unused arrays from your original kept here in case you re-add heatmaps later)
    heat_x = np.linspace(0, 2.*np.pi, 80)
    heat_y = np.linspace(-7.5, 7.5, 321)
    heat_data = np.zeros((80, 321))

    # Iterate over timesteps
    for i in range(1, max_step + 1, step):
        data = []

        vtk_file = os.path.join(vtk_files_path, f"{prefix}{i}.vtk")
        if not os.path.exists(vtk_file):
            # skip missing steps quietly
            continue

        mesh = pv.read(vtk_file)
        warped_mesh = mesh.warp_by_vector("displacement")

        time_value = (i - 1) * ts
        stress_mem_data = []

        # Iterate through each cell in the mesh
        for j in range(mesh.n_cells):
            cell = mesh.get_cell(j)
            X, Y, Z = cell.center

            stress = mesh.cell_data["stress"][j]

            # unit vectors in cylindrical-like basis
            denom = np.sqrt(X**2 + Y**2) if (X != 0 or Y != 0) else 1.0
            e_r = [X/denom, Y/denom, 0]
            e_t = [-Y/denom, X/denom, 0]
            e_z = [0, 0, 1]

            Q = np.vstack((e_r, e_t, e_z))
            stress_mem = Q.T @ stress.reshape((3, 3)) @ Q
            stress_mem_data.append(stress_mem)

        # Append stress_mem_data as a cell data array
        mesh.cell_data["stress_mem_data"] = np.array(stress_mem_data)
        warped_mesh.cell_data["stress_mem_data"] = np.array(stress_mem_data)

        # Convert cell data to point data
        mesh = mesh.cell_data_to_point_data()
        warped_mesh = warped_mesh.cell_data_to_point_data()

        # Loop through every 3rd point and collect values
        for j in range(0, mesh.n_points, 3):
            stiffness_mem = mesh.point_data["acceleration"][j]
            stress_mem = mesh.point_data["stress_mem_data"][j]
            energy_mem = mesh.point_data["velocity"][j][2]

            orig_coord = mesh.points[j]
            curr_coord = warped_mesh.points[j]
            displacement = curr_coord - orig_coord

            data.append([
                np.linalg.norm(curr_coord[:2]),
                np.linalg.norm(curr_coord[:2]) / (np.linalg.norm(orig_coord[:2]) if np.linalg.norm(orig_coord[:2]) != 0 else np.nan),
                orig_coord[0], orig_coord[1], orig_coord[2],
                displacement[0], displacement[1], displacement[2],
                curr_coord[0], curr_coord[1], curr_coord[2],
                stiffness_mem[2], stress_mem[8],  # keep your original indexing
                stiffness_mem[1], stress_mem[4],
                energy_mem
            ])

        # Create the DataFrame and save
        df = pd.DataFrame(data, columns=headers)
        formatted_time_value = f"{time_value:04.0f}"
        out_name = f"{case_name}_{formatted_time_value}.csv"
        out_path = os.path.join(out_dir, out_name)
        df.to_csv(out_path, index=False, sep=' ')
        print(f"Wrote {out_path}")


if __name__ == "__main__":
    from batch_original import main
    main("spreadsheet")
