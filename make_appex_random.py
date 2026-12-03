# Import required libraries
import pyvista as pv
import numpy as np
import glob
import pandas as pd
import os
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import re



# ---- Function Definition ----
def plot_data_over_time(vtk_files_path, kp_val, kd_val, ke_val, step, ts, prefix, output_path, case_name, case_id):
    """
    Plot the x-coordinate values of specified point IDs from multiple time series VTK files.

    Parameters:
        vtk_files_path (str): The file path pattern to the VTK files.
        appex_val: The point ID to track.
        step, ts: Time parameters.
    """

    if not os.path.isdir(vtk_files_path):
        print(vtk_files_path + " is not a directory")
        return

    # Get a list of all VTK files in the specified directory
    vtk_files = sorted(glob.glob(vtk_files_path))


    # Create a DataFrame with the specified headers
    headers_appex = ["time", "radius", "thickness", "dilatation", "ref_x", "ref_y", "ref_z", "u_x", "u_y", "u_z", "curr_x", "curr_y", "curr_z", "c_zzzz", "σ_zz", "c_θθθθ", "σ_θθ", "W", "stress_inv", "production", "degradation"]

    directory_path = str(output_path) + os.sep

    # Create the directory if it doesn't exist
    if not os.path.exists(directory_path):
        os.makedirs(directory_path)

#    prefix="TAA_aneurysm_random_sigmoidal_rupture_vals_148."

    pattern = re.compile(rf"{re.escape(prefix)}(\d+)\.vtk$")
    max_step = 0

    for file in glob.glob(os.path.join(vtk_files_path, f"{prefix}*.vtk")):
        match = pattern.search(os.path.basename(file))
        if match:
            timestep = int(match.group(1))
            if timestep > max_step:
                max_step = timestep

    appex_point_data = []


    vtk_file = vtk_files_path + str(prefix) + str(max_step) + ".vtk"
    appex_point = find_appex_point(vtk_file)


    for i in range(1,max_step+1,step):
        data = []

        vtk_file = vtk_files_path + str(prefix) + str(i) + ".vtk"
        mesh = pv.read(vtk_file)
        warped_mesh = mesh.warp_by_vector("displacement")

        time_value = (i-1)*ts

        stress_mem_data = []

        # Iterate through each cell in the mesh
        for j in range(mesh.n_cells):

            cell = mesh.get_cell(j)
            center = cell.center

            X = center[0]
            Y = center[1]
            Z = center[2]

            stress = mesh.cell_data["stress"][j]

            e_r = [X/np.sqrt(X**2 + Y**2), Y/np.sqrt(X**2 + Y**2), 0]
            e_t = [-Y/np.sqrt(X**2 + Y**2), X/np.sqrt(X**2 + Y**2), 0]
            e_z = [0, 0, 1]

            Q = np.vstack((e_r, e_t, e_z))

            stress_mem = Q.T @ stress.reshape((3, 3)) @ Q
            stress_mem_data.append(stress_mem)


        # Append stress_mem_data as a cell data array
        mesh.cell_data["stress_mem_data"] = np.array(stress_mem_data)
        warped_mesh.cell_data["stress_mem_data"] = np.array(stress_mem_data)
        # Convert cell data to point data
        mesh = mesh.cell_data_to_point_data()
        # Convert cell data to point data
        warped_mesh = warped_mesh.cell_data_to_point_data()

        inner_points = warped_mesh.points[::3]
        # Reshape into blocks of slices
        slices = inner_points.reshape(-1, 80, 3)
        # Average each slice to get centerline
        centerline_points = slices.mean(axis=1)

        len_num = int(np.floor(int(appex_point/3)/81.))
        circ_num = int(appex_point/3) % 81

        stiffness_mem = mesh.point_data["acceleration"][appex_point]
        stress_mem = mesh.point_data["stress_mem_data"][appex_point]
        energy_mem = mesh.point_data["velocity"][appex_point][2]

        orig_coord = mesh.points[appex_point]
        curr_coord = warped_mesh.points[appex_point]
        displacement = curr_coord - orig_coord

        curr_radius = np.linalg.norm(curr_coord - centerline_points[len_num])
        original_radius = np.linalg.norm(orig_coord[:2])

        curr_coord_outside = warped_mesh.points[appex_point+2]
        thickness = np.linalg.norm(curr_coord[:2] - curr_coord_outside[:2])

        stress_inv = stress_mem[0] + stress_mem[4] + stress_mem[8]
        delta_sigma = (stress_inv - 467.867217540741)/467.867217540741
        production =  (1. - (kp_val * (1.0 - np.exp(-(time_value * ke_val)))))*(delta_sigma)
        degradation = (1. - (kd_val * (1.0 - np.exp(-(time_value * ke_val)))))*(delta_sigma**2)

        appex_point_data.append([time_value, curr_radius, thickness, curr_radius/original_radius,orig_coord[0], orig_coord[1], orig_coord[2], displacement[0], displacement[1], displacement[2], curr_coord[0], curr_coord[1], curr_coord[2], stiffness_mem[2], stress_mem[8], stiffness_mem[1], stress_mem[4], energy_mem, stress_inv, production, degradation])


    df_appex = pd.DataFrame(appex_point_data, columns=headers_appex)
    # Save the DataFrame to a CSV file
    df_appex.to_csv(directory_path + f"appex_data_{case_id}.csv", index=False, sep=' ')



def find_appex_point(vtk_file):
    mesh = pv.read(vtk_file)
    displacement_array = mesh.point_data['displacement']
    displacement_array_inner = displacement_array[::3]
    displacement_array_norm = np.linalg.norm(displacement_array_inner,axis=1)
    max_displacement_index = np.argmax(displacement_array_norm)
    max_displacement_index = max_displacement_index * 3
    print(max_displacement_index)
    return max_displacement_index




if __name__ == "__main__":
    from batch_original import main
    main("appex")
