# pro_transfo_sta_fixed.py (Main Solver Script - Fixed-Point Method)
from pyFEM import *
import numpy as np

# Mesh & geometry loading
vertex_coord_array, connectivity_array, Dirichlet_element_array = ReadMesh_Gmsh('transfo.msh')
set_Diri = extract_Dirichlet_nodes(Dirichlet_element_array)
value = 0 # Dirichlet boundary condition

# Parameters
n_nodes = len(vertex_coord_array)
az = np.zeros(n_nodes)
alpha, beta, gamma = 388, 0.3774, 2.97
max_iter = 50
tol_res, tol_sol = 1e-6, 1e-9
residuals_res, residuals_sol = [], []

for iteration in range(max_iter):
    # Assembles global stiffness matrix K and RHS vector F
    K, F = Assemble_Mat_RHS(connectivity_array, vertex_coord_array, current_density_list, az, alpha, beta, gamma, permeability_list)
    K, F = fun_Dirichlet_BC(K, F, set_Diri, value)
    
    az_new = np.linalg.solve(K, F).flatten()
    
    res_res = np.linalg.norm(F - K @ az_new)
    res_sol = np.linalg.norm(az_new - az)
    
    print(f"Iteration {iteration}: Residual RHS = {res_res:.3e}, Residual Solution = {res_sol:.3e}")
    residuals_res.append(res_res)
    residuals_sol.append(res_sol)
    
    if res_res < tol_res and res_sol < tol_sol:
        print(f"Converged in {iteration+1} iterations.")
        break
        
    az = az_new
