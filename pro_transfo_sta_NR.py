# pro_transfo_sta_NR.py (Main Solver Script - Newton-Raphson Method)
from pyFEM import *
import numpy as np

# Load geometry and mesh
vertex_coord_array, connectivity_array, Dirichlet_element_array = ReadMesh_Gmsh('transfo.msh')
set_Diri = extract_Dirichlet_nodes(Dirichlet_element_array)
value = 0

# Initial values
az = np.zeros(len(vertex_coord_array))
alpha, beta, gamma = 388, 0.3774, 2.97
tol_res, tol_sol = 1e-6, 1e-9
max_iterations = 50
residuals_res, residuals_sol = [], []

for iteration in range(max_iterations):
    K, F = Assemble_Mat_RHS(connectivity_array, vertex_coord_array, current_density_list, az, alpha, beta, gamma, permeability_list)
    K, F = fun_Dirichlet_BC(K, F, set_Diri, value)
    
    # Construct Jacobian matrix for Newton sensitivity adjustments
    J = Assemble_Jacobian(connectivity_array, vertex_coord_array, az, alpha, beta, gamma, permeability_list)
    A = K + J
    A = fun_Dirichlet_BC_K(A, set_Diri)
    
    R = F - K @ az.reshape(-1,1)
    delta_az = np.linalg.solve(A, R)
    az_new = az + delta_az.flatten()
    
    res_res = np.linalg.norm(F - K @ az_new.reshape(-1,1))
    res_sol = np.linalg.norm(delta_az)
    
    print(f"Iteration {iteration}: Residual RHS = {res_res:.3e}, Residual Solution = {res_sol:.3e}")
    residuals_res.append(res_res)
    residuals_sol.append(res_sol)
    
    if res_res < tol_res and res_sol < tol_sol:
        print(f"Converged successfully.")
        break
        
    az = az_new
