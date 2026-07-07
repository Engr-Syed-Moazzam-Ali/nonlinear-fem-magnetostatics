# Implementation & Analysis of Unconstrained Optimization Algorithms for Nonlinear FEM Problems

## Project Overview
This project focuses on the numerical simulation of a two-dimensional magnetostatic field within the cross-section of a single-phase transformer. Because practical ferromagnetic materials exhibit highly nonlinear properties where permeability varies with magnetic flux density, standard linear solvers fail. 

This repository provides a modular, Python-based Finite Element Method (FEM) infrastructure to solve the resulting nonlinear partial differential equations (PDEs). It features a detailed comparative performance analysis between two unconstrained iterative solvers:
1. **Fixed-Point Iteration Method** (Linear convergence)
2. **Newton-Raphson Method** (Quadratic convergence utilizing explicit Jacobian matrix assembly)

## Mathematical Modeling & Formulation
The behavior is governed by Maxwell's equations reduced to magnetostatics:

$$\nabla \times H = J, \quad \nabla \cdot B = 0$$

Using the magnetic vector potential $A_z$ (where $B = \nabla \times A$), the weak form of the nonlinear PDE is formulated as:

$$\nabla \cdot (\nu(B) \nabla A_z) = -J_z$$

### Nonlinear Material Law
The core's saturation behavior is captured using a Brauer-type/exponential model for magnetic reluctivity $\nu(B)$:

$$\nu(B) = \alpha + \beta B^\gamma$$

* **Simulation Parameters:** $\alpha = 388$, $\beta = 0.3774$, $\gamma = 2.97$

---

## Project Structure
```text
├── README.md                 # Project overview and analysis summaries
├── pyFEM.py                  # Core library (Mesh reader, global matrix & Jacobian assembly)
├── pro_transfo_sta_fixed.py  # Main driver script for the Fixed-Point solver
├── pro_transfo_sta_NR.py     # Main driver script for the Newton-Raphson solver
