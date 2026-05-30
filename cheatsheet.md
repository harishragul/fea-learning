# FEA with Python — Cheat Sheet

## Core Equation

```
[K] {u} = {F}
```
- `K` — global stiffness matrix (n_dof × n_dof)
- `u` — displacement vector (n_dof × 1)
- `F` — force/load vector (n_dof × 1)

---

## Python Stack

| Task | Library | Install |
|------|---------|---------|
| Dense linear algebra | `numpy` | `pip install numpy` |
| Sparse solvers | `scipy` | `pip install scipy` |
| Plotting | `matplotlib` | `pip install matplotlib` |
| 2D/3D FEM | `scikit-fem` | `pip install scikit-fem` |
| Advanced PDE | `dolfinx` (FEniCSx) | See module 06 |
| Mesh generation | `gmsh` | `pip install gmsh` |
| Mesh I/O | `meshio` | `pip install meshio` |

---

## 1D Bar Element

```python
import numpy as np

def bar_element_stiffness(E, A, L):
    """Axial stiffness matrix for a 2-node bar element."""
    k = (E * A) / L
    return k * np.array([[ 1, -1],
                          [-1,  1]])

def assemble(elements, n_dof):
    K = np.zeros((n_dof, n_dof))
    for (i, j), ke in elements:
        dofs = [i, j]
        K[np.ix_(dofs, dofs)] += ke
    return K

def apply_bc_elimination(K, F, constrained_dofs):
    free = [d for d in range(len(F)) if d not in constrained_dofs]
    K_ff = K[np.ix_(free, free)]
    F_f  = F[free]
    u_f  = np.linalg.solve(K_ff, F_f)
    u = np.zeros(len(F))
    u[free] = u_f
    return u
```

---

## 2D Truss Element

```python
def truss_element_stiffness(E, A, L, angle_deg):
    """2D truss element stiffness in global coordinates."""
    c = np.cos(np.radians(angle_deg))
    s = np.sin(np.radians(angle_deg))
    T = np.array([[ c,  s,  0,  0],
                  [-c, -s,  0,  0],
                  [ 0,  0,  c,  s],
                  [ 0,  0, -c, -s]])
    k_local = (E * A / L) * np.array([[ 1, -1], [-1,  1]])
    # Expand to 4x4 then transform
    k = (E * A / L) * np.array(
        [[ c*c,  c*s, -c*c, -c*s],
         [ c*s,  s*s, -c*s, -s*s],
         [-c*c, -c*s,  c*c,  c*s],
         [-c*s, -s*s,  c*s,  s*s]])
    return k
```

---

## CST (Constant Strain Triangle) — 2D

```python
def cst_stiffness(coords, E, nu, t, plane='stress'):
    """
    coords: (3,2) array of node (x,y) coordinates
    Returns: (6,6) element stiffness matrix
    """
    x = coords[:, 0]; y = coords[:, 1]
    # Area via cross-product
    A = 0.5 * abs((x[1]-x[0])*(y[2]-y[0]) - (x[2]-x[0])*(y[1]-y[0]))
    # B matrix (strain-displacement)
    b = [y[1]-y[2], y[2]-y[0], y[0]-y[1]]
    c = [x[2]-x[1], x[0]-x[2], x[1]-x[0]]
    B = (1/(2*A)) * np.array(
        [[b[0],    0, b[1],    0, b[2],    0],
         [   0, c[0],    0, c[1],    0, c[2]],
         [c[0], b[0], c[1], b[1], c[2], b[2]]])
    # Constitutive matrix (plane stress)
    D = (E / (1 - nu**2)) * np.array(
        [[1,  nu,          0],
         [nu,  1,          0],
         [0,   0, (1-nu)/2]])
    return t * A * B.T @ D @ B
```

---

## scikit-fem Snippets

```python
from skfem import *
from skfem.helpers import grad, dot

# Build mesh
m = MeshTri.init_sqsymmetric()   # unit square, triangular
m = MeshTri.load("mesh.msh")     # from gmsh

# Define element and basis
e = ElementTriP1()                # linear P1 triangle
basis = Basis(m, e)

# Assemble bilinear form (Laplacian)
@BilinearForm
def laplace(u, v, _):
    return dot(grad(u), grad(v))

K = laplace.assemble(basis)

# Assemble linear form (load vector)
@LinearForm
def load(v, _):
    return 1.0 * v

f = load.assemble(basis)

# Apply Dirichlet BC and solve
u = solve(*condense(K, f, D=m.boundary_dofs()))

# Plot
m.plot(u, colorbar=True)
```

---

## FEniCSx (dolfinx) Snippets

```python
from dolfinx import mesh, fem, plot
from dolfinx.fem.petsc import LinearProblem
from ufl import TrialFunction, TestFunction, grad, dot, dx, ds
from mpi4py import MPI
import numpy as np

# Create mesh
domain = mesh.create_unit_square(MPI.COMM_WORLD, 16, 16)
V = fem.functionspace(domain, ("Lagrange", 1))

# Define variational problem
u = TrialFunction(V)
v = TestFunction(V)
a = dot(grad(u), grad(v)) * dx
L = fem.Constant(domain, 1.0) * v * dx

# Dirichlet BC
def boundary(x): return np.isclose(x[0], 0) | np.isclose(x[0], 1)
bc = fem.dirichletbc(fem.Constant(domain, 0.0),
                     fem.locate_dofs_geometrical(V, boundary), V)

# Solve
problem = LinearProblem(a, L, bcs=[bc])
uh = problem.solve()
```

---

## Stress and Strain Recovery

```python
# From displacement u, recover strain (CST)
epsilon = B @ u_element          # strain vector [exx, eyy, gxy]

# Recover stress
sigma = D @ epsilon              # stress vector [sxx, syy, txy]

# Von Mises stress
sxx, syy, txy = sigma
von_mises = np.sqrt(sxx**2 - sxx*syy + syy**2 + 3*txy**2)
```

---

## gmsh + meshio

```python
import gmsh
gmsh.initialize()
gmsh.model.add("plate")
# ... build geometry ...
gmsh.model.mesh.generate(2)
gmsh.write("plate.msh")
gmsh.finalize()

import meshio
m = meshio.read("plate.msh")
```

---

## Useful NumPy / SciPy Patterns

```python
import numpy as np
from scipy.sparse import lil_matrix, csr_matrix
from scipy.sparse.linalg import spsolve

# Sparse assembly (large problems)
K = lil_matrix((n_dof, n_dof))
K[np.ix_(dofs, dofs)] += ke
K = K.tocsr()
u = spsolve(K[free][:, free], F[free])

# Eigenvalue problem (modal analysis)
from scipy.linalg import eigh
eigenvalues, eigenvectors = eigh(K, M)   # K phi = lambda M phi
omega = np.sqrt(eigenvalues)             # angular frequencies
freq_hz = omega / (2 * np.pi)
```

---

## Key FEA Vocabulary

| Term | Plain English |
|------|--------------|
| DOF (degree of freedom) | One direction one node can move |
| Shape function | A "blending" function that interpolates between node values |
| Stiffness matrix K | How much force is needed per unit displacement |
| B matrix | Connects displacements to strains |
| D matrix | Connects strains to stresses (material law) |
| Assembly | Adding element contributions into the global K and F |
| Boundary condition | Prescribed displacement (Dirichlet) or force (Neumann) |
| Gauss quadrature | A smart sampling strategy to integrate accurately |
| Isoparametric | Using the same shape functions for both geometry and field |
| Locking | An element being artificially too stiff (bad!) |
| Von Mises stress | A single number that tells you how close a point is to yielding |
