# Capstone Project 8.2 — Plate with Hole: Stress Concentration Factor

## Objective

Compute the stress concentration factor (SCF) for a plate with a central circular hole under uniaxial tension. Compare FEA results to the analytical solution (Kirsch's formula). Study mesh convergence near the hole.

---

## Theory: Kirsch's Solution

For an infinite plate with a circular hole of radius $a$, under remote stress $\sigma_0$:

Maximum stress at the hole edge ($\theta = 90°$):

$$\sigma_\text{max} = 3\sigma_0$$

Stress concentration factor: $K_t = \sigma_\text{max}/\sigma_0 = 3$

For a finite-width plate (width $W$), the correction factor is:

$$K_{t,\text{finite}} \approx K_{t,\text{infinite}}\left(1 - \frac{2a}{W} + \cdots\right)$$

---

## Problem Setup

**Geometry:** 200mm × 100mm plate, hole radius 10mm at centre
**Material:** E = 200 GPa, ν = 0.3 (steel), plane stress, t = 5mm
**Load:** 100 MPa tension in x-direction on right edge
**BCs:** Left edge fixed in x, bottom edge fixed in y (symmetry BCs)

---

## Tasks

### Task 1: Build the mesh with gmsh

```python
import gmsh
gmsh.initialize()
gmsh.model.add("plate_hole")

# Your code here:
# 1. Create 100×50 mm quarter-plate (use symmetry!)
# 2. Cut out quarter-circle of radius 10 mm at corner
# 3. Use fine mesh (lc=0.5mm) near hole, coarse (lc=5mm) far from it
# 4. Physical groups: symmetry_x (left), symmetry_y (bottom), load_edge (right), hole (arc)

# ...
gmsh.model.mesh.generate(2)
gmsh.write("plate_hole.msh")
gmsh.finalize()
```

### Task 2: Solve with scikit-fem

```python
from skfem import *
from skfem.helpers import sym_grad, ddot, eye

# Load mesh, define elasticity bilinear form
# Apply BCs: symmetry (ux=0 on left, uy=0 on bottom)
# Apply load: 100 MPa traction on right edge
# Solve and recover Von Mises stress
```

### Task 3: Compute SCF

```python
# Find max Von Mises stress at the hole boundary
# SCF = sigma_max / sigma_applied
# Compare to Kirsch: SCF ≈ 3 for infinite plate
```

### Task 4: Mesh Convergence Study

Solve with 4 different mesh densities near the hole:
`lc_hole = [2.0, 1.0, 0.5, 0.25]` mm

Plot SCF vs. number of elements. At what mesh size does the result converge to within 1% of Kirsch?

---

## Expected Results

| Mesh refinement        | Elements near hole | SCF   |
|------------------------|--------------------|-------|
| Coarse (lc=2mm)        | ~50                | ~2.7  |
| Medium (lc=1mm)        | ~200               | ~2.85 |
| Fine (lc=0.5mm)        | ~800               | ~2.95 |
| Very fine (lc=0.25mm)  | ~3000              | ~2.99 |
| Kirsch (analytical)    | inf                | 3.0   |

---

## Deliverables

1. gmsh mesh with visible refinement near hole
2. Von Mises stress contour plot (full plate, and zoomed at hole)
3. SCF vs. mesh size convergence plot
4. Discussion: why is the stress highest at $\theta = 90°$? What happens at $\theta = 0°$?
5. Extension: what happens if the hole is off-centre?
