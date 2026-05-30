# FEA with Python — Curriculum Overview

## Learning Path

```text
[Module 01] Foundations — What FEA is, math prerequisites, the big picture
      ↓
[Module 02] 1D FEA — Springs, bars, trusses; build a solver from scratch
      ↓
[Module 03] 2D FEA — Triangular & quad elements, isoparametric formulation
      ↓
[Module 04] Structural FEA — Beams, plates, shells, 3D solids
      ↓
[Module 05] Thermal & Coupled Analysis
      ↓
[Module 06] Python Libraries — FEniCSx, scikit-fem, gmsh, meshio
      ↓
[Module 07] Advanced FEA — Nonlinear, dynamics, contact
      ↓
[Module 08] Capstone Projects — Real problems end-to-end
```

## Estimated Time per Module

| Module | Estimated Time | Key Skills Gained |
| ------ | -------------- | ----------------- |
| 01 Foundations | 5–8 hours | Strong/weak form, Sobolev spaces, Galerkin method, piecewise polynomials, convergence theory, Python setup |
| 02 1D FEA | 5–8 hours | Assembly, BCs, NumPy solver from scratch |
| 03 2D FEA | 6–10 hours | CST, Q4, Gauss quadrature, isoparametric |
| 04 Structural | 6–10 hours | Beams, 3D solids, gmsh meshing, scikit-fem |
| 05 Thermal | 4–6 hours | Heat conduction, transient, coupled problems |
| 06 Python Libraries | 5–8 hours | FEniCSx UFL, scikit-fem API, mesh workflows |
| 07 Advanced | 8–12 hours | Newton-Raphson, modal analysis, contact |
| 08 Capstone | 10–15 hours | End-to-end engineering problems |

**Total**: ~47–74 hours of focused learning

## Tools You'll Need

```bash
# Install the full stack
pip install numpy scipy matplotlib scikit-fem meshio gmsh

# FEniCSx (via conda — easiest route on Mac/Linux)
conda create -n fenicsx -c conda-forge fenics-dolfinx
conda activate fenicsx
```

## How FEA Works — The 30-Second Pitch

You want to know how a bridge deforms under load. You can't solve the continuous differential equations analytically — the geometry is too complex. So you:

1. **Divide** the structure into small, simple shapes (elements: triangles, quads, hexahedra).
2. **Approximate** the displacement field inside each element using simple polynomial shape functions.
3. **Assemble** those element approximations into one big linear system `[K]{u} = {F}`.
4. **Apply boundary conditions** (fix some nodes, apply loads to others).
5. **Solve** the linear system to get displacements at every node.
6. **Recover** strains and stresses from those displacements.

That's it. Everything in the curriculum is a refinement of one of these six steps.

## Mathematical Foundations (Module 1 Lessons 1.5–1.7)

Before writing a single stiffness matrix, Module 1 builds the mathematical bedrock:

| Lesson | Concept | Why it matters |
| ------ | ------- | -------------- |
| 1.5 | Strong form → Weak form (integration by parts) | Explains why FEA uses integrals, not pointwise equations |
| 1.6 | $L^2$, $H^1$, Sobolev spaces, Hilbert spaces, Lax-Milgram | Defines what "solution" means; why displacements are $C^0$ but stresses can jump |
| 1.7 | Galerkin method, hat functions, P1/P2, convergence $O(h^k)$ | Derives the stiffness matrix from first principles; explains mesh refinement |

## Where Each Module Fits in the Pipeline

```text
Math foundations      ← Module 01 (Lessons 1.5–1.7: weak form, Galerkin, spaces)
Step 1 (Divide)       ← Module 03, 04, 06 (meshing)
Step 2 (Approximate)  ← Module 01 (Galerkin), 02, 03 (shape functions, elements)
Step 3 (Assemble)     ← Module 02, 03 (assembly algorithm)
Step 4 (BCs)          ← Module 02, 03, 04
Step 5 (Solve)        ← Module 02 (NumPy), 06 (FEniCSx/scikit-fem)
Step 6 (Recover)      ← Module 03, 04, 05
```

## Guiding Principles

- **Build from scratch first, use libraries second.** You will write your own 1D and 2D solver before touching scikit-fem or FEniCSx. This ensures you understand what the library is doing for you.
- **Always verify against analytical solutions.** For every problem type, there is a textbook answer. Match it before moving on.
- **Visualise everything.** Plot meshes, deformed shapes, stress fields. You should see what the numbers mean.
- **Understand before you automate.** Don't use gmsh until you can describe what a mesh actually is.
