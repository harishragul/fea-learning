# Module 06 Exercises — Python Libraries

## Exercise 6A: Poisson Equation — scikit-fem vs FEniCSx

Solve `-∇²u = 1` on the unit disc with u=0 on the boundary.

**scikit-fem:** use `MeshTri.init_circle(nrefs=4)` and `ElementTriP2`.
**FEniCSx:** use `create_unit_disc` or a gmsh disc mesh.

For both:
1. Solve and report max |u| (analytical: 0.25 at centre for unit disc... actually verify what the analytical solution is).
2. Plot the solution field.
3. Measure runtime: `%timeit` or `time.perf_counter()`.
4. Tabulate: which is faster to write? Which is faster to run?

---

## Exercise 6B: 2D Linear Elasticity with FEniCSx

Solve a plane stress problem: 2m × 1m steel plate, fixed left edge, 50 kN/m² pressure on right edge.

Use FEniCSx with:
- P2 elements
- gmsh mesh (try two mesh sizes: coarse and fine)
- Compute and plot Von Mises stress

Compare to the analytical solution: for a uniform tension in x:
- σxx = applied stress, σyy = τxy = 0
- Von Mises = σxx (uniform throughout)

Does your FEA match? If not, why might there be differences near the fixed edge?
