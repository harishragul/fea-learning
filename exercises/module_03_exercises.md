# Module 03 Exercises — 2D FEA

## Exercise 3A: CST Mesh for a Loaded Square Plate

Build a 2×2 structured mesh of CST triangles (8 triangles) for a unit square plate.

**Problem:** 1m × 1m steel plate, t=5mm, plane stress. Left edge fixed. Right edge: 10 MPa tension in x.

**Tasks:**
1. Define 9 nodes and 8 CST triangles (2 triangles per quad cell).
2. Implement `cst_stiffness(coords, D, t)` and assemble global K (18×18).
3. Apply BCs: left edge nodes fixed in x and y.
4. Apply loads: distribute the 10 MPa × area force over right-edge nodes.
5. Solve and recover Von Mises stress in each element.
6. Plot stress field using `plt.tripcolor`.

**Expected:** σx ≈ 10 MPa everywhere (uniform tension). Verify this.

---

## Exercise 3B: CST vs Q4 Convergence

For the same plate problem, solve with:
- CST meshes: 2×2, 4×4, 8×8, 16×16 elements per side
- Q4 meshes: same sizes

For each: record max stress and tip displacement.

Plot convergence rate: error vs. element size (log-log). What slope do you get for CST? For Q4? Do the slopes match the theoretical O(h) for CST and O(h²) for Q4?
