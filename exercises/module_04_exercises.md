# Module 04 Exercises — Structural FEA

## Exercise 4A: Cantilever Beam — FEA vs. Analytical

**Problem:** Steel cantilever beam, L=2m, rectangular cross-section 50mm×100mm, tip load P=5 kN downward.

**Tasks:**
1. Use 1, 2, 4, 8, 16 Euler-Bernoulli beam elements.
2. For each: compute tip deflection v and rotation θ.
3. Compare to analytical: v_tip = PL³/(3EI), θ_tip = PL²/(2EI).
4. Plot convergence. How many elements do you need for <0.1% error?

**Key question:** With just 1 element, does FEA give the exact answer? Why?

---

## Exercise 4B: 3D Bracket with scikit-fem

Build or download a simple bracket geometry (L-shape). Use gmsh to mesh it. Run linear elastic analysis with:
- Fixed base (all DOFs constrained)
- 1 kN downward tip load

Report:
1. Maximum Von Mises stress and its location
2. Maximum displacement
3. Plot of displacement magnitude and Von Mises stress field
4. Estimate safety factor against yield (σ_y = 250 MPa for steel)

**Mesh quality check:** verify all elements have positive Jacobian determinant.
