# Module 07 Exercises — Advanced FEA

## Exercise 7A: Nonlinear Large-Deflection Cantilever

**Problem:** Steel cantilever 1m long, 10mm × 10mm cross-section, tip load P varying from 0 to 500 N.

For small loads: linear theory is accurate.
For large loads: significant geometric nonlinearity.

**Tasks:**
1. Solve with linear FEA at each load level.
2. Solve with Newton-Raphson (implement load stepping).
3. Compare: plot tip deflection vs. load for both.
4. At what load does linear FEA overpredict displacement by >5%? This marks the onset of significant nonlinearity.

---

## Exercise 7B: Modal Analysis of a 2D Plate

**Problem:** 0.5m × 0.3m × 5mm steel plate, all edges simply supported.

**Tasks (using scikit-fem or FEniCSx):**
1. Assemble K and M matrices.
2. Solve generalised eigenvalue problem: first 6 mode shapes and natural frequencies.
3. Plot the first 6 mode shapes as displacement contours.
4. Compare to analytical formula: `f_mn = (π/2) √(D/ρt) √((m/a)² + (n/b)²)` for a simply-supported plate.
5. Find the "dangerous" mode: which frequency might resonate with 50 Hz mains electrical vibration?

where D = Et³/(12(1-ν²)) is the plate bending stiffness.
