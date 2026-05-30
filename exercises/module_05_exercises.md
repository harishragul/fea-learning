# Module 05 Exercises — Thermal & Coupled Analysis

## Exercise 5A: 1D Heat Conduction with Convection

**Problem:** A steel fin (k=50 W/m·K), 50mm long, base temperature 100°C. Convective cooling along the fin surface: h=100 W/m²K, T_inf=25°C. Fin cross-section: 10mm × 2mm.

**Tasks:**
1. Discretise into 10 elements. Assemble K (including convection terms on element top/bottom surfaces).
2. Apply BC: T[0]=100°C (Dirichlet), insulated tip (natural BC).
3. Solve and plot temperature profile along fin.
4. Compare to analytical fin equation: T(x) = T_inf + (T_base - T_inf) cosh(m(L-x)) / cosh(mL) where m = sqrt(hP/(kA)).

---

## Exercise 5B: Transient Cooling

Same fin as 5A, but now it starts at T=100°C everywhere and the base is suddenly set to 25°C.

1. Use Crank-Nicolson time integration (θ=0.5).
2. Time step dt=0.1s, total time 30s.
3. Plot temperature profiles at t=0, 5, 10, 20, 30s.
4. Find the time to reach steady state (when max temperature change < 0.1°C/step).
