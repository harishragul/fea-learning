# Module 02 Exercises — 1D FEA: Bars and Trusses

## Exercise 2A: 3-Element Bar Solver from Scratch

**Problem:** An aluminium bar (E=70 GPa) has 3 sections of equal length L=0.2m, cross-sections A1=2e-4, A2=1e-4, A3=1.5e-4 m². Node 0 is fixed. A 20 kN force is applied at node 3.

**Tasks:**
1. Build the 4×4 global K matrix from scratch (no helper functions).
2. Apply BC and solve for u1, u2, u3.
3. Compute axial stress in each section.
4. Verify: u3 = F*(L/A1 + L/A2 + L/A3)/E
5. Plot: displacement vs. position, and stress vs. position.

---

## Exercise 2B: 5-Bar 2D Truss

**Problem:** Classic Fink roof truss. 5 nodes, 7 members. Each bottom chord node has a 10 kN downward load.

Build the full solver:
1. Define node coordinates and connectivity.
2. Implement `truss_element_stiffness(E, A, x1, y1, x2, y2)`.
3. Assemble 10×10 global K.
4. Apply BCs: pin left support, roller right support.
5. Solve.
6. Plot deformed shape (scale ×100) and member force diagram.
7. Identify the most critical member.

**Starter:**
```python
nodes = np.array([[0,0],[2,0],[4,0],[1,1],[3,1]])
connectivity = [(0,1),(1,2),(0,3),(1,3),(1,4),(2,4),(3,4)]
E = 200e9; A = 2e-4
```
