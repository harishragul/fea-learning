# Module 01 Exercises — Foundations

## Exercise 1A: Two-Spring System from Scratch

Build a 2-spring series system without looking at any lesson code.

**Setup:** Node 0 fixed. Spring k1=300 N/m connects nodes 0–1. Spring k2=500 N/m connects nodes 1–2. Force F=75 N applied at node 2.

**Tasks:**
1. Write the 3×3 global stiffness matrix K by hand. Verify it's symmetric.
2. Apply BC (node 0 fixed) using the elimination method.
3. Solve for displacements u1 and u2.
4. Compute reaction force at node 0.
5. Verify equilibrium: reaction + applied force = 0.

**Expected:** u1 ≈ 0.100 m, u2 ≈ 0.250 m, reaction = -75 N.

```python
import numpy as np
# Your code here
```

---

## Exercise 1B: Stiffness Matrix Visualisation

```python
import numpy as np
import matplotlib.pyplot as plt

# Build a 5-spring chain: node 0 fixed, node 5 loaded
k_values = [100, 200, 150, 300, 250]   # N/m

# Assemble 6×6 K matrix
# Plot K as a heatmap: plt.imshow(K, ...)
# What pattern do you see? Why is K tridiagonal?
```

**Question:** In the heatmap, all entries beyond the first off-diagonal are zero. Explain *why* this is true for a chain of springs. What physical property of the system causes this sparsity?
