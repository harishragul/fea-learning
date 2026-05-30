# Lesson 3.3 — Isoparametric Formulation and the Jacobian

## The Plain-English Hook

The CST lives in real (x,y) space. But what if the element is distorted — not a nice right triangle, but a skewed, oddly-shaped one? Deriving B matrices in real coordinates for every possible shape is a nightmare.

The **isoparametric formulation** solves this elegantly: map every element to a single standard reference element in natural coordinates $(\xi, \eta)$. Derive everything once on the reference element. Then use the mapping (the **Jacobian**) to transform to real space.

Think of it like projection maps. A Mercator map of Earth distorts areas — Greenland looks huge. But if you know the distortion function (the Jacobian), you can convert correctly between map coordinates and real distances. FEA elements do the same thing.

---

## Natural Coordinates

For a quadrilateral element, we define reference coordinates $\xi \in [-1,1]$, $\eta \in [-1,1]$.

The standard reference quad has nodes at corners $(\pm1, \pm1)$:
```
(-1,+1) ─── (+1,+1)
   |              |
   |   (ξ,η)     |
   |              |
(-1,-1) ─── (+1,-1)
```

The **isoparametric** idea: use the **same** shape functions to map coordinates AND interpolate the field:

$$x(\xi,\eta) = \sum_i N_i(\xi,\eta)\, x_i \qquad \text{(geometry mapping)}$$

$$u(\xi,\eta) = \sum_i N_i(\xi,\eta)\, u_i \qquad \text{(field interpolation)}$$

"Iso" = same. Same shape functions for geometry and physics.

---

## Q4 Shape Functions (Bilinear Quad)

The Q4 element has 4 nodes at the reference corners:

```python
def Q4_shape_functions(xi, eta):
    """Bilinear shape functions for Q4 element at (xi, eta)."""
    N = 0.25 * np.array([
        (1 - xi)*(1 - eta),   # N1 at (-1,-1)
        (1 + xi)*(1 - eta),   # N2 at (+1,-1)
        (1 + xi)*(1 + eta),   # N3 at (+1,+1)
        (1 - xi)*(1 + eta),   # N4 at (-1,+1)
    ])
    return N

def Q4_shape_function_derivatives(xi, eta):
    """dN/dxi and dN/deta for Q4."""
    dN_dxi = 0.25 * np.array([
        -(1 - eta),  (1 - eta),  (1 + eta), -(1 + eta)
    ])
    dN_deta = 0.25 * np.array([
        -(1 - xi), -(1 + xi),  (1 + xi),  (1 - xi)
    ])
    return dN_dxi, dN_deta
```

---

## The Jacobian

The Jacobian $J$ maps derivatives from natural to real coordinates:

$$J = \begin{bmatrix} \partial x/\partial\xi & \partial y/\partial\xi \\ \partial x/\partial\eta & \partial y/\partial\eta \end{bmatrix} = \begin{bmatrix} dN/d\xi \\ dN/d\eta \end{bmatrix} [x_\text{nodes},\ y_\text{nodes}]$$

```python
def compute_jacobian(xi, eta, coords):
    """
    coords: (4,2) array of node coordinates [[x1,y1],[x2,y2],...]
    Returns: J (2x2), det(J)
    """
    dN_dxi, dN_deta = Q4_shape_function_derivatives(xi, eta)
    J = np.array([dN_dxi, dN_deta]) @ coords   # (2,2)
    detJ = np.linalg.det(J)
    return J, detJ
```

Then the chain rule: to get $dN/dx$ (needed for B matrix), invert $J$:

$$\begin{bmatrix} dN/dx \\ dN/dy \end{bmatrix} = J^{-1} \begin{bmatrix} dN/d\xi \\ dN/d\eta \end{bmatrix}$$

---

## B Matrix for Q4

```python
def Q4_B_matrix(xi, eta, coords):
    """B matrix at point (xi, eta) for Q4 element."""
    dN_dxi, dN_deta = Q4_shape_function_derivatives(xi, eta)
    J, detJ = compute_jacobian(xi, eta, coords)
    Jinv = np.linalg.inv(J)

    # dN/dx and dN/dy for each node
    dN_dx = Jinv[0,0]*dN_dxi + Jinv[0,1]*dN_deta
    dN_dy = Jinv[1,0]*dN_dxi + Jinv[1,1]*dN_deta

    B = np.zeros((3, 8))   # 3 strain components, 8 DOFs
    for i in range(4):
        B[0, 2*i]   = dN_dx[i]
        B[1, 2*i+1] = dN_dy[i]
        B[2, 2*i]   = dN_dy[i]
        B[2, 2*i+1] = dN_dx[i]

    return B, detJ
```

---

## Key Insight: Why the Jacobian Matters

The determinant of $J$ is the **ratio of real area to reference area**. When integrating over the real element:

$$\iint_\text{real} f\, dA = \int_{-1}^{1}\int_{-1}^{1} f(\xi,\eta)\, |\det J|\, d\xi\, d\eta$$

If $\det J > 0$: the element mapping is valid.

If $\det J \leq 0$: the element is inverted or degenerate — **this is a serious mesh quality error**.

---

## Teach-Back Prompt

> "Explain the Jacobian in one analogy. What does it physically represent in the context of an FEA element? Why does a negative Jacobian mean the element is broken?"

---

## Key Takeaways

- Isoparametric: use the **same shape functions** for both geometry mapping and field interpolation.
- Natural coordinates $(\xi, \eta) \in [-1,1]$ map every quad to a standard reference square.
- The Jacobian $J$ transforms derivatives from natural to real coordinates: $dN/dx = J^{-1}\, dN/d\xi$.
- $\det(J) > 0$ everywhere inside an element is required for a valid mesh. Negative $\det J$ = inverted element.
- Q4 has varying B (not constant like CST) → strain varies within the element → higher accuracy per element.
