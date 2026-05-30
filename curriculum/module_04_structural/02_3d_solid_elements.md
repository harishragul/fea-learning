# Lesson 4.2 — 3D Solid Elements: Hexahedral and Tetrahedral

## The Plain-English Hook

For full 3D problems — an engine block, a bone, a wing spar — we need 3D elements. The two workhorses: **tetrahedra** (4-node tet, 10-node tet) and **hexahedra** (8-node hex, 20-node hex). Think of tetrahedra as 3D triangles (flexible but less accurate), hexahedra as 3D quads (more accurate but harder to mesh).

---

## 3D Degrees of Freedom

Each node in 3D has 3 DOFs: $[u, v, w]$ (x, y, z displacements).

| Element | Nodes | DOFs | Accuracy |
|---------|-------|------|----------|
| Tet4 (linear) | 4 | 12 | Low (constant strain) |
| Tet10 (quadratic) | 10 | 30 | Good |
| Hex8 (trilinear) | 8 | 24 | Good (with full integration) |
| Hex20 (serendipity) | 20 | 60 | Excellent |

---

## Tet4 Element — Linear Tetrahedron

The simplest 3D element. Constant strain inside (just like CST in 2D).

```python
def tet4_B_matrix(coords):
    """
    coords: (4,3) array [[x1,y1,z1],[x2,y2,z2],[x3,y3,z3],[x4,y4,z4]]
    Returns: B (6x12), volume V
    """
    # Form the shape function coefficient matrix
    ones = np.ones((4, 1))
    C = np.hstack([ones, coords])   # 4×4
    V = abs(np.linalg.det(C)) / 6.0

    Cinv = np.linalg.inv(C)         # 4×4
    # Columns 1,2,3 of Cinv are coefficients of x,y,z in shape functions
    a = Cinv[1:, :]   # (3,4) — partial derivatives of N wrt x,y,z

    B = np.zeros((6, 12))
    for i in range(4):
        B[0, 3*i]   = a[0, i]   # dNi/dx
        B[1, 3*i+1] = a[1, i]   # dNi/dy
        B[2, 3*i+2] = a[2, i]   # dNi/dz
        B[3, 3*i]   = a[1, i];  B[3, 3*i+1] = a[0, i]   # gamma_xy
        B[4, 3*i+1] = a[2, i];  B[4, 3*i+2] = a[1, i]   # gamma_yz
        B[5, 3*i]   = a[2, i];  B[5, 3*i+2] = a[0, i]   # gamma_xz
    return B, V

def D_3d_isotropic(E, nu):
    """3D isotropic elasticity D matrix (6×6 Voigt notation)."""
    lam = E * nu / ((1+nu)*(1-2*nu))
    mu  = E / (2*(1+nu))
    D = np.array([
        [lam+2*mu, lam,      lam,      0,  0,  0],
        [lam,      lam+2*mu, lam,      0,  0,  0],
        [lam,      lam,      lam+2*mu, 0,  0,  0],
        [0,        0,        0,        mu, 0,  0],
        [0,        0,        0,        0,  mu, 0],
        [0,        0,        0,        0,  0,  mu]
    ])
    return D

def tet4_stiffness(coords, D):
    B, V = tet4_B_matrix(coords)
    return V * (B.T @ D @ B)
```

The 3D strain vector in Voigt notation has 6 components: $[\varepsilon_x,\ \varepsilon_y,\ \varepsilon_z,\ \gamma_{xy},\ \gamma_{yz},\ \gamma_{xz}]$, and the D matrix is $6\times6$.

The Lamé constants are $\lambda = E\nu/((1+\nu)(1-2\nu))$ and $\mu = E/(2(1+\nu))$.

---

## Using scikit-fem for 3D Analysis

For real 3D problems, use scikit-fem rather than building from scratch:

```python
from skfem import *
from skfem.helpers import grad, transpose, eye, sym_grad, ddot

# Load a tet mesh (from gmsh .msh file)
m = MeshTet.load('my_part.msh')
e = ElementTetP1()          # linear tet
basis = Basis(m, e)

# Linear elasticity bilinear form
E_val = 200e9; nu_val = 0.3
lam = E_val * nu_val / ((1 + nu_val) * (1 - 2*nu_val))
mu  = E_val / (2 * (1 + nu_val))

@BilinearForm
def elasticity(u, v, _):
    # sym_grad: symmetrised gradient tensor
    return (2*mu * ddot(sym_grad(u), sym_grad(v))
            + lam * u.div * v.div)

K = elasticity.assemble(basis)
```

---

## Teach-Back Prompt

> "Compare Tet4 to CST. What's the 3D equivalent of 'constant strain'? Why would you choose Hex8 over Tet4 even though hexahedral meshing is harder?"

---

## Key Takeaways

- In 3D, each node has 3 DOFs. The strain vector has 6 components: $[\varepsilon_x, \varepsilon_y, \varepsilon_z, \gamma_{xy}, \gamma_{yz}, \gamma_{xz}]$. D is $6\times6$.
- Tet4 = 3D version of CST: constant strain, simple to mesh complex geometry, needs many elements.
- Hex8 = 3D version of Q4: better accuracy per element, preferred for structured geometries.
- Use scikit-fem or FEniCSx for real 3D problems — never build 3D assembly from scratch in production.
- Mesh quality check: all elements must have positive Jacobian determinant; heavily distorted tets produce garbage results.
