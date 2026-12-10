# Universal models for discrete group duals

**Banica, Claude and Codex, December 2026**

## Summary

A quantum permutation group $G\subset S_N^+$ has a universal matrix model, parametrizing the representations of $C(G)$ in which each coordinate $u_{ij}$ becomes a projection whose normalized trace is its Haar integral. We study this model when $G$ is the dual of a discrete group $\Gamma$, where the model space consists of unitary representations of $\Gamma$ whose restrictions to the orbit subgroups $A_i$ are multiples of the regular representation. The main results are as follows:

1. The model exists, detects $\Gamma$, or recovers its Haar trace, at some height, precisely when $\Gamma$ has a finite quotient injective on each $A_i$, has a faithful finite dimensional unitary representation, or is virtually abelian.

2. For free products of finite abelian groups the model space is a product of flag manifolds, almost all of whose points are projectively faithful.

3. For finite groups, the model space is homogeneous at infinitely many heights exactly when every conjugacy class of $\Gamma$ meets some $A_i$. For infinite groups, a homogeneous model space with stationary probability forces a finite normal subgroup with infinite dihedral quotient.

4. In the finite-by-infinite-dihedral case $\Gamma=P_1*_FP_2$, the components of the model space are described by a Clifford graph, and the homogeneous models with stationary invariant probability are classified when a component has nonzero Euler characteristic.

5. For the 2 Klein subgroups of $\mathbb Z_2\times D_\infty$, the model space at every height $m\geq1$ is a connected and simply connected closed manifold of dimension $16m^2$, carrying a stationary probability, but on which no compact group acts transitively.

## Contents

| File | Content |
|---|---|
| `049.pdf` | The paper |
| `049.tex` | LaTeX source |
| `LICENSE` | MIT license |

## Programs

| File | Content | Paper |
|---|---|---|
| `freeproducts.py` | Dihedral moments and eigenvalue counts for free products | Section 4 |
| `subgroup_heights.py` | Stationary traces on elementary abelian groups, dihedral example on 6 points | Section 5 |
| `dual_components.py` | Exact multiplicity, orbit and stationarity checks for finite group duals | Sections 7, 8 |
| `cohomology_rings.py` | Rational cohomology rings of model space components, Klein example at height one | Sections 7, 12 |
| `incidence_volumes.py` | Top intersection polynomials by circle localization, with a Sturm count | Section 12 |

Each program comes with a `*-output.txt` file containing its expected output.

## Running the code

Use Python 3.10 or later. The subgroup heights program also uses NumPy (install with `python3 -m pip install numpy`), the others only use the standard library.

```sh
python3 freeproducts.py
python3 subgroup_heights.py
python3 dual_components.py
python3 cohomology_rings.py
python3 incidence_volumes.py
```

For another finite group, see the restriction-data format in the opening docstring of `dual_components.py`.
