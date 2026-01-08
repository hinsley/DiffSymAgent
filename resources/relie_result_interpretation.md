# Interpreting ReLie results in natural language

Use this guide after any ReLie computation. The goal is to turn `symmetries` and `generators` into a clear, human summary.

## Minimal summary template

- **What was computed**: type of symmetry (point/conditional/contact/variational/approximate/equivalence) and the PDE/system.
- **What ReLie returned**: number of solution-sets in `symmetries`; number of generators extracted in `generators`.
- **What the generators mean**: describe each generator as a transformation of variables.
- **Why it matters**: mention what the symmetry algebra enables (reductions, invariant solutions, conservation laws, classification).
- **Caveats**: list any unsolved conditions or non-vanishing constraints from `symmetries`.

## How to read the output

- `symmetries` is a list of solution-sets. Each solution-set has:
  1) unsolved conditions,
  2) infinitesimals (xi/eta/mu),
  3) parameters (constants `k_i` and/or functions `f_i`),
  4) non-vanishing constraints.
- `generators` is a list of vector fields. Each element is a list of components in the order of `xvar`, `uvar` (and possibly `arbelem`).

## Common transformation types (quick mapping)

- **Translation in x**: generator includes `xi_x = 1` and other components 0.
- **Translation in t**: generator includes `xi_t = 1` and other components 0.
- **Scaling of variables**: generator components proportional to variables (e.g., `xi_t = t`, `xi_x = x`, `eta_u = alpha*u`).
- **Shift in u**: generator includes `eta_u = 1`.
- **Galilean-type boost**: `xi_x` depends on `t`, with `eta_u` linear in `x` or `u`.
- **Projective-type symmetry**: `xi_t` or `xi_x` quadratic in `t`/`x`.

When arbitrary functions appear in `symmetries`, explain that this usually signals an infinite-dimensional symmetry (often tied to linearity or a gauge freedom). The function typically satisfies a linear PDE given in the unsolved condition list.

## What the symmetries are used for

- **Similarity reduction**: use generators to build invariants and reduce PDEs to ODEs.
- **Invariant solutions**: solve the reduced system for exact solutions.
- **Conservation laws**: in variational cases, Noether symmetries yield conserved currents.
- **Classification**: compare symmetry algebras to identify special forms or parameter values.

## Example phrasing (adapt to your PDE)

"ReLie computed the Lie point symmetries of the PDE. It returned one solution-set and a basis of six generators. The basis includes translations in time and space, a scaling symmetry, and a Galilean-type transformation; in addition, an arbitrary function appears in the infinitesimals, indicating an infinite-dimensional symmetry associated with linear superposition. These symmetries can be used to reduce the PDE to ODEs and to construct similarity solutions."
