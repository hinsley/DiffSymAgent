# ReLie for Reduce

This document is an agent-oriented guide to **ReLie** (Francesco Oliveri), a package for **Lie group analysis of differential equations** inside **REDUCE**.

ReLie can compute (exact and approximate):
- Lie **point** symmetries
- **Conditional** (nonclassical) symmetries
- **Contact** symmetries
- **Variational** symmetries and associated **conservation laws** (Noether)
- **Equivalence transformations** for classes of differential equations with arbitrary elements
- Lie-algebra operations (Lie bracket, commutator table) and **distributions** used in the **inverse Lie problem**

The guide is written so an AI agent can:
1) set inputs correctly,
2) run the standard workflows,
3) interpret outputs,
4) recover generators/bases, and
5) troubleshoot common failures.

---

## 1) Getting ReLie into REDUCE

### 1.1 Load from source
Assuming you are in the directory containing the source file `relie.red`:

```reduce
in "relie.red"$
```

Successful loading prints a banner (version, author, last update).

### 1.2 Build as a REDUCE package (optional)
You can compile the package into the REDUCE image and then load it in the standard way:

```reduce
faslout 'relie$
in "relie.red"$
faslend$

load_package relie$
```

### 1.3 Dependencies
ReLie uses the REDUCE package **CRACK** (S. Wolf) to solve determining equations.

- Default behavior suppresses CRACK step-by-step printing.
- You can turn CRACK printing on/off (see `onprintcrack()` / `offprintcrack()` below).

---

## 2) Mental model and core objects

### 2.1 What you provide to ReLie
ReLie is driven mainly by global variables. Minimal data:
- `jetorder` (positive integer)
- `xvar` (list of independent variables)
- `uvar` (list of dependent variables)

To compute symmetries of specific differential equations you also provide:
- `diffeqs` (list of left-hand sides, assumed equal to 0)
- `leadders` (list of “leading derivatives” to eliminate via solving `diffeqs`)

### 2.2 How ReLie names derivatives
ReLie represents derivatives by appending to the dependent-variable name:
- `u_x`, `u_xx`, `u_t`, `u_tx`, etc.
- For **mixed derivatives**, the order follows the order of variables in `xvar`.

Example: if `xvar := {t,x}` and `uvar := {u}`, then
- \(u_{t x x}\) must be written as `u_txx`.

### 2.3 The main computational pipeline
For point symmetries, ReLie proceeds as:
1) build jet space and prolongations
2) form invariance condition(s)
3) split into determining equations
4) solve determining equations

This corresponds to calling:
- `relieinit()`
- `relieinv()`
- `reliedet()`
- `reliesolve()`

You can call these individually (useful for interactive work) or use the wrapper `relie(k)`.

---

## 3) The quickest workable template

Use `$` to suppress intermediate output; use `;` to print.

```reduce
% (1) minimal settings
jetorder := 2$
xvar := {t,x}$
uvar := {u}$

% (2) equation(s): always as LHS = 0
diffeqs := {u_t - u_xx}$

% (3) choose leading derivative(s) to eliminate
leadders := {u_xx}$

% (4) run the standard pipeline
relie(4)$

% (5) extract a basis of generators
reliegen(1,{})$

% inspect
symmetries;
generators;
splitsymmetries;
```

What you should expect:
- `symmetries` becomes a list of solution-sets.
- `reliegen` converts each solution-set into explicit generators.

---

## 4) Point symmetries workflow

### 4.1 Inputs you must set
For point symmetries:
- `jetorder`, `xvar`, `uvar`
- `diffeqs`, `leadders`

Constraints:
- `diffeqs` and `leadders` must have the same length.
- Each equation in `diffeqs` must be solvable for its chosen leading derivative in `leadders`.

### 4.2 Recommended call sequence
Either:

```reduce
relieinit()$  % check inputs, build internal structures
relieinv()$   % build invariance conditions -> invcond
reliedet()$   % split invariance conditions -> deteqs
reliesolve()$ % solve determining equations -> symmetries
```

Or one-liner:

```reduce
relie(4)$
```

### 4.3 Key outputs
- `invcond`: invariance condition(s) after eliminating leading derivatives
- `deteqs`: determining equations (linear PDE system in the infinitesimals)
- `symmetries`: solution-sets for infinitesimals (using constants `k_i` and/or arbitrary functions `f_i`)

### 4.4 Understanding `symmetries`
`reliesolve()` returns `symmetries` as a list. Each element corresponds to one solution-set (there can be multiple in group classification and conditional symmetry computations).

Each solution-set is a list of four parts:
1) **unsolved conditions** (may be empty)
2) **the solution** (assignments for infinitesimals)
3) **parameters** in that solution (constants `k_i` and/or functions `f_i`)
4) **non-vanishing constraints** (expressions required to be \(\neq 0\))

### 4.5 Getting an explicit generator basis: `reliegen`
`reliegen(sol_index, lis)` converts the parameterized infinitesimals into explicit generators.

Rules:
- If `lis` has the same length as the number of arbitrary constants in the chosen solution, then each generator is built by setting the i-th constant to the i-th entry of `lis` and all others to 0.
- If `lis` is empty or has the wrong length, it defaults to setting each constant to 1 in turn.
- If `lis = {-1}`, you get a single “general linear combination” form rather than a basis.

It also builds `splitsymmetries`, a list of substitution rules for each generator.

### 4.6 Example: Blasius equation
Equation: \(u_{xxx} + \tfrac12 u u_{xx} = 0\)

```reduce
jetorder:=3$
xvar:={x}$
uvar:={u}$
diffeqs:={u_xxx + u*u_xx/2}$
leadders:={u_xxx}$
relie(4)$

% basis generators
reliegen(1,{})$
generators;
```

Typical interpretation: the resulting generators represent scaling and translations in the independent variable.

---

## 5) Conditional symmetries (nonclassical)

Conditional symmetries are computed using the **same pipeline**, but you must additionally specify:
- `nonclassical` (integer in `1..#xvar`)
- `qcond` (list of indices of dependent variables whose invariant surface conditions are enforced)

### 5.1 What `nonclassical` does
If `xvar := {x1,x2,x3}` and `uvar := {u,v}`, then the conditional symmetry generator is normalized by fixing one independent-variable infinitesimal to 1:
- If `nonclassical = 1`: `{1, xi_x2, xi_x3, eta_u, eta_v}`
- If `nonclassical = 2`: `{0, 1, xi_x3, eta_u, eta_v}`
- If `nonclassical = 3`: `{0, 0, 1, eta_u, eta_v}`

This is the standard nonclassical normalization.

### 5.2 What `qcond` does
`qcond` chooses which invariant surface condition(s) to impose.
- Example `uvar := {u,v}`:
  - `qcond := {1,2}` uses both ISCs
  - `qcond := {1}` uses only the ISC for `u`
  - `qcond := {2}` uses only the ISC for `v`

ReLie stores the ISC(s) and needed differential consequences in the intermediate variable `solutiondedv`.

### 5.3 Practical warning
Conditional symmetry determining equations are **nonlinear**, so `reliesolve()` often fails unless you add assumptions or solve interactively.

### 5.4 Example: conditional symmetries of the heat equation
Equation: \(u_t - u_{xx} = 0\)

```reduce
jetorder:=2$
xvar:={t,x}$
uvar:={u}$

nonclassical:=1$   % normalize xi_t = 1
qcond:={1}$        % use ISC for u

diffeqs:={u_t-u_xx}$
leadders:={u_xx}$

relie(4)$

% if it solves, extract generators
reliegen(1,{})$
```

If it fails:
- inspect `invcond` and `deteqs`
- impose ansatz/assumptions (e.g., restrict dependence of infinitesimals)
- rerun `reliesolve()` or solve with CRACK interactively

---

## 6) Contact symmetries

To search for contact symmetries set:
- `contact := 1`

ReLie will compute symmetries in a contact framework (typically involving the first derivatives of dependent variables). In the output generator list, the components correspond to a contact vector field in an extended space including first derivatives.

### 6.1 Practical notes
- Many computed contact symmetries may be prolongations of point symmetries; ReLie can also return “proper” contact transformations.

### 6.2 Example: a contact-symmetry computation
```reduce
jetorder:=2$
xvar:={x}$
uvar:={u}$
contact:=1$

diffeqs:={u_xx - u_x**2/u}$
leadders:={u_xx}$

relie(4)$
reliegen(1,{})$

generators;
```

Interpretation tip:
- For 1D problems (`xvar={x}`, `uvar={u}`), a generator element is typically a 3-component list representing coefficients for derivatives in `(x, u, u_x)` coordinates.

---

## 7) Variational symmetries and conservation laws

To compute variational symmetries (Noether symmetries), set:
- `variational := 1`
- `lagrangian := {L}` (a list with one element)

Then compute symmetries with the usual pipeline.

### 7.1 Outputs
- `cogenerators`: functions entering the variational symmetry condition corresponding to the infinitesimal generators
- `relieclaw(k)`: returns `fluxes`, the conserved current corresponding to the k-th Lie generator

### 7.2 Example
```reduce
jetorder:=1$
xvar:={t,x}$
uvar:={u}$

variational:=1$
lagrangian:={(u_t**2 - u_x**2)/2}$

% Euler–Lagrange equation for this L is u_tt - u_xx = 0
diffeqs:={u_tt - u_xx}$
leadders:={u_tt}$

relie(4)$
reliegen(1,{})$

% conservation law for generator #1
relieclaw(1)$
fluxes;
```

---

## 8) Approximate symmetries

Approximate symmetries are for equations depending on a small parameter.

### 8.1 Required settings
- `approxorder := N` (maximum order)
- The small parameter must be named **`epsilon`**.
- You must define the nilpotency rule:

```reduce
let epsilon**(approxorder+1) = 0$
```

### 8.2 Key practical constraint
If your equation has arbitrary functions depending on `epsilon`, you must **expand them** up to the required order yourself (ReLie does not automatically expand them).

### 8.3 Example: KdV–Burgers (illustrative)
```reduce
approxorder:=1$
let epsilon**(approxorder+1)=0$

jetorder:=3$
xvar:={t,x}$
uvar:={u}$

diffeqs:={u_t + u*u_x + u_xxx - epsilon*u_xx}$
leadders:={u_t}$

relie(4)$
reliegen(1,{-1})$   % general form

generators;
```

Interpretation tips:
- ReLie typically encodes the perturbation expansion as additional dependent variables (e.g., `u0`, `u1`, …) via internal lists (`jetsplit`, `jetapprox`).
- The returned infinitesimals may appear as `xi0_t`, `xi1_t`, `eta0_u`, `eta1_u`, etc.

---

## 9) Equivalence transformations and group classification

Equivalence transformations act on:
- independent variables (`xvar`)
- dependent variables (`uvar`)
- **arbitrary elements** (parameters/functions) appearing in the class

### 9.1 Required settings
- `arbelem`: list of the arbitrary elements (constants/functions)
- `arborder`: max order of derivatives of arbitrary elements to include
- `zorder`: controls what variables the arbitrary elements are allowed to depend on
- optional `freepars` / `nonzeropars` to describe and constrain arbitrary elements

If you want **general equivalence transformations** where infinitesimals of `(x,u)` may depend on the arbitrary elements, set:
- `generalequiv := 1` (default is 0).

### 9.2 Dependencies of arbitrary elements
If an arbitrary element is a function, you must declare its dependencies (standard REDUCE `depend` declarations are typically used).

### 9.3 Example structure
```reduce
jetorder:=2$
xvar:={x,y}$
uvar:={u}$

arbelem:={f,g}$
arborder:=0$   % simplest: no derivatives of f,g included
zorder:=0$     % f,g may depend on xvar and uvar

% specify dependencies if needed
depend f,x,u$
depend g,x,u$

diffeqs:={u_xx - f*u_yy - g}$
leadders:={u_xx}$

relie(4)$

% in equivalence computations, infinitesimals for arbitrary elements
% appear in symmetries as mu_f, mu_g, ...
symmetries;
```

### 9.4 Interpreting results
In the equivalence setting, the infinitesimals list includes:
- `xi_<indepvar>` for `xvar`
- `eta_<depvar>` for `uvar`
- `mu_<arbelem>` for each arbitrary element

---

## 10) Lie algebra utilities

These are useful after you have `generators` (from `reliegen` or `generatealgebra`).

### 10.1 Lie bracket
```reduce
liebracket(generators(1), generators(2));
```

### 10.2 Commutator table
```reduce
commutatortable(generators)$
commtable;
```

ReLie uses placeholders `vf_1, vf_2, ...` to refer to generators by index in the output table.

### 10.3 Non-zero commutators
```reduce
nonzerocommutators(generators)$
nzcomm;
```

### 10.4 Checking algebra structure
```reduce
abelian(generators);
solvable(generators);
```

### 10.5 Detecting redundant parameters
If you have a multi-parameter transformation group and want to detect linearly dependent generator directions:

```reduce
essentialpars(generators, {t,x,u});
```

---

## 11) Inverse Lie problem and Lie remarkability

ReLie supports computing the jet-space distribution generated by a Lie algebra and using minors/rank tests used in inverse Lie problem workflows.

### 11.1 Functions used
- `generatealgebra(k)` gives standard algebras in \(\mathbb{R}^3\):
  - `k=1`: isometries
  - `k=2`: affine transformations
  - `k=3`: projective transformations
- `reliedistrib()` builds the jetorder-th distribution matrix
- `testrank(generators)` checks distribution rank
- `inverselie(k)` computes minors of order `k` of the distribution

### 11.2 Example: Monge–Ampère (zero Gaussian curvature)
Equation: \(u_{xx}u_{yy} - u_{xy}^2 = 0\)

Workflow sketch:

```reduce
jetorder:=2$
xvar:={x,y}$
uvar:={u}$

relieinit()$

% generate affine algebra in R^3
generatealgebra(2)$

% verify maximal rank distribution
testrank(generators);

% compute minors of order 8
inverselie(8)$

% evaluate minors on the equation (eliminate u_yy)
allminors := sub(u_yy = u_xy^2/u_xx, allminors)$

% optional: rank of distribution restricted to the equation
rank(sub(u_yy=u_xy^2/u_xx, distribution));
```

Interpretation:
- Vanishing of appropriate minors on the PDE manifold plus a rank drop is evidence of Lie remarkability (in the sense used in the inverse Lie problem literature).

---

## 12) Reference: global variables

### 12.1 Input variables (set by user)
- `approxorder`: maximum approximate-symmetry order (default 0). Requires `epsilon` and `let epsilon**(approxorder+1)=0`.
- `arborder`: max derivative order of arbitrary elements in equivalence computations (default 0).
- `arbelem`: list of arbitrary elements (functions/constants) in equivalence computations.
- `contact`: set to 1 for contact symmetries (default 0).
- `diffeqs`: list of LHS differential equations with zero RHS.
- `freepars`: list of arbitrary constants/functions for group classification (default `{}`).
- `generalequiv`: set to 1 for general equivalence transformations (default 0).
- `jetorder`: maximum derivative order / prolongation order.
- `lagrangian`: list with one element (needed if `variational=1`).
- `leadders`: list of leading derivatives eliminated using `diffeqs`.
- `nonclassical`: 0 for classical; `1..#xvar` for conditional symmetries.
- `nonpolyders`: derivatives that appear non-polynomially in equations (default `{}`).
- `nonzeropars`: arbitrary elements that cannot vanish (default `{}`).
- `qcond`: indices of dependent variables whose invariant surface conditions are used.
- `uvar`: dependent variables.
- `variational`: set to 1 for variational symmetries (default 0).
- `xvar`: independent variables.
- `zorder`: controls dependency of arbitrary elements in equivalence computations; `zorder<=jetorder`.

### 12.2 Output variables (produced by ReLie)
- `allinfinitesimals`: two sublists: (1) infinitesimals in order for `xvar`, `uvar`, and possibly `arbelem`; (2) constants/functions appearing in them.
- `allminors`: list of minors (from `minors` or `inverselie`).
- `arbconst`: arbitrary constants present in solutions.
- `arbfun`: arbitrary functions present in solutions.
- `cogenerators`: functions used in variational symmetry conditions.
- `commtable`: commutator table.
- `deteqs`: determining equations.
- `distribution`: jetorder-th distribution matrix.
- `fluxes`: conserved fluxes for a generator (from `relieclaw`).
- `generators`: list of generator components.
- `invcond`: invariance conditions.
- `nzcomm`: list of non-zero commutators.
- `prolongation`: `{jet_coordinates, prolonged_components}`.
- `splitsymmetries`: substitution lists corresponding to each generator.
- `symmetries`: solution-sets for infinitesimals (from `reliesolve`).

### 12.3 Intermediate variables (mostly internal)
- `jet`, `jetsplit`, `jetapprox`, `jetequiv`: internal jet-space encodings.
- `solutiondedv`: solved form of `diffeqs` for `leadders` (plus ISC consequences for conditional).
- `steprelie`: status: 0..4 marking progress through the pipeline.
- `zvar`: variables that arbitrary elements depend on + corresponding infinitesimals.

---

## 13) Reference: main functions

### 13.1 Primary pipeline
- `relieinit()`: validates inputs; initializes internal objects.
- `relieprol()`: computes `prolongation` of the general vector field.
- `relieinv()`: builds invariance conditions `invcond`.
- `reliedet()`: splits invariance conditions to produce `deteqs`.
- `reliesolve()`: solves `deteqs` with CRACK to produce `symmetries`.
- `relie(k)`: wrapper for staged execution. `k=1..4` calls up to that stage.

### 13.2 Generator extraction and ordering
- `reliegen(k, lis)`: builds a generator basis (or general form) from `symmetries`.
- `newordering(lis, ind)`: permutes a list by an index permutation.

### 13.3 Lie algebra / inverse problem tools
- `liebracket(gen1, gen2)`
- `commutatortable(gens)` -> `commtable`
- `nonzerocommutators(gens)` -> `nzcomm`
- `abelian(gens)`
- `solvable(gens)`
- `essentialpars(gens, vars)`
- `generatealgebra(k)` (k=1 isometries, k=2 affine, k=3 projective)
- `reliedistrib()` -> `distribution`
- `testrank(gens)`
- `minors(m,k)` -> `allminors`
- `inverselie(k)` -> `allminors`

### 13.4 CRACK verbosity
- `onprintcrack()`
- `offprintcrack()` (default)

### 13.5 Variational conservation laws
- `relieclaw(k)` -> `fluxes`

---

## 14) Companion helper functions

These are utility functions used internally, but can be convenient in interactive work:
- `dependence(lis1, lis2)`: sets dependencies for functions.
- `fargs(f)` (from CRACK): returns declared dependencies for an arbitrary function.
- `removemultiple(lis1, lis2)`: removes duplicates from `lis1` not in `lis2`.
- `replacelist(lis, rules)`: apply a set of replacement rules.
- `listintersect(l1,l2)`, `listunion(l1,l2)`.
- `combrep(n,k)` / `combnorep(n,k)`: combinations with/without repetition.
- `bincoeff(n,k)`.
- `allcoeffs(p,vars)`: coefficients of polynomial `p` in variables `vars`.
- `rank(m)`: rank of a matrix.

---

## 15) Troubleshooting and failure modes

### 15.1 ReLie warns that `diffeqs` / `leadders` are missing
If you only set `jetorder`, `xvar`, `uvar`, then `relieinit()` will warn and you can only call:
- `relieprol()`
- `generatealgebra(k)`

Fix: set `diffeqs` and `leadders`.

### 15.2 `diffeqs` and `leadders` length mismatch
Symmetry computations require matching lengths.

Fix:
- ensure one leading derivative per equation
- for systems, decide which derivative each equation should solve for

### 15.3 Differential equation not solvable for the chosen `leadders`
If `solve(diffeqs, leadders)` fails, invariance conditions won’t eliminate derivatives correctly.

Fix:
- choose different leading derivatives
- algebraically solve and rewrite equations into solvable form
- reorder equations/leading derivatives

### 15.4 Wrong derivative naming for mixed derivatives
If `xvar={t,x}`, then `u_xtx` is not the same as `u_txx`.

Fix:
- ensure mixed derivative names follow `xvar` ordering.

### 15.5 Incorrect splitting because of non-polynomial dependence on derivatives
`reliedet()` splits invariance conditions as polynomials in jet variables. If a derivative appears as, e.g., `1/u_x`, `exp(u_x)`, `sqrt(u_x)`, the “polynomial coefficient” logic becomes invalid.

Fix:
- put such derivatives into `nonpolyders`:

```reduce
nonpolyders := {u_x}$
```

### 15.6 `reliesolve()` fails for conditional symmetries
Conditional symmetry determining equations are nonlinear.

Fix:
- use `relieinv()` and `reliedet()` to obtain `invcond`/`deteqs`
- impose an ansatz (restrict infinitesimal dependence)
- solve interactively with CRACK
- enable CRACK printing:

```reduce
onprintcrack()$
reliesolve()$
```

### 15.7 Approximate symmetries: missing expansions
If arbitrary functions involve `epsilon`, ReLie will not automatically series-expand them.

Fix:
- expand manually up to `approxorder`.

### 15.8 Equivalence transformations: missing dependencies for arbitrary elements
If `arbelem` contains functions, you must declare their variable dependence.

Fix:
- use `depend` (or `dependence`) to declare dependencies.

---

## 16) Practical checklist for new problems

1) Decide symmetry type:
- point: default
- conditional: set `nonclassical`, `qcond`
- contact: set `contact:=1`
- variational: set `variational:=1`, `lagrangian` and use Euler–Lagrange equation in `diffeqs`
- approximate: set `approxorder`, `let epsilon**(approxorder+1)=0`
- equivalence: set `arbelem`, `arborder`, `zorder`, and `depend` rules

2) Set:
- `jetorder`, `xvar`, `uvar`

3) Encode equations:
- `diffeqs := {...}` as LHS = 0
- choose solvable `leadders`

4) Run pipeline:
- `relie(4)`

5) Inspect:
- `symmetries` (structure + parameters)

6) Extract generators:
- `reliegen(1,{})` (or `reliegen(1,{-1})` for general form)

7) For algebra tasks:
- `commutatortable(generators)`
- `nonzerocommutators(generators)`

8) If it fails:
- enable CRACK printing (`onprintcrack()`)
- inspect `invcond`, `deteqs`
- adjust `leadders` / `nonpolyders` / assumptions

---

## 17) Notes for agent implementations

- Treat all ReLie state as **global**: always explicitly set relevant variables before calling `relieinit()`.
- Use `steprelie` (0..4) to detect where the pipeline stopped.
- Prefer staged calls (`relieinit`, `relieinv`, `reliedet`, `reliesolve`) when debugging.
- For multi-solution scenarios (group classification, conditional symmetries), `symmetries` can have multiple entries; always index correctly when calling `reliegen(k, ...)`.

