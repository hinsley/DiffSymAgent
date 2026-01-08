# Crack (REDUCE) — condensed operational manual for AI agents

Source: *“The computer algebra package Crack for solving over-determined systems of equations”* by Thomas Wolf (manual dated **2025‑01‑13**). This file is a condensed, command‑centric restatement of that manual.

---

## 1) What Crack is for

Crack attempts to solve **overdetermined** systems of:
- algebraic equations,
- ODEs,
- PDEs,

with **unknown scalar functions** appearing **polynomially** (and likewise their derivatives). Typical applications are overdetermined systems arising from **Lie symmetry** and **conservation law** computations (e.g., via LiePDE/ApplySym/Conlaw), not “square” physical models.

Crack supports **automatic** solving and **interactive** (human/agent-in-the-loop) control. Interactivity exists because *sequence of operations* is often decisive to avoid expression swell.

---

## 2) Core data model (how Crack thinks)

A Crack “problem state” consists of:
- a **system of equations** (each with a short name and metadata),
- a set of **inequalities** (expressions assumed **not identically zero**),
- the list of **unknown functions to be solved for**,
- the list of **independent variables**.

Each equation’s metadata (size, which functions/derivatives/variables occur, what has already been tried, etc.) is updated whenever the equation changes.

Crack has ~30 **modules** (procedures) that can integrate, separate, substitute, factorize, decouple (pseudo differential Gröbner basis steps), etc.

Automatic solving is controlled by a **priority list of modules** called `proc_list`.  
- If a module fails, Crack tries the next module in `proc_list`.
- If a module succeeds, Crack restarts at the **top** of `proc_list`.
- Some modules can schedule *mandatory follow-up steps* using a **hot list** (`to_do_list`). The `to do` step (module **(1)**) should always appear first in `proc_list`.

---

## 3) Calling Crack (syntax + preconditions)

### 3.1 Required form

```reduce
crack({equ1, equ2, ..., equm},
      {ineq1, ineq2, ..., ineqn},
      {fun1, fun2, ..., funp},
      {var1, var2, ..., varq});
```

Meaning:
- Each `equi` is a **differential expression** representing the equation `0 = equi`.
- Each `ineqi` is an expression that must **not vanish identically** for a returned solution.
- `{fun1,...,funp}` is the set of functions Crack is allowed to *solve for*.
- `{var1,...,varq}` are **additional independent variables** not already present as arguments of the `funj`. If none, pass `{}`. (Including already-known variables does no harm.)

### 3.2 Declaring functional dependence (critical)

Before calling `crack`, declare unknown functional dependence with `DEPEND` (not as operator declarations):

```reduce
depend f, x, y;
depend g, x;
```

Rules:
- The arguments in `DEPEND` must be **identifiers** (variables), not expressions.
- Any unknown function (even if *not* in `{funj}`) should be represented via `DEPEND`, **not** as an operator.

### 3.3 Polynomial restriction

The unknown functions `funj` and their derivatives may occur **only polynomially** in the system.

### 3.4 Batch vs interactive mode

By default, Crack runs in **automatic batch mode**. To run interactively:

```reduce
off batch_mode;
% then call crack(...)
```

(Equivalently, the flag `!*batch_mode` controls this.)

---

## 4) What Crack returns (solution object)

Crack returns a **list of solutions**:

```reduce
{ sol1, sol2, ... }
```

Each solution is a 4‑tuple of lists:

```reduce
{
  {con1, con2, ..., conq},                         % remaining conditions
  {funa = exa, funb = exb, ..., funp = exp},       % solved original unknowns
  {func, fund, ..., funr},                         % remaining free functions/constants
  {ineq1, ineq2, ..., ineqs}                       % nonzero assumptions used
}
```

Interpretation:
- If Crack finds a contradiction (e.g. `0 = 1`) it returns `{}` (no solutions).
- For nonlinear systems, factorization may introduce **case splits**; Crack calls itself recursively per case. Contradictory cases disappear; other cases may still yield solutions.
- Inequalities: Crack returns only solutions where none of the user-provided `ineqi` vanishes identically.
- New functions/constants introduced by integrations have their dependence declared via `DEPEND`. You can visualize dependence with `FARGS(f)` in algebraic mode.

---

## 5) Operating modes and process control

### 5.1 Automatic mode and `proc_list`

Automatic steps are driven by the module priority list `proc_list`. In interactive mode:
- `p1` prints the **current** `proc_list`
- `p2` prints the **complete** list of available modules
- `cp` edits procedure priorities (custom `proc_list`)

**Hybrid approach (recommended):** put `stop batch` into `proc_list` after a set of “safe” initial simplifications. Start in batch mode; when no earlier module applies, `stop batch` triggers a switch into interactive mode.

### 5.2 Interactive vs automatic equation selection

There is an “expert mode” idea:
- `expert_mode = t` ⇒ Crack selects equations for the next step.
- `expert_mode = nil` ⇒ user/agent is prompted to select 1–2 equations for the next step.

`command t` toggles this behavior in interactive sessions.

### 5.3 One-step / many-step control (interactive)

- `a` : do **one** automatic step (try modules in `proc_list` until one succeeds)
- `g` : run for a number of automatic steps
- `#` : execute module number `#` **once**
- `l` : repeat a specific module as long as it succeeds or for a specified number of times

### 5.4 Time limits and safe stopping

- `st` sets a CPU time limit for uninterrupted run.
- There are safeguards to limit runaway subcomputations by bounding **garbage collections** for expensive tasks:
  - `max_gc_elimin`, `max_gc_fac`, `max_gc_red_len`, `max_gc_short`, `max_gc_ss`.

### 5.5 External interruption of batch runs (file-based)

To interrupt a running automatic computation and switch to interactive:
- copy `stop_crack` into the run directory and rename it to `stop`.
- delete `stop` to resume batch computation.

---

## 6) Interactive command reference (what you can type)

Enter `h` or `?` for interactive help.

### 6.1 Inspecting data

| cmd | meaning |
|---|---|
| `e` | print equations |
| `eo` | overview of functions in equations |
| `pi` | print inequalities |
| `f` | print functions and variables |
| `v` | print all derivatives of all functions |
| `s` | print statistics |
| `fc` | print number of free cells |
| `pe` | print value of an algebraic expression (may use equation names) |
| `ph` | print interactive input history |
| `pv` | print value of any Lisp variable |
| `pf` | print number of occurrences of each function |
| `pr` | print active substitution rules |
| `pd` | plot occurrence of functions in equations |
| `ps` | plot statistical history over time |
| `lc` | list all case distinctions (manual also mentions `ls` elsewhere; if one fails try the other) |
| `ws` | write statistical history to file |
| `sn` | show name of session |
| `ss` | find and print sub-systems |
| `w` | write equations into a file |

### 6.2 Proceed / execution control

| cmd | meaning |
|---|---|
| `a` | do one step automatically |
| `g` | go on for a number of steps automatically |
| `t` | toggle automatic vs user selection of equations (`expert_mode`) |
| `p1` | print modules in current batch-mode priority list (`proc_list`) |
| `p2` | print complete list of modules |
| `#` | execute module number `#` once |
| `l` | execute a specific module repeatedly |
| `sb "file"` | save complete backup to file |
| `rb "file"` | read backup from file |
| `ep` / `dp` | enable / disable parallelism |
| `pp` | start an identical parallel process |
| `kp` | kill a parallel process (**note:** `kp` is also listed elsewhere for toggling `keep_parti`; treat as context-sensitive) |
| `x` | exit interactive mode for good (return to batch/automatic) |
| `q` | quit current level (or crack if at level 0) |

### 6.3 Change flags & parameters (interactive shortcuts)

| cmd | meaning |
|---|---|
| `pl` | set `print`: max length of expression printed |
| `pm` | toggle printing more/less PDE info (`print_more`) |
| `pa` | toggle printing all/not all PDE info (`print_all`) |
| `cp` | change procedure priorities (`proc_list`) |
| `og` | toggle ordering: lex(functions) higher priority than derivative ordering (`lex_fc`) vs opposite |
| `od` | toggle derivative ordering mode (`lex_df`) |
| `oi` | interactive change ordering on variables |
| `or` | reverse ordering on variables |
| `om` | randomly mix ordering on variables |
| `of` | interactive change ordering on functions |
| `op` | print current ordering |
| `ne` | root name for new equations (default `'e`) |
| `nf` | root name for new functions/constants (default `'c`) |
| `ni` | root name for new identities (default `'id`) |
| `na` | toggle NAT output switch `!*nat` |
| `as` | input an assignment (set any flag/parameter) |
| `kp` | toggle storing a partitioned copy of each equation (`keep_parti`) (**note:** also used as “kill parallel process” in proceed list) |
| `fi` | toggle allowing integrations involving unresolved integrals (`freeint`) |
| `fa` | toggle allowing solutions of ODEs involving `abs` (`freeabs`) |
| `cs` | toggle confirmation of intended substitutions and case-order in factorizations (`confirm_subst`) |
| `fs` | enforce direct separation |
| `ll` | change line length |
| `re` | toggle recycling equation names (`do_recycle_eqn`) |
| `rf` | toggle recycling function names (`do_recycle_fnc`) |
| `st` | set CPU time limit for uninterrupted run |
| `cm` | add a comment to history list |
| `lr` | add a LET-rule |
| `cr` | clear a LET-rule |

### 6.4 Change problem data (equations / inequalities)

| cmd | meaning |
|---|---|
| `r` | replace or add one equation |
| `rd` | reduce an equation modulo LET rules |
| `n` | replace one inequality |
| `de` | delete one equation |
| `di` | delete one inequality |
| `c` | change a flag or property of one PDE |
| `pt` | perform a transformation of functions and variables |

### 6.5 Identities

| cmd | meaning |
|---|---|
| `i` | print identities between equations |
| `id` | delete redundant equations |
| `iw` | write identities to a file |
| `ir` | remove list of identities |
| `ia` | add or replace an identity |
| `ih` | start recording histories and identities |
| `ip` | stop recording histories and identities |
| `ii` | integrate an identity |
| `ic` | check consistency of identity data |
| `iy` | print history of equations |

### 6.6 Trace and debug

| cmd | meaning |
|---|---|
| `tm` | toggle tracing main procedure (`tr_main`) |
| `tg` | toggle tracing generalized separation (`tr_gensep`) |
| `ti` | toggle tracing generalized integration (`tr_genint`) |
| `td` | toggle tracing decoupling (`tr_decouple`) |
| `tl` | toggle tracing decoupling length reduction (`tr_redlength`) |
| `ts` | toggle tracing algebraic length reduction (`tr_short`) |
| `to` | toggle tracing ordering procedures (`tr_orderings`) |
| `tr` | trace an arbitrary procedure |
| `ut` | untrace a procedure |
| `br` | Lisp break |
| `pc` | do a function call |
| `in` | read a REDUCE file |

---

## 7) Module catalog (procedure numbers)

This is the “complete list” (shown by `p2`) used in `proc_list`. Enter the number to run the module once.

### 7.1 Always-first task manager
- **(1) to do**: execute tasks from hot list (`to_do_list`). Should be first in `proc_list`.

### 7.2 Substitution modules
- **(3–6, 15–21) subst level ?**: substitute functions by expressions; variants differ by size limits/filters. Details of each variant live in `crmain.red`.

Key substitution control concepts (filters mentioned in the manual):
- limit equation size used for substitution (`length_limit` via `subst*`)
- limit target equation sizes (`target_limit*`)
- allow only linear equations for substitutions (`lin_subst`)
- bound cost/size growth (`cost_limit`, `cost_limit5`)
- only substitute by expressions involving exclusively functions of fewer variables (`less_vars`)
- avoid substitutions that force case splits like “coefficient = 0 or not”
- optionally spend extra effort to choose a substitution with minimal global growth (`min_growth`)
- interactive substitution choice is aided by `confirm_subst` / `cs`.

### 7.3 Separation (splitting) modules
- **(2) separation**: *direct separation* (variable occurs only explicitly, or in parametric functions)
- **(10) quick gen separation**: generalized separation with upper size bound
- **(26) gen separation**: indirect separation for **linear** problems
- **(48) gen separation2**: indirect separation for **nonlinear** PDEs

### 7.4 Integration modules
- **(7) quick integration**: integrate very specific short equations (e.g. `0 = ∂^n f / ∂x^n`)
- **(24) full integration**: integration of equations that lead directly to a substitution
- **(25) integration**: any integration (lowest priority among these)

### 7.5 Factorization (case splitting)
- **(8) factorize to substitute**: split into subcases only if setting factors to zero enables substitutions (nonlinear only)
- **(47) factorize any**: split into subcases based on factorization even without guaranteed substitution

### 7.6 Gröbner / elimination / decoupling family
- **(30) decoupling**: pseudo differential Gröbner basis steps (integrability conditions + reductions)
- **(27) diff length reduction**: do Gröbner/decoupling-like steps only if they *shorten* an equation (safety mode)
- **(57) high prio decoupling**: decoupling step restricted to two equations involving ≤3 functions (focus on small subsystems)

### 7.7 Linear-system support (experimental)
- **(12) drop lin dep**
- **(13) find 1 term eqn**
- **(14) trian lin alg**

### 7.8 Underdetermined single DE solvers (linear problems)
- **(22) undetlinode**: parametric solution of a single underdetermined linear ODE (non-constant coefficients). Can produce very large equations if minimal order is high.
- **(23) undetlinpde**: parametric solution of a single underdetermined linear PDE (experimental).

### 7.9 Algebraic length reduction / shortening
- **(11) alg length reduction**: length reduce via algebraic combinations (linear problems). Be careful when combined with decoupling (possible cycles: “shorten” vs “lower derivative order”).
- **(27) diff length reduction**: differential reduction (see above).

### 7.10 Other structural modules
- **(31) add differentiated pdes**: useful for nonlinear differential equations with leading derivative occurring nonlinearly
- **(32) add diff ise**: treatment of nonlinear indirectly separable equations
- **(33) multintfac**: search for integrating factors for a system (slow; use only with low priority)
- **(34) alg solve single**: for equations quadratic in the leading derivative
- **(35) alg solve system**: solve a (sub)system algebraically for functions or derivatives
- **(9) subst derivative**: replace a derivative by a new function globally
- **(36) undo subst derivative**
- **(28) del redundant de**: delete redundant equations
- **(29) idty integration**: integrate an identity
- **(40) del redundant fc**: drop redundant functions/constants by formulating and solving an overdetermined PDE system that sets them to zero (may be slow if many functions)
- **(39) find trafo**: detect a single first-order linear PDE in one function, solve via characteristics, and apply a variable transformation so the PDE becomes integrable and useful for substitution
- **(41) sub problem**: solve a subset of equations first (experimental)

### 7.11 Subsystem search helpers (use with `flin`)
Find overdetermined subsystems with limited function count; variants differ in max function count and whether to exclude/include functions from `flin`.

- **(49–52)**: find subsystems with ≤2/3/4/5 functions, none from `flin`
- **(53–56)**: same but only functions from `flin` are considered (others ignored)

### 7.12 User extension / algebraic solver / solution checking
- **(37) change proc list**: reserved procedure name for a user procedure that changes `proc_list` in a fixed manner during a run
- **(38) stop batch**: switch from batch to interactive when reached in `proc_list`
- **(58) user defined**: empty template module for custom steps (see template below)
- **(59) alg groebner**: call Reduce `groebnerf` assuming fully algebraic polynomial system; follow each algebraic solution branch
- **(60) solution check**: test whether a specific solution (defined in a user procedure) is still included in the current general solution

**Template (58):**
```reduce
symbolic procedure user_defined(arglist)$
begin
  % arglist is a lisp list {pdes, forg, vl_} where
  % pdes = list of names of all equations
  % forg = list of original functions + their values as far as known
  % vl_  = list of independent variables
  ...
  return if successful then list(pdes, forg) else nil
end$
```

**Template (60):**
```reduce
algebraic procedure sol_define$
<<
  % Example solution to test:
  % s = h_(t) - y^2/t^2, u = y/t with h_ = h_(t)
  depend h_, t$
  { s - (h_ - y**2/t**2),  u - y/t }
>>$
```

---

## 8) How major modules work (minimal math + operational consequences)

### 8.1 Pseudo differential Gröbner basis via “decoupling” (module 30)

Goal: drive a PDE system toward an involutive/passive form by eliminating “leading derivatives” using integrability conditions.

Mechanism (conceptual):
1. Choose a **total ordering** of functions and their partial derivatives.
2. For pairs of equations, differentiate as needed to align their **leading derivative (LD)**.
3. Treat the pair as algebraic in the LD and compute an LD-free remainder (Euclidean-like elimination).
4. Add the new equation; if one original was not differentiated, it is a **simplification step** and can replace the old equation.

Ordering controls:
- Variable ordering: `oi`, `or`, `om`
- Function ordering: `of`
- Priority between function lex order vs derivative ordering: `og` (`lex_fc`)
- Derivative ordering style: `od` (`lex_df`)
- `op` prints the current ordering.

Practical guidance:
- Decoupling/elimination can cause expression swell; keep its priority low unless needed, or use safer variants like (27)/(57).

### 8.2 Integration of exact PDEs (modules 7/24/25; generalized integration controlled by `genint`)

Crack tries to decide if a differential expression `D(...)` is a **total derivative** w.r.t. some variable `x_k`:

\[
D(x_i, f_j, f_{j,p}, f_{j,pq}, \dots) = \frac{d}{dx_k} I(x_i, f_j, f_{j,p}, \dots)
\]

If so, replace `0 = D` by `0 = I + c_r`, where `c_r` is an integration “constant”/function depending on all variables **except** `x_k`.

Preconditions:
- `D` polynomial in unknown functions and derivatives.
- To explicitly compute `I`, terms must be formally integrable w.r.t. `x_k` or contain unknowns depending on `x_k`.

Algorithm (core idea):
- Repeated partial integration of the term with the **highest `x_k`-derivative** of any unknown function, lowering the `x_k`-order step by step.
- When only explicit `x_k` terms remain, Reduce’s integrator is used for formal integration.

Speed-up idea:
- Partition the sum into independent partial sums by dropping `x_k`-derivatives and collecting terms with equal labels; each partition must be integrable on its own.

Generalized integration:
- If residual terms contain functions of `x_k` that depend only on subsets of variables, Crack can still integrate by introducing **additional differential conditions** in fewer variables. `genint` limits how many new functions/extra equations are introduced per generalized integration.

**Operational consequence:** integrations tend to introduce new functions of fewer variables; this often enables later separation/substitution.

### 8.3 Direct separation (module 2)

Applies when at least one independent variable occurs **only explicitly** (or only as argument of *parametric* functions not being solved for). Then Crack splits by setting coefficients of linearly independent expressions in that variable to zero.

Example pattern:
- If variable `z` appears only as `1`, `z`, `z^2`, etc., then set each coefficient to zero.

Independence checking:
- If `independence ≠ nil`, Crack stops if linear independence is unclear and asks whether to proceed.

Parametric functions and the 4th argument:
- If a function (e.g. `h(z)`) is **parametric** (not solved for), exclude it from `{funj}` and include `z` in the 4th argument `{varq}` to declare `z` as an independent variable of the full problem.

### 8.4 Indirect separation (modules 10/26 for linear; 48 for nonlinear)

Used when **every variable** is an argument of at least one unknown function, but **no function depends on all variables** (e.g. `0 = f(x) + g(y)`), so no variable appears “only explicitly”.

High-level method:
- Choose a variable that appears in as few functions as possible.
- Eliminate all functions containing that variable by targeted differentiation/division operations, tracking coefficient factors as integrating factors for a backward integration step.
- After elimination, do direct separation on the remaining equation(s).
- Substitute results back; repeat if needed.

Practical consequence:
- Indirect separation is systematic but can create many derived conditions; keep priorities appropriate to linear/nonlinear regime.

### 8.5 Substitutions (family (3–6,15–21))

Substitutions can dramatically shrink or blow up a system, so Crack provides filters and optional interactive confirmation. Automatic selection (within a substitution level) prefers:
1. substitutions that avoid case splits (if possible),
2. shortest usable equation.

Use `cs` / `confirm_subst` to force confirmation / manual choice among candidate substitutions.

### 8.6 Factorization and case management (8,47)

Factorization is a main way to simplify nonlinear problems but can create combinatorial case explosions.

- (8): only factorize if each factor can enable a substitution (more conservative)
- (47): factorize any (more aggressive)

The order of exploring factors matters; `cs` can be used to confirm/choose the order.

### 8.7 Length reduction (11 and related)

Goal: replace an equation `E2` by a shorter linear combination `αE1 − βE2` (`β ≠ 0`) that cancels many terms.

Heuristic described:
- Compute quotients (term(E2)/term(E1)); if a quotient occurs `m` times, then `αE1 − βE2` has ≤ `n1 + n2 − 2m` terms.
- Accept if this is ≤ `max(n1, n2)`.

Benefits:
- more factorization opportunities,
- safer substitutions (less growth),
- more integrable/ODE-like forms,
- increased sparsity (helps elimination planning).

---

## 9) Practical strategy notes from the manual

### 9.1 Overdetermined linear PDEs vs nonlinear PDEs
- Large bilinear algebraic problems and many linear PDE systems are relatively safe to try automatically.
- Nonlinear PDE systems often require tight interactive control.

### 9.2 Preserving bilinear structure (`flin`)
For bilinear systems with variable sets `{a_i}` and `{b_j}` where equations are linear in each set but nonlinear overall, preserve linearity of the larger set (often `{b_j}`) as long as possible:

- substitute only `b_j` in terms of `a_i`/other `b_k`, or `a_i` in terms of `a_k`, but **not** `a_i` in terms of `b_k`
- do elimination steps for `b_j` or for `a_i` only in subsystems that contain **no** `b_k`

Set `flin` **before** calling Crack to mark functions that occur only linearly in an otherwise nonlinear problem.

### 9.3 Special functions (sin/cos/etc.) and LET rules
- Before adding LET rules for trig/special functions, inspect existing rules (e.g. in `crinit.red`) to avoid simplification cycles.
- Crack switches off some trig LET rules during integrations so as not to interfere with Reduce’s integrator.
- Use `lr` to add and `cr` to clear LET rules interactively.

---

## 10) Saving, replaying, and starting from backups

### 10.1 Backups
- `sb "file"`: save complete state (all global variables/data) to ASCII file
- `rb "file"`: restore state from backup file
- You can also start a computation from a backup file:
  1. load Crack
  2. run `CRACKSHELL()$`
  3. provide the backup file name when prompted

### 10.2 History and replay
- Crack records all keystrokes in a history list.
- `ph` prints history after each interactive step.
- After completion, `lisp reverse history;` returns the full input list.
- Set Lisp variable `old_history` before calling Crack with `off batch_mode` to replay the previous interactive steps automatically until `old_history` is exhausted.

---

## 11) Managing many solutions (nonlinear)

- `collect_sol`: if `t`, accumulate solutions and return them at the end; may be set to save memory when many special solutions exist.
- Optional user hook: define an algebraic procedure `crack_out(eqns, assigns, freef, ineq)` (in `crmain.red`) to process each found solution immediately.
- After a run, solutions can often be merged to remove artificial case splits using `merge_sol()`.
- Redundant integration constants/functions may exist if integrations were done before full decoupling; postprocess with:
  - flag `adjust_fnc`
  - `drop_const()`
  - `dropredundant()`
  - or module (40) `del redundant fc`.

---

## 12) Parallelization (optional)

Commands:
- `ep` enable parallelism, `dp` disable
- `pp` start an identical parallel process (duplicate current state)
- `kp` kill a parallel process (see note about command overloading)
- `!*iconic` controls whether new processes appear as icons (`t`) or windows (`nil`)

Use cases:
- safely try “risky” operations (e.g., substitutions/factorizations) on a clone without endangering the original run.
- distribute subcase solving across a cluster (esp. when many factorization-induced cases exist).

---

## 13) Transformations

- `pt` (interactive) performs a transformation of the whole problem: express old functions/variables in terms of new functions/variables.

Special case:
- Module **(39) find trafo** detects a single first-order linear PDE in one function, solves characteristic ODE system, and performs a transformation so the PDE becomes integrable by the integration modules and yields substitution-friendly integration functions.

---

## 14) Standard ODE solving (Reduce ODESolve)

Crack leverages Reduce’s ODESolve package for standard ODE types.

Standalone usage:
```reduce
depend f, x;
odesolve(ODE, f, x);
```

Crack also recognizes certain PDEs as ODEs in a variable for a specific partial derivative (e.g. treat `0 = f_xxy + f_xxyy` as first-order ODE in `y` for `f_xxy`).

---

## 15) Technical notes (environment)

- Requires **Reduce 3.6 or later**.
- PSL version is faster; CSL appears more stable on Windows and provides portable compiled code.
- Memory needs are application-dependent (small tests can run in ~4MB; large problems can consume arbitrarily much memory).

Files shipped with Crack:
- `crack.red` : reads in `cr*.red` files
- `crack.tst` : test examples
- `crack.rlg` : output of `crack.tst`
- `crack.tex` : full manual

---

## 16) Canonical example inputs (from the manual)

### 16.1 Exact/generalized PDE integration example
```reduce
depend f, x, y;
depend g, x;
crack({2*df(f,y)*df(g,x)+2*df(f,x,y)*g+g*df(g,x)**3
      +x*df(g,x)**4+3*x*g*df(g,x)**2*df(g,x,2)
      +g**2*(y**2+x*sin y+x**2*e**y)},
     {}, {f,g}, {});
```

### 16.2 Direct separation with a parametric function (need 4th arg)
```reduce
depend f, x, y;
depend g, x;
depend h, z;
crack({df(f,y)+z*f**2+(z+h)*df(g,x)+h*y*g**2},
     {}, {f,g}, {z});
```

### 16.3 Indirect separation example
```reduce
depend f, x;
depend g, y;
crack({f*g - x*df(f,x)/2 - df(g,y) - (1+x**2)*y},
     {}, {f,g}, {});
```

---

## 17) Global variables and flags (names you may set)

Crack stores configuration and state in global symbolic fluid variables, accessible before a run via Lisp assignment, e.g.:
```reduce
lisp(print_ := 8)$
```
and during interactive sessions via `pv` (inspect) and `as` (assign).

### 17.1 Complete list of global variable identifiers (as given in the manual)

```text
!*allowdfint_bak  !*dfprint_bak  !*exp_bak  !*ezgcd_bak  !*fullroots_bak
!*gcd_bak         !*mcd_bak      !*nopowers_bak  !*ratarg_bak  !*rational_bak
!*batch_mode  abs  adjust_fnc  allflags  batchcount  backup  collect_sol
confirm_subst  cont  contradiction  cost_limit5  current_dir
default_proc_list  do_recycle_eqn  do_recycle_fnc  done_trafo
eqname  expert_mode  explog  facint  flin  force_sep  fname  fnew
freeabs  freeint  ftem  full_proc_list  gcfree!*  genint  glob_var
global_list_integer  global_list_ninteger  global_list_number  high_gensep
homogen  history  idname  idnties  independence  ineq  inter_divint
keep_parti  last_steps  length_inc  level  lex_df  lex_fc  limit_time
lin_problem  lin_test_const  logoprint  low_gensep  max_gc_counter
max_gc_elimin  max_gc_fac  max_gc_red_len  max_gc_short  max_gc_ss
max_red_len  maxalgsys  mem_eff  my_gc_counter  nequ  new_gensep  nfct
nid  odesolve  old_history  orderings  target_limit_0  target_limit_1
target_limit_2  target_limit_3  target_limit_4  poly_only  potint  print
print_all  print_more  proc_list  prop_list  pvm_able  quick_decoup
record_hist  recycle_eqns  recycle_fcts  recycle_ids  reducefunctions
repeat_mode  safeint  session  simple_orderings  size_hist  size_watch
sol_list  solvealg  stepcounter  stop  struc_dim  struc_eqn  subst_0
subst_1  subst_2  subst_3  subst_4  time  time_limit  to_do_list
tr_decouple  tr_genint  tr_gensep  tr_main  tr_orderings  tr_redlength
tr_short  trig1  trig2  trig3  trig4  trig5  trig6  trig7  trig8  userrules  vl
```

### 17.2 Frequently used flags/parameters (defaults in parentheses)

> Note: the manual contains a few inconsistencies in “which interactive shortcut toggles which trace flag”. Use the **interactive help list** (Section 6.6 above) as the authoritative mapping for trace toggles.

- `!*batch_mode` (t): batch/automatic if `t`, interactive if `nil`. Also settable by `ON/OFF BATCH_MODE`.
- `print` (12): max printed expression length (`pl`).
- `print_more` (t), `print_all` (nil): verbosity toggles (`pm`, `pa`).
- `confirm_subst` (nil): require confirmation for substitutions and factor case order (`cs`).
- `expert_mode` (nil): whether Crack chooses equations (`t` toggles behavior in sessions).
- `flin` (nil): functions to preserve linearity for bilinear-ish problems (must be set before `crack`).
- `freeint` (t): only integrate if explicit part is integrable (`fi`).
- `freeabs` (t): avoid ODE solutions involving `abs` (`fa`).
- `genint` (15): max number of new functions/extra equations introduced by generalized integration (nil disables generalized integration).
- `independence` (nil): interactive control of linear independence in separations.
- `keep_parti` (nil): store partitioned copy of each equation (speeds some simplifications; costs memory).
- `lex_fc` (t), `lex_df` (nil): ordering controls (`og`, `od`).
- `limit_time` (nil): if set, equals `time() + seconds` allowed in batch mode; combined with `time_limit`.
- `max_gc_*`: limits for expensive operations (`fac`, `elimin`, `red_len`, `short`, `ss`).
- `mem_eff` (t): be memory efficient even if slower.
- `odesolve` (100): max length (terms) of a DE to be integrated as ODE.
- `potint` (t): allow “potential integration”.
- `quick_decoup` (nil): faster decoupling with less care for saving memory.
- `safeint` (t): use only ODE solutions with non-vanishing denominator.
- `solvealg` (nil): use `SOLVE` for algebraic equations.
- `struc_eqn` (nil): treat equations as structural equations (special applications).
- `subst_*`: max length of substituted expression for different substitution procedures.
- `target_limit_*` (nil): bound `length(pde)*length(subst_expr)` for eligible targets.
- `time` (nil): print time needed for running `crack`.
- `time_limit` (nil): interrupt batch mode into interactive mode after limit (when active).

---

## 18) Minimal “agent playbook” for using Crack effectively

1. **Declare dependencies** with `DEPEND` for every unknown function (and parametric functions too).
2. Choose `{fun1,...}` carefully: include only functions you want Crack to compute; keep parametric functions out.
3. Include “extra” independent variables (not in any `fun` argument list) in the 4th argument.
4. Start in batch mode with a conservative `proc_list`, or include `stop batch` for a controlled handoff to interactive.
5. In interactive mode:
   - inspect: `e`, `eo`, `f`, `s`, `pd`, `ss`
   - adjust priorities: `p1`, `cp`
   - perform controlled steps: `a`, `#`, `l`
6. Use `sb` regularly before risky substitutions/factorizations; branch experiments via `pp` in parallel mode if available.
7. For bilinear-ish problems, set `flin` before the run and preserve linearity.
8. If solutions look bloated from integrations, postprocess with `adjust_fnc` / `dropredundant()` / module (40).
