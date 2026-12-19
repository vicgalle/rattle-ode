# What the ODE proofs establish

The [Rattle API](README.md) and the [AnTT steps](specs/Methods.antt)
share a calling convention. A contract specifies the sequence and grouping
of arithmetic operations. AnTT can run the same step on formal series,
exact scalars, Rattle's IEEE 754 values, or values carrying error bounds.
Each interpretation answers a different question.

## Formal order

These identities use arbitrary field and derivative symbols. They check
the coefficients before the first omitted degree. A local error constant
for a particular equation still needs a bound on the omitted terms.

| Method | Entry point | Result |
| --- | --- | --- |
| Midpoint and Euler | [`order_two` and `embedded_high`](specs/Methods.antt), [`embedded_euler`](analysis/src/OrderOne.antt) | Midpoint gives `y + h f + h² Df[f]/2` through degree two. The companion gives `y + h f`. |
| Classical RK4 | [`order_four`](analysis/src/OrderFour.antt) | All eight elementary differentials through degree four agree. |
| Dormand–Prince | [`order_five` and `embedded_four`](analysis/src/OrderFive.antt) | All 17 coefficients through degree five agree for the high answer. All eight through degree four agree for the low answer. |
| Velocity Verlet | [`order_two`](analysis/src/Verlet.antt) | For `q′ = v, v′ = a(q)`, the second-order terms are `a(q)/2` and `Da(q)[v]/2`. |
| Backward Euler | [`first_order` and `further`](analysis/src/OrderOne.antt) | Any positive number of corrections matches the linear term. Two or more give `h² Df[f]`, twice the corresponding term in the exact flow. |

For the Runge–Kutta order checks, the formal displacement δ starts at
zero. Comparing the coefficients of `h δ′` and `h f(y+δ)` checks the
nonlinear derivative terms as well as the linear ones. The midpoint and
classical steps use half increments, so the final classical weights are
`(1,2,2,1)/3` on those increments.

The [Dormand–Prince tableau](tools/tableau.py) uses full increments.
It generates the [Rattle stages](src/dormand_prince.rt) and the
[AnTT model](specs/DormandPrince.antt) from the same rational coefficients.
The method is [Dormand–Prince 5(4)](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.RK45.html).
The low weights correspond to adding the embedded error coefficients
to the high weights in the [SciPy tableau](https://github.com/scipy/scipy/blob/main/scipy/integrate/_ivp/rk.py).
From this repository, run `python3 tools/tableau.py --check` to check the
generated files or omit `--check` to regenerate them.

## Fixed-step error and convergence

[`Space`](analysis/src/Lib.antt) supplies a distance and inequalities
for addition and scaling. For order `p`, let Φ be an exact-arithmetic
step. The [propagation theorem](analysis/src/Propagation.antt) and its
[perturbation version](analysis/src/Perturbation.antt) assume matching
initial values, `L > 0`, `C ≥ 0` and `n h ≤ T`.

- Φ amplifies distances by at most `exp(L h)`.
- Each reference sample satisfies `dist(Φ(rₖ), rₖ₊₁) ≤ C h^(p+1)`.
- For a perturbed step, `dist(yₖ₊₁, Φ(yₖ)) ≤ ρ` at the **computed** input,
  with `ρ ≥ 0` and `h > 0`.

```text
dist(yₙ, rₙ) ≤ ((exp(L T) − 1) / L) (C h^p + ρ / h)
```

The exact version drops the roundoff term and allows `h = 0`.
Refining the step with fixed `ρ` can increase the roundoff contribution.

The following modules derive amplification estimates from field
Lipschitz constants. Each supplies `bound`, `perturbed` and
`error_tends_to_zero`. The limit theorem assumes a uniform local
estimate as the grid is refined.

| Module | Lipschitz constant | L in the bound | p |
| --- | --- | --- | ---: |
| [Midpoint](analysis/src/Midpoint.antt) | K for the field | K | 2 |
| [RK4](analysis/src/RK4.antt) | K for the field | K | 4 |
| [Dormand–Prince](analysis/src/DormandPrince.antt) | K for the field, with the `Signed` scaling law | 6 K | 5 |
| [Verlet](analysis/src/Verlet.antt) | K for the acceleration | 1 + K | 2 |

For `y′ = y` from 1, the [midpoint and RK4 analysis](analysis/src/Growth.antt)
proves the local hypotheses with `C = exp(T)` on `0 ≤ h ≤ 1`.
[The DP5 analysis](analysis/src/GrowthDP.antt) uses the transfer polynomial
`P₅(h) + h⁶/600`, where P₅ is the degree-five Taylor polynomial for
the exponential. Its excess over `exp(h)` lies between 0 and `h⁶/3600`.
The resulting global bound is
`(exp(2T) − 1) exp(T) h⁵ / 7200`.
The [Taylor estimates](analysis/src/Taylor.antt) use derivative inequalities.

## Certified fixed-step solutions

The [Rattle functions](fp/src/certified.rt) and their [AnTT proofs](analysis/src/CertifiedSolvers.antt)
share a [grid](fp/specs/Lib.antt) containing the initial value, the
binary64 step, a maximum count $N$ and a rate $r$. The driver computes the
radius $nr$ before running the solver. It returns a centre and radius to
avoid rounding either endpoint of the enclosure inward.

[`Certification.Plan`](analysis/src/Certification.antt#L142) pairs that
grid with a reference sequence and proofs of two facts.

1. [`Radius.Exact`](analysis/src/Radius.antt) proves that computing
   `float(n) * rate` in binary64 gives the exact real product $nr$. The
   supplied rates are powers of two. The proof covers all unsigned 32-bit
   counts, including zero.
2. [`Budget`](analysis/src/Certification.antt#L46) proves that at every
   $n \le N$ the iterate is finite and its error against the reference
   is at most $nr$. For an ODE, use the solution samples $y(nh)$ as the
   reference and justify that solution separately.

[`certified`](analysis/src/Certification.antt#L153) proves that a successful
request returns finite values and encloses the reference within the finite
tolerance. [`complete`](analysis/src/Certification.antt#L158) proves that
every in-range request with finite tolerance at least $nr$ succeeds.
At zero steps the radius is zero. A refusal says what the bound can certify,
even if the actual error happens to be smaller.

### Proving a budget for another equation

Start with [`from_steps`](analysis/src/Certification.antt#L53). Suppose the
initial value is exact and the machine iterates stay finite through step $N$.
Let $e^b$ bound how much one exact-arithmetic step amplifies distances,
$\delta$ bound local truncation on the reference, and $\rho$ bound
roundoff at each computed input. Take $b,\delta,\rho \ge 0$. Any rate satisfying

$$
r \ge e^{Nb}(\delta+\rho)
$$

gives a valid linear budget. For RK4 one choice is $b=Lh$ and
$\delta=Ch^5$. Choose a representable rate rounding **up** and prove the
scaling exact. The [binary64 proof library](#using-the-binary64-proof-library)
helps bound $\rho$. The low-level `integrate_with_budget` checks the
arithmetic and tolerance at runtime. Supplying a rate alone cannot
establish its mathematical validity.

The built-in solvers use tighter estimates. For growth, the [prefix proofs](analysis/src/RoundedRun.antt)
use $e^t-1 \le 7t/4$ on $[0,1]$ to scale the bound to the requested time.
For quadratic decay, [`Quadratic.prefix`](analysis/src/Quadratic.antt)
uses the bound on the residual $(1+t)y-1$ directly.

## Adaptive integration

[`result_status`](specs/Adaptive.antt) works for **any** trial pair and
acceptance predicate. The ranking function `2 × remaining + width`
decreases on an accepted or rejected trial, starting at most at
`3 × requested`. Rejections keep the time and state unchanged.
The driver never overshoots. An early return certifies failure of a
single tick at the returned state. `complete` gives completion when
single ticks always pass. `preserve` lifts an invariant of accepted
steps to the whole controller.

[`adaptive_bound`](analysis/src/Adaptive.antt) uses the same stability,
local error and perturbation assumptions for passing trials with
duration in `[q,H]`, where `q > 0` is one tick. At the **returned** time t
the bound is

```text
dist(y, r(t)) ≤ ((exp(L t) − 1) / L) (C H^p + ρ / q)
```

The [binary64 acceptance test](analysis/src/RoundedAcceptance.antt)
ensures that accepted values and the tolerance are finite. The gap
between the real values of the two stored numbers is at most
`(1 + 2⁻⁵³) tol + 2⁻¹⁰⁷⁵`, accounting for rounding the subtraction.
Starting from a finite value, the controller returns a finite state even
if the field sometimes supplies NaNs or infinities.

For exponential growth, [`Reliable`](analysis/src/Estimator.antt)
holds for both exact pairs for steps up to one. The local solution
error is bounded by the step size times the gap. If the true gap of
the represented estimates is bounded by g and the two branches have
errors u and v, the global error is at most
`(exp(t) − 1) (g + u + v + u/q)`.
[`Trials`](analysis/src/Trials.antt) checks all widths from 1 to 1024
ticks of length 1/1024, including coefficient rounding and integer
conversion. [`AdaptiveGrowth.certified`](analysis/src/AdaptiveGrowth.antt)
closes the range argument and proves completion from 1 for any initial
width and any target of at most 1024 ticks.

### Why the estimator needs a hypothesis

[`BlindSpot`](analysis/src/BlindSpot.antt) constructs a polynomial
derivative that vanishes at every sampled time of midpoint/Euler, RK4
and Dormand–Prince over a unit step. Its exact solution starts at zero
and ends at any prescribed real m. All three exact-arithmetic schemes
return zero. In the binary64 instance, a scaled clock gives integer
stage times and `m = 17`. The checked `false_success` theorem shows
that both embedded controllers complete the step at tolerance zero
and return the wrong value. This is a failure of sampling even with
a smooth right-hand side.

## Using the binary64 proof library

[`Enclosure.Ball`](analysis/src/Enclosure.antt) carries the actual
float, an ideal rational value, an absolute size bound and an absolute
error bound. Its proof gives finiteness and both inequalities when the
range check succeeds. The constructors cover variables, rounded
constants, addition, multiplication and division by a known nonzero
constant. The product estimate includes the product of the two input
errors. Rattle's rounding bound includes gradual underflow. The
conservative magnitude cutoff of 2³⁰ belongs to this proof technique.

For a new scalar equation with a rational exact field, instantiate
[`ScalarStages.Field`](analysis/src/ScalarStages.antt). Give the exact
field, the IEEE computation and four pieces of evidence on `[−R,R]`.

1. The Lipschitz bound L is nonnegative.
2. The exact field has absolute value at most M.
3. Its variation between two arguments is at most L times their distance.
4. At any finite machine input in range the callback returns a finite
   result, with error at most η relative to the field at that input.

`enclose` then charges `η + L e` at a stage whose argument has error e.
The generic constructors `midpoint`, `classical`, `dormand` and `correct`
accept other scales and error budgets. Discharge their `ready` and
`err` conditions with [`certificate`](analysis/src/Enclosure.antt).

The ready-to-use `Model` takes `R = 4`, `M = 16`, `L = 8` and `η = 2⁻⁴⁴`.
For a finite state with magnitude at most 2 and a finite step of
magnitude at most 1/256, `rk21_error`, `rk4_error` and `dp54_error`
prove finiteness and **absolute one-step roundoff ≤ 2⁻⁴⁷** relative
to the exact formulas at those represented inputs. Both estimates of
each pair are covered. `correction_error` covers one Picard update
when the guess also has magnitude at most 2. A global bound needs a
range argument across steps and a comparison with the differential equation.

### Quadratic decay and exponential growth

- [`QuadraticField`](analysis/src/QuadraticField.antt) instantiates
  the interface for the callback `−1 × (y × y)`.
  [`Quadratic`](analysis/src/Quadratic.antt) differentiates `1/(1+t)`
  and proves its initial value. It bounds the one-step residual
  `(1+h x) RK4(x) − x` and propagates `(1+t) y − 1`. Its induction
  proves each next input is in range, giving absolute solution error
  ≤ 2⁻³⁵ for all steps through 256 at `h = 1/256`.
- [`Stages`](analysis/src/Stages.antt) exploits the identity callback
  for `y′ = y` to tighten the one-step constants. [`RoundedRun`](analysis/src/RoundedRun.antt)
  compares the stage computations to the exact flow restarted at the
  rounded input and closes the input bound by induction. This yields
  the three fixed-step certificates in the [README](README.md).
- [`growth`](growth/src/main.rt) uses an algebraic simplification specific
  to midpoint on `y′ = y`. For `h = 1/65536` it multiplies by the exactly
  representable `8590065665/8589934592` once per step.
  [`Binary64`](analysis/src/Binary64.antt) bounds this rounding by 2⁻⁵⁰.
  [`RoundedGrowth.certified`](analysis/src/RoundedGrowth.antt) proves
  every result satisfying the [contract](growth/specs/Lib.antt) is finite
  and within `13/2³³` of `exp(n h)` for `0 ≤ n ≤ 65536`.

## Polynomial systems

Suppose a program gives you a finite sequence of states. Can you certify
the run without knowing the solution or proving a truncation constant
for the solver? [`Validation.certify`](analysis/src/Validation.antt) takes
a checked trace and a positive rational step $h$. For $N$ steps and a
final radius $r_N$, the resulting `Certified` record gives you

- `exact`, a solution $x$ of the stated initial value problem on $[0,Nh]$.
- `unique`, equality with any other solution there.
- `samples`, finiteness of every stored coordinate and an absolute error
  of at most $r_N$ at every grid point, including the initial point.
- `continuous`, the same error bound for a piecewise polynomial through the samples.
- `local`, the sharper bound $r_{j+1}$ everywhere on segment $j$.

A [solution](analysis/src/Flow.antt) has the prescribed initial value and
a proof of `Deriv` for each coordinate. This is AnTT's bounded derivative
with a uniform quadratic remainder on the interval. The uniqueness theorem
does not require a second solution to stay inside our enclosure.

### From samples to a continuous solution

On step $j$ set $t=(j+u)h$, $0\le u\le1$. Decode the adjacent samples as
exact rationals. Fit a [quintic](analysis/src/Quintic.antt) $P$ through
them in each coordinate. We propose coefficients from the Taylor recurrence
for $P'=hF(P)$ through degree five, truncating each coefficient toward zero
on a $2^{-80}$ grid. We then replace the linear term so the right endpoint
matches exactly. The check works even when this prediction is poor, provided
the resulting inequalities pass.

For a polynomial $Q$, let $\lVert Q\rVert_1$ be the sum of the absolute
values of its coefficients. It bounds $|Q(u)|$ on this unit interval.
[Substitution](analysis/src/Polynomial.antt) and
[polynomial arithmetic](analysis/src/PowerSeries.antt) give

$$
d_i=\lVert h F_i(P)-P_i'\rVert_1.
$$

Use the box $|x_i|\le \lVert P_i\rVert_1 + b$, where $b$ is a fixed
padding, here $1/100$. The same expression for the field gives a Lipschitz
bound $K_i$ for $hF_i$ in the maximum norm on the box. Bounds for a product
use the usual product rule for differences.

Start with $r_0$ covering any rounding in the initial state. For every
step the [checks](analysis/src/Reconstruction.antt) require finite
samples and verify, for all coordinates,

$$
0\le r_j\le r_{j+1}\le\min(b,1/2),\qquad
K_i\le1/2,\qquad
r_j+d_i+K_i r_{j+1}\le r_{j+1}.
$$

The last inequality says that the Picard integral operator maps the
tube of radius $r_{j+1}$ around $P$ into itself. The three terms cover
the initial mismatch, the integrated residual and the change in the
field inside the tube. The operator contracts distances by at least
a factor of two. [Picard iteration](analysis/src/Picard.antt) starts
from $P$. The proof [constructs its uniform limit](analysis/src/Halving.antt),
proves the differential equation, [changes the time variable](analysis/src/Mesh.antt)
and [joins adjacent solutions](analysis/src/Join.antt). This also proves
existence over the whole run. No continuation theorem is assumed.

### Checking the error from both sides

Let $Y_j$ be the computed samples. We want to know the largest error

$$
E_h=\max_{0\le j\le N}\max_i |Y_{j,i}-x_i(jh)|.
$$

A single tube supplies an upper bound. For a lower bound, take a second
sequence $G$ on a grid with step $h/m$. The [guide](analysis/src/Reference.antt)
can be any list of dyadic guesses. First certify it against the same
field and initial value to obtain radius $s$. Then check

$$
d=\max_{j,i}|Y_{j,i}-G_{mj,i}|,\qquad d-s\le E_h\le d+s.
$$

[`TwoSided.certify`](analysis/src/TwoSided.antt) checks alignment,
bounds every difference and checks a specific index attaining $d$.
The triangle inequality gives the upper bound. At that index the
reverse triangle inequality gives the lower bound. The proof does
not need to identify the maximizer of the unknown true error.

For tolerance $\tau$, `accept` proves all samples pass if $d+s\le\tau$.
`reject` proves a specific failure if $d-s>\tau$. An interval straddling
the tolerance leaves the question open. `refute` can also test another
coordinate of interest. `first` pairs a violation at step $j$ with a
separate upper bound through $j-1$. [`Recording.earliest`](analysis/src/Recording.antt)
carries that result over to the saved binary64 words.

[`Maximum.compare`](analysis/src/Maximum.antt)
compares the two finite maxima for a pair of grids using their error
intervals. These comparisons concern samples only.

There is a separate [stopping theorem](analysis/src/Horizon.antt).
For a particular step size and radius recurrence, it proves the last
index with $r_j\le\tau$, checks the next radius and rules out any later
passing prefix within that budget. Exhausting the budget does not show
that a sample is wrong.

### Locating a crossing

To certify the time at which coordinate $i$ reaches level $a$,
[`above`](analysis/src/Observations.antt) checks $F_i(x(t))\ge m>0$
on each whole segment. It bounds the constant term of $F_i(P)$ from
below after subtracting the absolute tail and a Lipschitz allowance
for the tube. The [event theorem](analysis/src/Crossing.antt) evaluates
the polynomial at two rational times. After allowing for the error,
the first value must be at most $a$ and the second at least $a$.
Continuity gives a crossing. Strict increase proves uniqueness on
the entire interval. This test is specific to monotone coordinates.

### Adding a polynomial problem

Start with [`Systems.duffing`](analysis/src/Systems.antt). The polynomial
checker accepts arbitrary finite expressions made from rational constants,
variables, addition and multiplication. It does not impose a degree-two
limit or require a particular numerical method.

1. Choose a coordinate type `I` and a stored state type `V`. Use `two`
   for two coordinates and `more` for each extra one. The `Axes` record
   proves that successful tests cover every coordinate and gives a common
   upper bound for any family of real values.
2. Fill in [`Problem I V`](analysis/src/Reconstruction.antt). Write
   `field` and `initial` for the real equation. Give `start`, `advance`
   and `read` for the computed states. Use the same step function as in
   your [Rattle contract](lab/src/duffing.rt), including the exact
   grouping of floating-point operations. Set `h` to the full step.
3. Prove `Through` for the desired prefix. [`Flight.coarse`](analysis/src/Flight.antt)
   shows the small case in one block. For longer runs use
   [`Checkpoints.link`](analysis/src/Checkpoints.antt) to check the
   endpoint state and radius of each block. With no event, use `always`.
   Pass the result to `certify`.
4. For an event, use the derivative guard instead and supply the level,
   times and containing cells to `crossing`. See the last declaration of
   [`DuffingTrace`](analysis/src/DuffingTrace.antt).

For the three lab problems [`tools/witnesses.py`](tools/witnesses.py)
proposes the radii, states and event windows. [`tools/certificates.py`](tools/certificates.py)
writes the corresponding AnTT declarations. These scripts know the three
coordinate layouts and arithmetic expressions, so a new model needs its
own adapter. Check the generated proofs with AnTT. An incorrect guess
can prevent a proof from checking.

## Driven Duffing oscillator

The [Rattle program](lab/src/duffing.rt) integrates the polynomial system

$$
x'=v,\quad v'=x-x^3-v/5+3c/10,\quad c'=-6s/5,\quad s'=6c/5
$$

from $(-1,1,1,0)$. [`Driven.clock`](analysis/src/Driven.antt) proves
that the last two components are $\cos(6t/5)$ and $\sin(6t/5)$. The
squared distance from this clock has derivative zero and starts at zero.
This identifies the forcing without using an analytic solution for $x$.

`Driven.exact` and `Driven.unique` establish the forced second-order
problem on $[0,5/4]$. `Driven.barrier` proves that every such solution
crosses $x=0$ once, inside the interval returned by `crossing()`.
[`LabResults.duffing_sample`](analysis/src/LabResults.antt) gives the
returned radius $2^{-25}$ for all four coordinates through step 80.

## The Lorenz system

[`LorenzTrace.certified`](analysis/src/LorenzTrace.antt) constructs the
solution starting at $(1,1,1)$, proves uniqueness on $[0,1/8]$ and
bounds the quintic reconstruction error by less than $2.621\cdot10^{-8}$.
Its `event` proves that $y=3$ exactly once, in the interval returned by
[`crossing()`](lab/src/lorenz.rt). [`LabResults.lorenz_sample`](analysis/src/LabResults.antt)
bounds the error in each returned coordinate by $2^{-25}$ through step
128 with $h=1/1024$.

### A second proof using cubic interpolation

An earlier [energy proof](analysis/src/Lorenz.antt) gives a looser
$2^{-15}$ bound for the samples and a cubic interpolant. It applies
to every solution in the same `Deriv` sense.
[`LabResults.lorenz_solution`](analysis/src/LabResults.antt) now supplies
such a solution directly from the general certificate.

On step $n$, put $h=1/1024$ and $t=(n+u)h$ with $0\le u\le 1$.
[Hermite interpolation](analysis/src/Hermite.antt) joins the two computed
points with a cubic $P(u)$. Its endpoint slopes are $hF(P)$, where $F$
is the Lorenz vector field. The checker decodes the binary64 points as
exact rationals. For example, the [floating-point step](lab/specs/Lorenz.antt)
rounds $8/3$, while the checker uses the exact fraction in $F$.

The residual in local time is a polynomial of degree at most six.

$$
R(u)=P'(u)-hF(P(u)).
$$

Since the slopes match at both ends, $R(0)=R(1)=0$. The
[polynomial bound](analysis/src/Hermite.antt#L108) extracts the factor
$u(1-u)\le 1/4$ before bounding the remaining coefficients.
[The audit](analysis/src/LorenzCheck.antt#L124) checks all 128 segments.
[Its real-valued consequence](analysis/src/Lorenz.antt#L31) holds throughout
each segment. Every residual component has magnitude at most
$\varepsilon=10^{-8}$, and $|P_y|\le 6$, $|P_z|\le 2$.

### From residual to error

Write $e$ for the true solution at time $t$ minus $P(u)$, and
$E=e_x^2+e_y^2+e_z^2$. The cubic terms in $E'$ cancel. The only mixed
terms from the field are $2h(38-P_z)e_x e_y$ and $2hP_y e_x e_z$.
This is why the audit needs bounds on just two coordinates of the cubic.

[The energy estimate](analysis/src/LorenzEnergy.antt#L42) gives

$$
E'(u)\le E(u)/24 + 768\varepsilon^2.
$$

Applying the [mean value inequality](analysis/src/Energy.antt#L63)
to $(1-u/24)E(u)$ gives a rational recurrence for a bound on squared error.

$$
B_0=0,\qquad B_{n+1}=\frac{24}{23}(B_n+768\varepsilon^2).
$$

[The proof](analysis/src/Lorenz.antt#L210) shows $E(u)\le B_{n+1}\le 2^{-30}$
throughout each step. At the endpoints the cubic equals the stored
binary64 values, so [each coordinate](analysis/src/Lorenz.antt#L215)
is within $2^{-15}$ of the solution. [The decimal intervals](analysis/src/Lorenz.antt#L234)
follow by rational comparison, independently of how the executable prints floats.

### Existence and uniqueness

AnTT [proves uniqueness](analysis/src/LorenzFlow.antt#L38) on the certified
interval. It also proves a [forward bound](analysis/src/LorenzFlow.antt#L16)
on any interval of existence starting at zero.

$$
x(t)^2+y(t)^2+(z(t)-38)^2\le 1371+\frac{5776}{3}t.
$$

## Torque-free rigid body

Take a body with principal moments of inertia $(24,25,27)$ in consistent
units. Write the angular velocity in the body frame as
$\omega=(15x,18y,10z)$. In these coordinates
[Euler's equations](https://hepweb.ucsd.edu/ph110b/110b_notes/node33.html)
with zero external torque become

$$
x'=-yz,\qquad y'=zx,\qquad z'=-xy.
$$

[The rescaling proof](analysis/src/TopDynamics.antt#L103) checks the three
angular momentum equations. A change in the sign of $y$ means a reversal
of the second body-axis component of angular velocity.

The [Rattle example](lab/src/top.rt#L41) starts at $(3/5,-4/5,3/5)$
and uses classical RK4 with $h=1/64$. For every solution of that initial
value problem on $[0,2]$, [the certificate](analysis/src/TopCertificate.antt#L125)
bounds the error in each component by $2^{-27}$ at all 129 samples.
This includes the rounding of the initial fractions. The bound also holds
[between samples](analysis/src/TopCertificate.antt#L144) for the polynomial
curve described below.

[The general certificate](analysis/src/TopTrace.antt) constructs the solution
without using symmetry or a closed form. [`LabResults.top_solution`](analysis/src/LabResults.antt)
supplies this solution to the specialized argument below. The lab uses
the sharper sample bound from that argument and the tighter event window
$[1.098612287116,1.098612291502]$ from the general certificate, returned
by [`crossing()`](lab/src/top.rt#L74).

### Checking the trajectory

The differential equations preserve
[$x^2+y^2=1$](analysis/src/TopDynamics.antt#L31). The difference
$w=z-x$ obeys $w'=yw$ with $w(0)=0$, so
[$z=x$](analysis/src/TopDynamics.antt#L48) throughout the run.
AnTT also checks [uniqueness](analysis/src/TopDynamics.antt#L64).

RK4 still advances all three coordinates. [The audit](analysis/src/TopCheck.antt#L160)
checks that each triple is finite and that its first and third entries
agree. On each step it fits [two quintic polynomials](analysis/src/TopCheck.antt#L29)
$P,Q$ through the rounded endpoints, using local time $u$ from 0 to 1.
Matching powers in the equations supplies the higher coefficients. The
linear terms make the curves land exactly on the next sample.

The [residual check](analysis/src/Quintic.antt#L119) bounds the magnitude
of each residual by the sum of the absolute values of its coefficients.

$$
R_x=P'+hPQ,\qquad R_y=Q'-hP^2.
$$

Let $a=x-P$, $b=y-Q$ and $E=a^2+b^2$. The
[error identity](analysis/src/TopEnergy.antt#L44) in local time is

$$
E'/2=h(-Qa^2+Pab)-aR_x-bR_y.
$$

Each segment supplies rational bounds $E'\le kE+S$ with $0\le k\le 1/2$.
The [same comparison argument](analysis/src/Energy.antt#L63) used for
Lorenz gives $(1-k)E(u)\le E(0)+S$. The checker tests the
[proposed squared-error bounds](analysis/src/TopCheck.antt#L50) directly.
On each step it verifies $B_n+S\le(1-k)B_{n+1}$ and $B_{n+1}\le 2^{-54}$.
[Induction](analysis/src/TopCertificate.antt#L110) then bounds the error throughout
the run.

### Timing the reversal

The [certified signs](analysis/src/TopEvent.antt#L67) bracket the reversal
between $70/64$ and $71/64$. Since $y'=x^2$, the middle coordinate is
nondecreasing. Its initial value and the certified final sample give
$|y|\le 4/5$, so $y'=1-y^2\ge 1/4$. There is exactly one zero on $[0,2]$.

To [narrow the bracket](analysis/src/TopEvent.antt#L103), use the identity

$$
\frac{d}{dt}\left(y+\frac{y^3}{3}\right)=1-y^4.
$$

From the negative sample at $70/64$ to the zero, $|y|\le 1/200$.
The derivative above lies between $1-(1/200)^4$ and 1. This gives
[the interval](analysis/src/TopEvent.antt#L130) $[1.09861228,1.09861230]$
without another RK4 step. [`reversal_window()`](lab/src/top.rt#L67)
returns the two precomputed numerators and their common denominator.

### Closed-form cross-check

Only now do we use the explicit solution. For $v=e^t$ and $D=9+v^2$,

$$
x(t)=z(t)=\frac{6v}{D},\qquad y(t)=\frac{v^2-9}{D}.
$$

[`EulerTop.witness`](analysis/src/EulerTop.antt#L86) verifies that this
curve solves the same initial value problem.
[The cross-check](analysis/src/EulerTop.antt#L110) identifies the certified
zero with $\log 3$. [`trace_time`](analysis/src/EulerTop.antt#L117) proves the same identity for the tighter window. The test suite also checks the reversal proof with
the closed-form module emptied.

## Oscillator and populations

[`Verlet.reversible`](analysis/src/Verlet.antt) proves that a step of
size −h undoes a step of size h in exact arithmetic for any positional
acceleration. For the unit oscillator, the update preserves phase area
and the quadratic form `(1 − h²/4) q² + v²` for every iterate.
[`Oscillator.trajectory`](analysis/src/Oscillator.antt) compares the real
orbit from `(1,0)` to `(cos t, −sin t)` in sum distance for `0 ≤ h ≤ 1`.

At `h = 1/64`, [`RoundedVerlet.certified`](analysis/src/RoundedVerlet.antt)
proves that both coordinates stay finite, the modified form drifts by
at most 2⁻²⁶ and the relative energy error is at most 1/16,000 for
all steps through 2²⁰. [`PhaseError.shifted`](analysis/src/PhaseError.antt)
compares the same stored coordinates with a nearby orbit advancing
by `θ = h + h³/24 + 3h⁵/640` per step. The proof uses
[trigonometric bounds](analysis/src/TrigBounds.antt) and conservation of
the quadratic form to limit the amplification of each past discrepancy.
`upper` bounds the Euclidean error at the physical time by 0.167 at
every step. `final` also proves a lower bound of 0.166 at `t = 16384`.
This shows why energy alone cannot establish trajectory accuracy.

For `x′ = x(1−y)`, `y′ = y(x−1)`,
[`PredatorPrey.conserved`](analysis/src/PredatorPrey.antt) differentiates
the first integral `I = xy exp(−x−y)` along an exact solution.
The binary64 RK4 experiment starts at `(2, 1/2)` with `h = 1/32`.
[`Audit`](analysis/src/Audit.antt) joins checks on adjacent segments.
[`PopulationCheck`](analysis/src/PopulationCheck.antt) uses rational
polynomials and five squarings to enclose the exponential.
[`PopulationInvariant.certified`](analysis/src/PopulationInvariant.antt)
proves positivity, finiteness and relative drift of I at most 2⁻²⁴ for
all 289 grid points through time 9. The distance from the true populations
at a given time remains an open question.

## Backward Euler

[`Implicit`](analysis/src/Implicit.antt) distinguishes the iteration
`z₀ = y, zₘ₊₁ = y + h f(zₘ)` from the exact root z of the implicit equation.

- Given a fixed point and contraction factor `r = h L < 1`,
  `picard_error` bounds the root error by `r^m dist(y,z)`.
  `residual_error` bounds it by the fixed-point residual divided by
  `1 − r`. `picard_rounded` adds `ρ (1 − r^m)/(1 − r)` if every
  correction has error at most ρ.
- For a nonincreasing scalar field, the inverse of `z ↦ z − h f(z)`
  is nonexpansive wherever defined for any nonnegative h. With equal
  initial values, computed residuals ≤ ρ and reference residuals ≤
  `C h²`, `bound` gives error ≤ `n (C h² + ρ)`.
- [`RoundedPicard`](analysis/src/RoundedPicard.antt) checks one
  backward Euler step for `y′ = y` from 1 at `h = 1/128`. All iterates
  are finite and within `h^m/127 + 2⁻⁴⁹` of 128/127. From the seventh
  correction onward the bits remain unchanged, yet the exact equation
  residual is 2⁻⁵⁶.
- For `y′ = −λ y` with `z = λ h ≥ 0`, a direct solve uses the factor
  `r = 1/(1+z)`. From 1, `decay_error` gives
  `0 ≤ r^n − exp(−n z) ≤ (1 − r^n) z`.
  [`RoundedDecay`](analysis/src/RoundedDecay.antt) proves that binary64
  division by 10 has accumulated error ≤ `2⁻⁴⁵ (0.101)^n + 2⁻¹⁰⁷⁴`
  against `(1/10)^n` for all n, including the transition to zero.
  [`DecaySolution.at_eighth`](analysis/src/DecaySolution.antt) compares
  directly with `exp(−144)` for `λ = 1152` at `t = 1/8`, giving absolute
  error ≤ 2⁻⁵². At this scale an absolute bound says little about
  relative accuracy.

## Integer motion

The [integer example](motion/src/main.rt) uses the [scaled midpoint model](analysis/src/Motion.antt)
for `x′ = v, v′ = a, a′ = j`. With d ticks per second it stores
`X = 24 d³ x`, `V = 4 d² v`, `A = 2 d a`. The half increment in tick
units is `(3 V, A, j)`. For constant nonnegative jerk j,
[`initial_value` and `satisfies_ode`](motion/specs/Lib.antt) check the reference cubics.
`loop_step` relates the optimized arithmetic to midpoint.
`global_error` proves that velocity and acceleration are exact after k
steps while position is short by `4 k j` stored units, or `j t h²/6`
in physical units. From rest with jerk 6, four steps give 15/16 at
one second. [The loop invariant](motion/proofs/Invariants.antt) carries
both this identity and word-size bounds.

`accumulated_error` also holds for any field and any reference sequence
on this grid. If Pᵢ is the result of restarting at reference point i
and stepping to the final time, then the total error is at most the
sum of the distances between consecutive Pᵢ. `no_uniform_bound` shows
why the step size alone is insufficient. For any proposed bound B and
any positive d, jerk `6 d² (B+1)` gives error `B+1` at one second in
the unbounded natural-number model.

## Tests of external solvers

An [oracle](oracle/README.md) tests a file from any solver.
The mathematical object is a polynomial IVP with rational initial
data and a positive rational step $h$. Each output column names a
coordinate. Rows include both $t=0$ and $t=Nh$.

### Existence and uniqueness

[Series](oracle/theory/src/Series.antt) constructs a polynomial $P$
of any degree on $[0,1]$ with the proposed rational endpoints.
[Segment](oracle/theory/src/Segment.antt) checks it in local time.
If $a$ bounds the error at the left endpoint and $b$ is the proposed
new radius, each coordinate must satisfy

$$
0\le b\le 1/2,\qquad
k_i\le 1/2,\qquad
a+k_i b+\left\|h f_i(P)-P_i'\right\|_{1,\mathrm{coeff}}\le b.
$$

Here $k_i$ bounds the Lipschitz constant of $h f_i$ in the maximum
norm on a box containing the whole tube. The last norm sums absolute
coefficients of the **full** residual polynomial. A Picard iteration
constructs a path in that tube. [Compile.issue](oracle/theory/src/Compile.antt)
joins the pieces, proves uniqueness in [Flow.IVP](analysis/src/Flow.antt)
and connects every ordered output cell to its true value. Neither a
closed form nor a trajectory under test is an input to this theorem.

### Testing a tolerance

[Window.prove](oracle/theory/src/Window.antt) proves that a finite
binary64 value $x$ is inside the two stored keys precisely when
$\lvert x-y\rvert\le a+r\lvert y\rvert$ for the exact value $y$.
The checker proves acceptance at the inner boundaries and strict
rejection at the neighbours. [Order](oracle/theory/src/Order.antt)
handles the sign bit, signed zeros and subnormals. [Feasibility](oracle/theory/src/Feasibility.antt)
either supplies a valid word at every position or proves the first
position where none exists. [Verdict](oracle/theory/src/Verdict.antt)
combines the cells with the verified scan's prefix and length checks.

### Measuring error

For exact samples $y_i$, finite candidate values $x_i$ and tick sizes
$\tau_i$, write

$$
E(x)=\max_i \frac{\lvert x_i-y_i\rvert}{\tau_i},\qquad
C(x)=\min(2^{64},\lceil E(x)\rceil).
$$

[Spacing.units](oracle/theory/src/Spacing.antt) proves either
$\tau_i=2^{-80}$ or $\tau_i=\operatorname{ulp}(y_i)/8192$.
The latter uses the binade of the **true** value, with constant
subnormal spacing at the bottom. In both cases the proof checks the
units separately from the numerical enclosure.

[Target](oracle/theory/src/Target.antt) proves the floor and ceiling
of the target in biased tick units. For a candidate, [Point](oracle/theory/src/Point.antt)
computes the corresponding bracket from the word. Subtracting these
brackets can overestimate a ceiled difference when both operands are
fractional. [Ticks.failure](oracle/theory/src/Ticks.antt) rules out this
ambiguity for every supported budget. When both are fractional, their
separation already exceeds that budget. [Price.decide](oracle/theory/src/Price.antt)
handles one word, including nonfinite and very large values.

[Meter.verified](oracle/theory/src/Meter.antt) proves that for every
$0\le m<2^{64}$ the returned score is at most $m$ exactly when the
file has the right size, all words are finite and $E(x)\le m$.
One witness violates every smaller supported budget. This is a
statement about the quantized maximum. Other samples can lie in the
same tick interval.

### How much information does a test need?

These are sharp worst-case widths for a fixed-size code per independent
scalar. The decoder sees a finite binary64 candidate, the code and, for
a meter, an unsigned 64-bit budget. Only the second row lets it see
the nearest binary64 reference as well. The metric, budget grid and
maximum are fixed in advance. No separate scale or equation is supplied.

| Metric | Minimum width | Queries needed for the lower bound |
| --- | ---: | --- |
| One ULP | 65 bits | Only the one-ULP test |
| One ULP, keeping a supplied nearest double | 2 extra bits | Only the one-ULP test |
| Integer ULPs through $K$ | 65 or 66 bits | All integers from 0 to $K$ |
| Multiples of $2^{-p}$ ULP | $65+p$ bits | Multiples from 0 to 1 ULP, inclusive |
| Local spacing | 78 bits | Ticks 0 through 8,192, inclusive |
| Absolute | 116 bits | Budgets no larger than $2^{61}$ ticks |

The meter upper bounds cover **every** supported budget. These lower
bounds allow all supported targets, including exactly representable
values. They say nothing about compression that exploits a particular
equation or relationships between samples. The distinguishing targets
can all occur as rational initial data for $z'=0$.

#### One ULP

For $\lvert y\rvert\lt 2^{1024}$, which finite words $x$ satisfy
$\lvert x-y\rvert\le\mathrm{ulp}(y)$? Merge the two zeros. Number
the nonnegative binary64 values from zero to $J=2047\cdot 2^{52}-1$
by their magnitude bits. For $y>0$ the possibilities are

* $J$ adjacent pairs, one per gap,
* $J-1$ triples of consecutive values,
* 2,045 sets of four, one at each power where the spacing doubles,
* the largest finite value alone when the target lies beyond it.

For example, at 1 the test accepts two predecessors, 1 itself and one
successor. At the midpoint between 1 and its successor it accepts
only one predecessor, 1 and the successor. This realizes the triple
centered on 1. Negative targets give the reflected sets. Zero accepts
zero and both smallest nonzero magnitudes. This gives

$$
2(2J+2045)+1=2^{65}-2^{54}+4087
$$

distinct tests. [OneUlp](oracle/theory/src/OneUlp.antt) constructs a
target for each, proves that equal tests have equal class numbers and
derives the 65-bit lower bound. For ordinary pairs and triples the
reader checks $\lvert 2m-r\rvert\le 2$ for the candidate magnitude
index $m$ and the stored rank $r$. It checks the sign separately,
allowing either sign for a zero target or candidate. Higher ranks
handle the singletons and four-value cases.

[OneBytes](oracle/theory/src/OneBytes.antt) proves that reading the
packed table recovers the ranks and signs. The first $8n$ bytes are
little-endian ranks, followed by $\lceil n/8\rceil$ sign bytes, low bit
first. [OneCheck.specialize](oracle/theory/src/OneCheck.antt) connects
the IVP proof to the [reader contract](oracle/one/specs/Lib.antt).
For any input bytes, it gives a pass exactly when the length is right
and every scalar is finite and within one ULP. On a correctly sized
failing file, it identifies the first violation and proves every
earlier scalar passed.

#### Keeping a nearest double

[Supplement.sufficient](oracle/theory/src/Supplement.antt) recovers the
same test using a supplied nearest finite word and one of four symbols.
Usually the rank is twice the reference magnitude index or differs by
one. A fourth symbol handles spacing changes and a tie with the next
word. A zero reference has separate symbols for small targets on
either side.

One bit fails even without ties. Each of $3/2$ and $3/2\pm 2^{-54}$
rounds to $3/2$, yet each has a different one-ULP test. If either
nearest word is allowed at a tie, all four symbols can be necessary.
With $u=2^{-52}$ the targets $1+ju/4$ for $j=2,3,4,5$ all admit
$1+u$ as a nearest word. Their tests are distinct. At $j=2$ ties to
even would choose 1. See `Supplement.storage` and `Supplement.symbols`.

#### Local spacing

[LocalStorage.determine](oracle/theory/src/LocalStorage.antt) says
something stronger. Take any two supported real targets with their
own local scales. Suppose the tests agree on **every finite binary64
input** at all 8,193 budgets from zero through one ULP. They must then
agree at every larger supported budget. A single input does not give
this information.

For $\lvert y\rvert\lt 2^{1024}$, take a tick $\tau$ equal to the
binary64 spacing at $y$ divided by 8,192. There are
$D=2^{64}-2^{53}-1$ distinct finite values after excluding nonfinite
words and merging the zeros. Here is how to count the different tests.

* A target equal to one of these values is identifiable at budget zero.
* Inside a gap $(l,u)$ between consecutive values, both endpoints pass
  at one ULP. Different gaps can be distinguished at that budget.
  The farther endpoint of the wider gap is more than one local spacing
  from any point inside the other gap. Either gap works for equal widths.
  Within a gap put $d=(y-l)/\tau$. The least passing budgets for $l$ and
  $u$ are $\lceil d\rceil$ and $8192-\lfloor d\rfloor$. They distinguish
  8,191 whole ticks and 8,192 open intervals. The two integers determine
  the target's tick brackets, which suffice for all budgets.
* Just beyond the largest finite magnitude, only the finite endpoint on
  that side passes at one ULP. The least passing budget there determines
  all the answers. Every candidate in that signed binade is an integer
  number of ticks from the endpoint. All other candidates are beyond
  the budget range. This gives another 8,192 classes at each end.

In total, `LocalStorage.count_states` and `LocalStorage.required_codes`
give exactly

$$
D+(D-1)\cdot 16383+16384=16384D+1
$$

sets of answers. `LocalStorage.complete` exhibits a representative of
each class. `LocalStorage.classify` proves that agreement through one
ULP is equivalent to sharing a class. `LocalStorage.decode_class`
recovers every supported decision from the class number. The count
lies strictly between $2^{77}$ and $2^{78}$.

The [packing utility](oracle/compact.py) also preserves the original
entry in the two outer regions where different entries can agree on
every test. Write $p$ for the scale exponent, $\tau=2^{p-1087}$ and
$a=\lfloor y/\tau\rfloor+\lceil y/\tau\rceil$. For $S=2^{66}$
the magnitude of $a$ is below $2S$ and, when $p>0$, at least $S$.
Store its sign and $i=pS+\lvert a\rvert$ in 78 bits.
The exponent is $\max(0,\lfloor i/S\rfloor-1)$, so both $p$ and $a$
can be recovered. `LocalStorage.roundtrip` and `LocalStorage.sufficient`
prove that expansion restores the original entry and its decisions.

#### Choosing the budget grid

The [compact tests](oracle/README.md#choose-the-ulp-budgets) answer
queries of the form $\lvert x-y\rvert\le bU$, where $U$ is the spacing
at the true target $y$ and $0\le b\lt 2^{51}$. Two targets share a
class if all finite candidates give the same answer at every permitted
budget. Each class needs a distinct code.

Why do half ULPs matter? For a candidate to pass even the largest test,
it must be an integer multiple of $U/2$. This holds throughout the
subnormal and lowest normal range because all doubles are multiples of
the smallest spacing. In higher ranges $\lvert y\rvert\ge 2^{52}U$, so
a passing candidate has magnitude above $2^{51}U$. Its spacing is at
least $U/2$.

**Fractional budgets.** Choose $1\le p\le13$ and put $q=2^p$.
Every potential passing candidate is on the $U/q$ grid. In a gap
between successive finite values, the two endpoint probes from the
local-spacing proof now distinguish $2q-1$ classes. The two tails
contribute $q$ each, giving

$$
D+(D-1)(2q-1)+2q=2qD+1.
$$

[Resolution.determine](oracle/theory/src/Resolution.antt) proves that
answers through one ULP on this grid determine the answers at **all**
larger multiples in range. `Resolution.optimal` gives the exact width
$65+p$. At $p=13$ this recovers the full local-spacing result.

**Integer budgets.** Choose $1\le K\lt 2^{51}$ and allow $0,1,\ldots,K$.
Budget zero distinguishes the $D$ exact targets. The $D-1$ open gaps
and two outer tails give another $D+1$ classes before any splits.
An integer budget can cut a gap in two when the candidate lies on the
finer lattice just below a power of two.

For example, let $a$ be a positive power where the spacing doubles to
$U$. In the gap from $a+mU$ to $a+(m+1)U$, the predecessor $a-U/2$
passes at budget $m+1$ up to and including the midpoint. No smaller
integer budget cuts this gap. Precisely the first $K$ gaps above each
such power split, and likewise on the negative side. There are 2,045
spacing increases per sign. [WholeUlps.count_states](oracle/theory/src/WholeUlps.antt)
therefore gives

$$
2D+1+4090K=2^{65}-2^{54}-1+4090K.
$$

This fits in 65 bits up to $K=4{,}404{,}498{,}413{,}076$. Larger
supported maxima require 66. Even when the width stays the same, each
additional integer budget distinguishes new targets. For $u=2^{-52}$,
$1+(K+1/4)u$ and $1+(K+3/4)u$ agree through $K$ but differ for
$x=1-u/2$ at $K+1$ whenever that budget is supported (`WholeUlps.strict`).
Dropping zero from the pair of budgets 0 and 1 merges just two classes,
one at each largest finite magnitude, recovering the one-ULP count.

[Projection.specialize](oracle/theory/src/Projection.antt) lets us
replace each entry by a representative of its class and run the existing
meter. At every permitted budget the answer is exact for the original
solution. The returned sample refutes every smaller permitted budget.
The representative's fine score can change. The compiler checks
the expanded entries against the projection when building or auditing.

#### Would extra precision work?

Consider [rounding to odd](https://doi.org/10.1109/TC.2007.70819).
Keep exact values. Otherwise choose the odd significand among the
two bracketing values. With one extra fraction bit this leaves the
original doubles fixed and sends every open gap to its midpoint.

For integer budgets 0 through $K$, [WholeUlps.one_guard](oracle/theory/src/WholeUlps.antt)
gives a necessary and sufficient condition for that replacement to
preserve every test. In the first $K$ gaps above each spacing increase,
the magnitude must stay out of the open half farther from zero.
Elsewhere the replacement works. `two_guards` proves that two extra
bits always work in the supported range. The second bit lets the
midpoint remain exact and keeps values on either side separate.

There is a limit even if we allow a custom decoder for a conventional
round-to-odd reference. At $u=2^{-52}$ the targets $1+u/4$ and
$1+3u/4$ give the same 54-bit significand. For $x=1-u/2$, one error
is $3u/4$ and the other is $5u/4$. The one-ULP answers differ.
See `WholeUlps.collision` and the [Radau example](oracle/study/README.md#a-test-at-a-spacing-change).

#### Absolute error

Here is what the [proof](oracle/theory/src/Storage.antt) counts.
Write $Y=2^{80}y$ for a real target measured in absolute ticks.
The supported domain has $\lvert Y\rvert\le 2^{114}$ and excludes
nonintegral values for $\lvert Y\rvert\lt 2^{65}$. The theorem
`Storage.classify` says that two admissible targets give identical
answers for all candidates and budgets **if and only if** their
entries agree. Each whole tick forms one class. Each allowed open
interval between consecutive ticks forms another. This gives exactly

$$
(2^{115}+1)+(2^{115}-2^{66})=2^{116}-2^{66}+1
$$

distinct sets of answers. `Storage.compact` ranks the classes in
order. `Storage.roundtrip` and `Storage.sufficient` prove recovery
of the original entry and preservation of the test.

To see why the classes cannot be combined, take a representative
on each whole tick and at the midpoint of each allowed interval.
These are rational initial values even for the constant ODE $z'=0$.
Use the multiples of $2^{-19}$ immediately below and above each
representative, using the point itself when it lies on this grid.
Both probes are exactly representable. For each probe choose the
smallest passing budget, which is at most $2^{61}$ ticks.

A second representative with the same code must pass both probes.
For a whole-tick target this forces equality. For a midpoint it
leaves at most half a tick of uncertainty on either side. Any
remaining distinct representative is on a whole tick. Its own
probes then force equality, a contradiction. `Storage.represent`
checks the binary64 words, `Storage.required_codes` proves the count
and `Storage.storage` gives the width bound.

The meter uses two 64-bit words per sample. That layout
also carries a scale for local-spacing tests and supports direct
indexing. A separate [packing utility](oracle/README.md#store-a-meter-table)
implements the two shorter encodings for transport.

### What can a reference file guarantee?

[Minimum.prove](oracle/theory/src/Minimum.antt) bounds every binary64
file from below. A gap between adjacent words at a single cell suffices.
At a finite endpoint a one-sided check suffices. The example file attains that score when it is in range. This property
allows errors smaller than the maximum in other cells.
[Rounding.prove](oracle/theory/src/Rounding.antt) optionally proves the
stronger statement that every reference word is a nearest finite double,
with either choice allowed at an exact tie.

[Proxy.exact](oracle/theory/src/Proxy.antt) concerns a test using a
reference file $r$ with the **same tick sizes**. If $r$ is accurate
within $m$ ticks, every passing result at budget $k$ passes the other
test at $k+m$. This works in both directions. Conversely, try $r$
itself as the candidate at $k=0$. Any such margin must cover its
true error. So the minimum certified score is also the least uniform
margin attainable by any binary64 reference, when it is in range.

[HalfUlp.prove](oracle/theory/src/HalfUlp.antt) gives a sharper answer
at multiples of half an ULP. Suppose **each** reference error is
strictly below half a local spacing and both tests use the exact
solution's scale. Write $C$ for the true score, $R$ for the reference
score and $k$ for a supported multiple of 4,096 ticks. Then

$$
R < k \quad\Longrightarrow\quad C\le k \quad\Longrightarrow\quad R\le k .
$$

Only $R=k$ can be ambiguous, and then the reference may pass a file
that should fail. A reference score above $k$ proves failure. The
proof uses the fact that nearby binary64 candidates lie on a lattice
of half-ULP multiples. `HalfUlp.condition` checks the strict assumption
even if rounding the error up to whole ticks gives 4,096.

[Receipt.prove](oracle/theory/src/Receipt.antt) checks a concrete list
of words. It establishes the byte scanner's postcondition, the true
score $C$ and the score $R$ measured against a nearest reference.
Within the supported budgets, $R\le k<C$ gives a false pass and
$C\le k<R$ gives a false failure. This theorem concerns the encoded
words. It does not identify their producer or promise a bound between
grid points. See [the study](oracle/study/README.md) for replays.
