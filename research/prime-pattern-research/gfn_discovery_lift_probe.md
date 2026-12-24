# Can one scalar evaluation check clustered carry errors?

## Protocol · December 23, 2026

The [folded check](gfn_discovery_lift_folded.md) treats sparse
errors and the [frequency controls](gfn_discovery_lift_modes.md)
show that errors can cluster. Test a complementary check
in a fresh field, using only words already in the carry and
one scalar tracked across steps. Allow arbitrary error
patterns from predictions, including successful passage
through any previous filters. Keep the ordinary transform
and exact carry operations reliable. Require a rigorous
bound on missed errors for a full attempt, including the
earlier independent midpoint guard.

* Work at $n=2^{21}$ in $X^n=-1$. If p is prime and
  $p=1+2nm$ choose a uniform root by raising a generator of
  order $2n$ to a uniform odd power. Draw m uniformly on
  $[2^{36},2^{42})$. Bound the bad prime and root pairs
  using a determinant over the integers and its nullity at
  each p. Require a quantitative bound without assuming
  any density of primes in the progression. Compare one
  bank with up to 52 trials against two independent banks
  with up to 256 trials each. On setup exhaustion use an
  exact path. Consider both adaptive and fixed response to
  the checks. Keep the true final verification independent.
* Use the divisibility by all ten retained moduli to reduce
  the size of the error. Test whether the first erroneous
  step suffices for a bound over an entire span with
  $2^{20}+683$ states. Require total arithmetic risk below
  $2\cdot10^{-11}$ with the raw guard included. Also test
  the larger unstructured discrepancy and a union bound
  over all states.
* Replay the identity with the current 31-bit projection,
  both arithmetic fixtures, both multipliers, both signed
  inverse conventions and the two quarter choices. Compare
  the tracked input to direct integer evaluation. Test
  incorrect scalar state, signed wrap, wrong field, dense
  errors and the known weight-five missed syndrome.
  Require a full-length sparse example and a full-length
  dense linear evaluation compared with an independent
  implementation. Exhaust small cases against integer
  determinants, and show where a fixed evaluation can fail.
* Measure setup attempts on 4,096 reproducible spans with
  seed 20261223028. Keep empirical sampling separate from
  the ideal random law. Price term counts, word widths,
  weights, setup, misses and exact fallback. Compare the
  cost with the room left in the quarter schedule. Use one
  low-priority M4 thread. No holdouts, new candidate labels
  or device work.

## Result

One independent evaluation catches arbitrary clusters of
wrong lift decisions with a per-span miss bound below
$1.782\cdot10^{-11}$ including the midpoint guard, under
the assumptions below. The direct implementation costs
more operations than the available saving even when a
wide product is charged as a single operation.

## Tracking the input

Use the [even cofactor](gfn_discovery_lift_lazy.md). Write
$C=dS$, $T=qU$, $Q=ST\ge5450C^2$. All identities use the
ring of integer polynomials modulo $X^n+1$. The ordinary
square $c=x^2$ and the five intact S observations give
$r=\sum P_i u_i$ with $S\mid c-r$ coefficientwise. The
correct lift and proposed lift are

$$
D=dr+X(c-r)/S,\qquad D'=\sum_{i=1}^6 V_i v'_i+TL.
$$

Here the six words include the corrected q word and L is
the signed level. Check the discrepancy

$$
E=SD'-(C-X)r-Xx^2=S(D'-D).
$$

At a sampled root z modulo p, keep $x(z)$ across accepted
steps. Compute $r(z),D'(z),h(z)$ from thirteen dot products
of the signed columns with the same powers of z. Check
$E(z)=0$, then set

$$
x_{\rm next}(z)=aD'(z)+(z-C)h(z).
$$

Initialize from the actual input digits on entry and every
redraw or restore. The observation fields, arithmetic check,
carry rule and output emission must be reliable. Changing
only h passes this check immediately and changes the next
scalar. The replay includes this control. The test covers
wrong D decisions in a discovery run. Keep the independent
deterministic primality verification.

## Bounding the discrepancy

The five intact T fields imply $U\mid D'-D$ regardless of
what the q prediction and the signed level do, as long as
their contributions are multiples of U. Test
$e=E/(SU)$ indirectly, since SU is invertible modulo p.
Require $|D'_i|\le26T$, $|r_i|\le65S$ and $|x_i|\le C$.
Use exact fallback for out-of-range states. For the two
tested plans the [word bounds](gfn_discovery_lift_lazy.md#signed-bounds)
give a weighted sum below $10T$, leaving 16 for the
absolute level. Each of the five terms of r is below
$13S$ by the [inverse bounds](gfn_discovery_parity_check.py).

Using $|c_i|\le nC^2$, $C/T\le 1/(5450d)$, $d\ge344$ and
$q\le1{,}103{,}626{,}241$ gives

$$
\|e\|_2 \le \sqrt n\,q
\left(26+65(C+1)/T+n/5450\right)<2^{50}.
$$

For a general nonzero E with the same range limits,
replace q by ST to get $\|E\|_2<2^{352}$. This second
bound does not require U divisibility.

## Counting bad prime and root pairs

Fix a nonzero error polynomial of degree below n with
Euclidean norm below $2^b$. Its integer multiplication
matrix has nonzero determinant because $X^n+1$ is
irreducible over the rationals for this power of two n.
Each column is a signed rotation. Hadamard's inequality
bounds the absolute determinant by $2^{bn}$.

For $p=2nm+1$ prime the ring splits into n distinct
evaluations modulo p. If the error vanishes at j roots,
the matrix has nullity j modulo p. At least j integer
invariant factors are divisible by p, so $p^j$ divides
the determinant. All sampled primes exceed $2^{58}$.
Summing j over primes therefore gives fewer than $bn/58$
bad pairs.

Each proposal draws m uniformly in $[2^{36},2^{42})$.
Use a proven prime test and try bases 2 through 33 until
$w=\mathrm{base}^m$ satisfies $w^n=-1$ modulo p. Skip a
failed proposal. A uniform odd power of w selects a
uniform root. Every pair has probability at most
$1/(n(2^{42}-2^{36}))$ in one proposal. Hence

$$
\delta_b=\frac{b}{58(2^{42}-2^{36})}
$$

bounds the probability of drawing a bad pair per proposal.
This includes the prime selection event. Conditioning on
successful setup would require a different calculation.

## One check across a span

Take the first usable pair among 52 proposals. If none
succeeds, draw two independent banks of 256 proposals each,
again using their first usable pair. Require both tests to
pass. If either bank is exhausted, take the exact path.
Freeze the input, midpoint draws and all other randomness.
The predictor and all choices on the hypothetical all-pass
path must be independent of the probes, their count and
their setup outcomes. Reveal only a decision to continue
or stop. A failure ends this attempt, with exact replay or
abandonment. A fresh randomized arithmetic retry would
require its own risk allowance.

On the all-pass path every correct lift before the first
wrong lift passes every evaluation. Thus the first wrong
lift is fixed independently of the probes. Reaching an
accepted wrong lift requires missing that specific error.
This reasoning accounts for a span of up to $2^{20}+683$
states without a multiplier for the number of steps.
A detector that feeds residuals back into its predictor
would need a new bound.

At $b=50$, $\delta_b<1.992\cdot10^{-13}$. A union bound
within each bank and independence between the two reserve
banks give the following total with the
[midpoint risk](gfn_discovery_parity_grid.md#arithmetic-and-restart-checks)
on one tape.

$$
52\delta_{50}+(256\delta_{50})^2+
7.462\cdot10^{-12}<1.782\cdot10^{-11}.
$$

For $b=352$ the primary term alone exceeds the budget.
Using two 256-proposal banks from the start, even a union
bound over a fixed list of all states gives
$(2^{20}+683)(256\delta_{352})^2+7.462\cdot10^{-12}
<7.598\cdot10^{-12}$. Both comparisons use ideal
independent draws. A fixed evaluation can miss an error
such as $X-2$ at $n=4,p=17,z=2$.

## Replay and operation cost

The [Python replay](gfn_discovery_lift_probe.py) verified
9,080 small nonzero integer determinants with 5,952 zero
evaluations and 568 cases of multiple zeros at a prime.
In 4,096 seeded setups it made 98,471 proposals. Of these
spans 3,733 used one evaluation, 363 used two, and none
exhausted the reserve. Seven prime proposals failed the
short generator search. The seed reproduces the pilot
only.

The [column kernel](gfn_discovery_lift_probe.cpp) keeps
exact signed 128-bit sums, each below $2^{116}$ in
absolute value. All 52 full-length column checks agreed
with a separate repeated-tile geometric sum, including
a perturbation of the last word. On short linked rings
192 scalar updates agreed with integer evaluation and
384 planted dense faults were detected.

All 16 full-length checks detected sparse weight-five
errors invisible to their respective folded tests. The
two plans, two fields, original and sibling roots, and
two probes account for those 16 checks. An odd exponent
substitution carries the original zero to the sibling
root with signed wrapping. Across 96 short updates the
provisional q feedback preserved the retained quarter
and changed the sibling square every time. Combining
the [sibling check](gfn_discovery_lift_folded.md) with
the even cofactor requires corrected q feedback or an
equivalent correction at the sibling.

The direct check uses 13 signed 32 by unsigned 64 bit
products per coefficient per probe before accumulation
and reduction. Splitting each weight into two 32-bit
halves gives 26 partial products. The pilot averaged
$4459/4096$ probes per span. Even charging one operation
per wide product at just one probe exceeds the 9.03125
operations left by the optimistic 109-operation schedule.
Precomputing powers adds 16 MiB per root. Generation,
initialization, global reductions, synchronization and
fallback are additional. Retire this per-step schedule.
A check shared across many steps would need its own
error proof and full cost comparison.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_lift_probe.py
~~~

One low-priority M4 thread used 2.09 CPU seconds, 2.32
elapsed seconds and 188,989,440 peak resident bytes in
the final run. Pilot runs were additional. No accelerator
work, new prime labels or timing credit.
