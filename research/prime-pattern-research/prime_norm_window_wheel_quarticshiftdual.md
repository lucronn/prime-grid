# Does the joint bound transfer to the 633 signed quartics?

## Protocol · December 20, 2026

Freeze the eight releases and both sign classes of
the [new 26-bin schedule](prime_norm_window_wheel_quarticdual.md).
Extend the [common-translation test](prime_norm_window_wheel_quarticshift.md)
with the same \(W_0\) and moving periods to all 633
rows after the actual base-selection rule on the added
316. Verify the 9,306,635 eligible TF17 and 8,790,679
eligible TF18 totals. Check all eight prefixes in
their own streams and the whole strip. Require mean
at least .90 of \(17/18\) of the starting population
and variance at most 100 times the mean. Keep upward
and downward errors separate in the joint-to-marginal
comparison. Retain a positive coincidence effect for
further study only if its upper bound reaches 1% on
one row. This is a holdout of the added sign rows for
the coincidence calculation. The historical sieve
counts are already known.

Repeat the packed strike calculation by the scalar
method on every trial prime sharing an outside
coordinate. Recheck the original 17,354 compatible
progression pairs, none coincident. For all collisions
test the CRT condition independently by directly
solving two congruences, and give counterexamples
if the new comparison has a different sign.
Check the complete witness gate by its own periodic
square table and explicit evaluation of the residue.
Include the smallest three primes in the physical
sieve by the analytic exclusion of two and three
and the ordinary test at five.

Verify the hypotheses of the [finite product ceiling](prime_norm_window_wheel_quarticwheelcap.md)
with exact discriminants on all added multipliers
and a short independent odd-power elimination. Test
that the witness predicates are constant on each
exponent class modulo \(W_0\). If these steps pass,
combine the TF18 joint comparison with the later
individual marginals on a fixed shift, and specify
which dependence still requires a model. Reprice
only if a better conditional yield is justified.

Target 12 CPU seconds on one low-priority M4 thread,
including the new field widths. No GPU, cloud or new
candidate labels.

## Joint result on the added rows

The additional signs contributed **17,210** compatible
pairs of progressions on shared outside coordinates.
None of them coincided. Combined with the original
17,354 this gives 34,564 compatible pairs and zero
simultaneous strikes among those pairs. The count
includes every phase regardless of witness or width.
It concerns pairs on the same residual coordinate of
a single label. Many pairs on different coordinates
can and do strike together.

Each moving prime has a prime residual period. There
are 166 shared coordinates and 362 primes in their
groups. For all of them, and at additional fixed
intervals for 404 primes overall, a scalar progression
scan matched the byte filter on every listed hit.
The [shared driver](prime_norm_window_wheel_quarticshift.c)
re-evaluated the base eligibility by a table of
squares at the small primes and checked its inputs
against powers of positive two with the changing
cubic sign. The [comparison](prime_norm_window_wheel_quarticshift.py)
also constructed a common solution by modular inversion
for every pair, testing the resulting residue in the
second period. This agreed in each case with the
gcd criterion.

By the [joint group argument](prime_norm_window_wheel_quarticshift.md)
the exact conditional TF18 survival is at most the
product over the individual primes at **every** fixed
phase. When nonzero it is at least .9996348 times
that product. The largest downward log bound was
.00036525554 rounded up, at \(v=-32,s=1\), even
exponent. The upper gain is zero. The sign and the
1% rejection test both transferred to the additional
rows.

### Conditional mean and variance

The tabulated mean is a lower bound over one shared
translation. The observed origin is one point in
the distribution and may fall on either side of that
lower bound for the mean. The last column rounds up
the [Efron–Stein certificate](prime_norm_window_wheel_quarticshift.md).

| Bins in stream | Eligible TF17 | After fixed hits | Actual TF18 | Mean floor | Upper variance/mean |
|---|---:|---:|---:|---:|---:|
| 1 | 372,509 | 355,574 | 351,844 | 351,736 | .329 |
| 2 | 372,423 | 355,366 | 351,620 | 351,531 | .328 |
| 3–4 | 736,539 | 703,310 | 695,781 | 695,720 | .543 |
| 3–7 | 1,834,693 | 1,751,896 | 1,733,132 | 1,732,992 | 1.133 |
| 3–11 | 3,282,747 | 3,134,593 | 3,101,157 | 3,100,769 | 1.879 |
| 3–18 | 5,777,212 | 5,516,048 | 5,457,038 | 5,456,527 | 3.132 |
| 19–23 | 1,749,630 | 1,670,829 | 1,652,745 | 1,652,802 | 1.083 |
| 19–26 | 2,784,491 | 2,658,922 | 2,630,177 | 2,630,235 | 1.617 |
| All | 9,306,635 | 8,885,910 | 8,790,679 | 8,790,032 | 4.900 |

Every relative mean bound exceeds .99942 times
\(17/18\) of TF17. Applying the independent coordinate
Bernstein calculation to the eight prefixes and the
combined population gives a union bound below
\(6.03\cdot10^{-11}\) for falling below .99 times
that reference anywhere. At .995 the bound is .001114.
These statements are unconditional for the specified
translation experiment. They neither need GRH nor
assume that trials on different primes have independent
phases. They apply only to the measured TF18 band.

### Why the higher-prime argument extends

The prime-researcher agent supplied the following
short uniform check for the larger grid. Reflection
changes the sign, so set \(s=1\) in the field
calculation. The 474 values of \(v\) exclude
\(-3,-2,-1,0,2\). Linear factors would require
\(v=-1,-3\). Two monic quadratic factors have the
same constant \(\pm1\), so their linear terms would
sum to the cubic coefficient, contradicting the
zero linear coefficient of the quartic. The partition
resolvent \((Z^2-4)(Z-v)-1\) has no integer root,
since that would give \(Z^2=3\) or 5. The transitive
Galois group has order divisible by both three and
four. The [determinant check](prime_norm_window_wheel_quarticshiftdual.py)
found all discriminants nonsquare between 257 and
52,252,200,257. Thus the group is \(S_4\).
The reductions at two are squarefree. The
[signed-square calculation](prime_norm_window_wheel_quarticeven.md)
only needs the unit constant and the zero linear
coefficient, and forces \(v=\pm2\) for either sign.

For odd prime \(p\), a hypothetical \(p\)-th root
\(\beta\) of the reciprocal root would generate the
quartic field and have norm one. Write its polynomial
as \(Z^4-qZ^3+bZ^2-cZ+1\). All conjugates and their
inverses have modulus below \(16^{1/p}\), by the
triangle bounds on the original and reciprocal
quartics. For \(T_k=\operatorname{Tr}(\beta^k)\),
\(T'_k=\operatorname{Tr}(\beta^{-k})\) the equations
are \(T_p=0,T'_p=-1\). Reduction modulo \(p\) gives
\(q=0,c=-1\bmod p\).

* At three, \(T_3=q^3-3qb+3c=0\) would force
  \(3\mid c\). At five both \(|q|,|c|<7\) and
  \(T_5=q^5-5q^3b+5qb^2+5q^2c-5bc-5q\) forces
  \(5\mid b\) modulo 25. With \(q=0\) we get
  \(b=0\) and \(c^5-5c=-1\), which has no integer
  solution. With \(q=\pm5\), the second trace gives
  \(|25-2b|<13\), leaving 10 and 15. These force
  \(c=\operatorname{sgn}(q)26/3\) and
  \(13\operatorname{sgn}(q)\) respectively.
* For \(p\ge7\), \(q=0\) by the first trace bound,
  \(|3c|<4\cdot16^{3/7}<15\) gives \(c=-1\),
  and \(|b|<5\). At seven \(T_7=7(1-b^2)\),
  and both possible signs of \(b\) give \(T'_7=-8\).
  At 11 and 13, \(|b|<4\). For \(b=-3,\ldots,3\)
  multiplication in the monic quotient gives traces
  \((-638,-77,0,-11,22,-33,-572)\) and
  \((-2093,-169,-13,13,-13,-13,1651)\). The only
  zero has \(b=-1\), giving the rational root −1.
* For \(p\ge17\), \(|b|<3\). For \(b=-2,0,1,2\)
  take \(k=5,128,14,5\) respectively. The traces
  are \(-10,-4709962604,-44,10\). All violate
  \(|T_k|^{17}<4^{17}16^k\). The same rational root
  excludes \(b=-1\).

These quotient calculations independently confirm the
[earlier finite elimination](prime_norm_window_wheel_quarticwitness.py).
The [metabelian descent](prime_norm_window_wheel_quarticorbit.md)
therefore applies to all 633 rows. The lcm of \(b-1\)
for witness primes from 5 to 61 is 480,720,240 and
divides \(W_0\). Every witness decision is fixed at
a given exponent phase. At five each row has some
nonresidue input among the four powers of \(-2\).
This does not rule out a miss at a particular exponent.
The 713 added TF17 candidates without a selected
witness across the 53 bins remain unclassified.

### What the joint calculation can replace

For \(W=\operatorname{lcm}(W_0,U)\), a group with
residual prime \(\ell\) becomes deterministic if
\(\ell\mid W/W_0\). Otherwise multiplication by
\(W/W_0\) just permutes its residues. Hence the
no-coincidence bound also applies at each refined
phase. At a fixed phase replace all the marginal
factors from TF17 through TF18 by their **exact joint
survival**. Multiply by the remaining single-prime
fractions beyond TF18. The ratio to the ordinary
denominator can only decrease, so the
[pointwise 1,085,000 bound](prime_norm_window_wheel_quarticwheelcap.md)
holds for this revised product under the same
Dedekind zeta GRH for the additional fields and
\(U\le2^{64}\). The result survives averaging the
whole expression over arbitrary selected phases
and rows. The physical log endpoints are within
the original interval.

Using this revised ratio as the multiplier of the
TF17 prime rate still needs a model for dependence
with and among the higher primes and transfer to
the actual finite interval. Subject to that model
the three-attempt union ceiling remains .29669325.
The [eight releases](prime_norm_window_wheel_quarticdual.md)
remain at .500083251 in 304,639.45 modeled years
with 2,181,282 slots, 725,134,745,200,166 primary
squares, 261,759.06 concurrent M4 years, per-slot
builds and corrections, the independent wider proof
and reserve. The additional 1.108% schedule saving
was already in that comparison. No extra discovery
credit follows from these TF18 bounds.

### Reproduction and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticshiftdual.py
~~~

The run used 7.66 M4 CPU and 7.96 wall seconds,
peak RSS 89,473,024 bytes, including width generation
and 3.320 native seconds. The small tail check used
the saved summary values and was charged with the
original rows. No new GPU, cloud, prime labels or
award claim. Next determine the first obstructions
to independence beyond this band and whether they
can be bounded with small additional observations.
