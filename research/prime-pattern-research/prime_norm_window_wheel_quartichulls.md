# Exact errors forced on affine classifiers of quartic signs

## Protocol · December 20, 2026

The [frozen transfer study](prime_norm_window_wheel_quartictransfer.md)
failed to establish enrichment. Work retrospectively
on those same test exponents 192–383 only. Use
one example per distinct 24-bit cell. A positive
cell contains at least one verified prime. Marking
a mixed cell positive is correct in this task.

* Allow an arbitrary real affine score of the
  raw 24 signs, a single global threshold and a
  uniform convention at equality. Allow all fitting
  labels to be known. No row identity, interactions,
  per-exponent centering, cell size or separate
  side information. This is the class-marking
  problem from the [noisy oracle](prime_norm_window_wheel_quarticalert.md).
  It differs from ranking one member per exponent.
* Try to force at least seven missed positive
  cells if there are zero false marks. This rules
  out the favorable .82717 sensitivity target
  on 36 occupied cells. More generally calculate
  necessary errors when a few false marks are
  allowed. Report actual small-sample constraints
  only, with no confidence or transfer claim.
* Seek sets of three to five positive codes whose
  centroid equals an exact convex combination of
  empty codes. Use the prime-researcher agent's
  common-coordinate restriction. Prioritize low
  common counts and small centroid length with
  deterministic ties. Use disjoint sets when
  possible and verify every proposed equality by
  exact integer arithmetic independently of the
  numerical search. A failure to find a witness
  is inconclusive. Include a corrupted-weight
  control and a check that the underlying labels
  and eligibility agree with the prior experiment.
* Use one low-priority M4 thread, targeting five
  CPU seconds. Preserve the later exponent range.
  No GPU, cloud, physical-size tests or fresh
  ranking labels.

### Strengthen the disjoint certificate

The first pass found ten disjoint intersections,
nine positive triples and one quadruple. Try to
reuse each positive group with fresh disjoint
empty cells until a pass fails. Apply the agent's
sorted-load bound to the enlarged certificate.
Freeze the resulting integer equalities as data
and recheck them without any numerical search.
Use a separate trial-prime sieve, direct signed
Jacobi symbols, and the independent base-six
criterion for the labels used by the certificate.

## Result

On the 1,213 distinct held-out signatures, an
affine threshold with zero false positives can
recover at most **26 of the 36 occupied cells**
or 72.22%. Accepting all occupied cells forces
at least **24 false positives**. These are
finite impossibility bounds even if the classifier
has all labels available during fitting. They
apply to a single threshold on the 24 raw signs.

### Certificate

The 1,214 survivors had exactly one repeated
signature. Both members were composite. Thus
there are 36 occupied cells and 1,177 empty
ones. For a code \(x\) let \(X(x)\) consist of
its 24 binary digits preceded by one. Encoding
the digits as signs gives an invertible affine
change of coordinates. Each line in the
[integer certificate](prime_norm_window_wheel_quartichulls.txt)
has the form
\[
 d\sum_{x\in A}X(x)=\sum_{y\in E}d_y X(y),
 \qquad d>0,\quad d_y>0,
\]
where \(A\) is a group of occupied codes and
\(E\) contains only empty ones. The constant
column makes the total weights equal. A real
affine score above threshold on every \(x\in A\)
and below threshold on every \(y\in E\) would
give unequal weighted sums. The same contradiction
holds with equality assigned uniformly to either
side. Consequently every such identity forces
one missed occupied cell or one falsely marked
empty cell.

The [search](prime_norm_window_wheel_quartichulls.py)
orders candidate triples, quadruples and quintuples
by fewest fixed coordinates, then by largest sum
of pairwise Hamming distances. The latter minimizes
squared centroid length in signed coordinates
at a fixed group size. A coordinate constant on
\(A\) must have that same value everywhere on
the other side. This eliminates empty codes
and allows dropping those coordinates before
search. A phase-one simplex procedure proposes a
basis. An exact rational solve, denominator
clearing and integer checks of **all** coordinates
decide acceptance. Numerical search failures are
discarded. Changing two weights in opposite
directions broke every accepted certificate.

The first ten identities have pairwise disjoint
occupied and empty supports. Nine use triples and
one uses a quadruple. Reusing an occupied group
with new empty cells gives 24 identities in total,
touching 585 distinct empty cells. The ten disjoint
occupied groups have multiplicities
\(5,5,4,2,2,2,1,1,1,1\). The prime-researcher
agent's load bound sharpens here because a missed
occupied cell can affect only one of the ten
groups. At most \(M\) groups can be broken by
\(M\) misses. All remaining identities cost
distinct false marks. Subtract at most the \(M\)
largest multiplicities from 24.

| Maximum missed occupied cells | Minimum false marks |
|---:|---:|
| 0 | 24 |
| 1 | 19 |
| 2 | 14 |
| 3 | 10 |
| 4 | 8 |
| 5 | 6 |
| 6 | 4 |
| 7 | 3 |
| 8 | 2 |
| 9 | 1 |
| 10 | 0 |

Meeting the favorable .82717 sensitivity of the
[eleven-test thought experiment](prime_norm_window_wheel_quarticalert.md)
on this sample requires at least 30 occupied
cells and therefore four or more false marks.
At .90 it requires 33 occupied cells and ten
or more false marks. The corresponding empirical
fractions among empty cells are at least .003398
and .008496. No confidence statement or scaling
law is asserted. This is a direct obstruction to
fitting those labels with the stated score. It
does not cover a separate threshold per exponent,
a ranking policy, nonlinear features or the actual
physical prime labels.

### Independent verification and cost

The [standalone checker](prime_norm_window_wheel_quartichulls_check.py)
reads the frozen weights and independently rebuilds
the exponent 192–383 population with a new prime
sieve, a single prime product, positive powers of
two, the parity-dependent cubic coefficient,
base-six deterministic proof and direct integer
Jacobi symbols via reciprocity. It verifies all
25 coordinates in the signed encoding, the labels
on each side, positive weights and the required
disjointness. No numerical search is involved.
Use the checker alone to verify the stored proof.
A fresh search can choose a different basis.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quartichulls.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u prime_norm_window_wheel_quartichulls_check.py
~~~

To store newly found identities, pass the search
an output file using the option
`--export`. Three searches including the first
disjoint pass, and one independent check used
4.07 M4 CPU and 4.22 wall seconds, peak RSS
57,016,320 bytes. No GPU or cloud. The .50 cost
model remains about 138,000 years. No actual
qualifying prime or safe exclusion from the signs.

A next question is whether an analogous integer
obstruction holds for the winner within an
exponent. For one-prime strata sum nonnegative
multiples of prime-minus-competitor vectors to
zero, accounting for the frozen tie priority.
This asks about ranking directly without using
the untouched confirmation range.
