# Decisions built from pairs of sign groups

## Protocol · December 21, 2026

The six product identities at [two adjacent powers](gfn_cm_trees.md)
partition the 48 actual signs into six four-valued groups
and 30 binary ones. On regular rows allow a probe to
read a **whole group**. Test the following claims.

* On a full product of finite alphabets, every Boolean
  function equal as a real number to a sum of functions
  of at most two coordinates has two fixed coordinates
  meeting all its pair interactions. Once those two
  values are read, at most one more coordinate, chosen
  adaptively, decides the output. Try to prove the
  stronger classification into a star, triangle or
  four-cycle by considering binary restrictions. Check
  by enumerating every Boolean function on four bits,
  by checking extensions on one extra level and by
  testing sharp addressing and three-query examples.
  A sign threshold on a real score is a different class.
* Reuse only the two exposed exploratory E=8 and E=16
  panels, with exactly the same labels, sieve and
  mandatory zero decisions. Give a separate rule to
  each exponent and value of \(B\bmod3\), and optimize
  jointly over the two strata with hindsight. First
  grant **two fixed groups plus an adaptive third** and
  any final decision. Then allow all three probes to
  be adaptive. Maximize recall per charged arithmetic
  at \(C=.49999,\ D=.65100\), nominal and rare, and
  the cheaper .60 continuation on all survivors. Test
  the necessary information hurdle at the nominal
  price. Reject each family on a panel if the exact
  ceiling misses 1 there. Report the strongest safe
  rejection possible on these known rows with full
  recall. Check small cases by literal enumeration
  with no tensor reduction.
* Test whether every group triple occurs and, if
  support has holes, whether their positions still
  preclude every nonzero rejection by an exact Boolean
  sum of pair functions. A mixed difference between
  two groups is independent of the other coordinates.
  Also check the stronger case of any function on
  three fixed groups, and identify what the missing
  entries would save on those panels. All checks
  are empirical upper bounds or exact algebraic
  statements, with no new training or extrapolation.
  Keep the E=32 and E=64 panels out of this follow-up.

### Refined test after measuring the larger tree classes

Two fixed groups plus an adaptive third reached
1.004074266 at E=8 nominal and full adaptivity
reached 1.026204688. The broader classes allow
outputs with three-way interactions. Bound the
original Boolean pair sums more tightly by pricing
stars separately, relaxing triangles to all decisions
on three fixed groups, and bounding a four-cycle by
the sum of the four largest signed pair correlations
with unrelated binarizations. Check the cycle bound
at the best ratio of the other two classes. If it
misses, use the exact break-even target instead and
report which comparison succeeds. Apply to the
nominal, rare and .60 models.

Freeze both nominal E=8 winners at their first
optimal iterate, taking first maxima in ascending
group order and rejecting tied regular leaves. Use
the six triples in lexicographic order followed by
the singleton signs in index order. On a new E=16
range [530001,570001), keep eligibility, labels,
sieve, strata, zeros and prices fixed. Evaluate both
forecasts and recompute the exact conditional
permutation distribution of accepted positives.
Require a speed ratio over one at both nominal and
stress, and an upper p at most .005 per selection
for advancement. No refitting. This separate range
does not use any of the previous E=16 labels.

## What an exact Boolean sum of pair functions can use

Let \(f:\prod_i A_i\longrightarrow\{0,1\}\) be a sum
over the reals of arbitrary functions of at most two
coordinates. This describes the **output itself**.
A pair score followed by a nonlinear threshold can
depend on more coordinates. An edge ij means a nonzero
mixed difference on some two levels each of i and j.
For a sum of pair functions this difference is
independent of the other inputs. A pair term with
all differences zero splits into two unary terms by
anchoring at one value of each argument.

**Claim.** Apart from irrelevant inputs the graph is
a star, a triangle, or a four-cycle. In the last case
there are nonconstant binary labels \(t_i:A_i\to\{-1,1\}\)
and signs of negative product such that, cyclically,
\[
             f=\tfrac12+\tfrac14
                  \sum_{i=1}^4 \epsilon_i t_i t_{i+1}.
\]
Functions of one variable or constants are included
as degenerate stars. Consequently two fixed queries
and one further query depending on their answers
always suffice. At most \(\max(4,1+\max_i|A_i|)\)
inputs matter globally.

### No disjoint edges

Two disjoint sets of variables carrying nonconstant
summands and no interactions across the sets would
give at least three distinct output values by changing
their inputs independently. Thus only one connected
component can matter. With no disjoint edges, all
edges share a vertex or lie on a triangle. In a star,
fixing the center leaves a Boolean sum of unary terms,
so at most one leaf matters per center value. Addressing
one of four bits by a four-level center attains five
variables. A triangle needs at most three queries.
At \(000\), the three-bit not-all-equal function
\(\sum_i x_i-\sum_{i<j}x_ix_j\) needs all three.

### Two disjoint edges force a cycle

Take two levels witnessing each edge and hold every
other coordinate fixed. Use labels \(t_i=\pm1\) on
this binary box. Every nonzero quadratic coefficient
in the multilinear expansion of f is an integer
multiple of \(1/4\) by the mixed difference. The
degree-four coefficient of \(f^2=f\), reducing
\(t_i^2=1\), gives
\[
           c_{12}c_{34}+c_{13}c_{24}+c_{14}c_{23}=0 .
\]
One nonzero matching forces at least one more.
By orthogonality on the uniform box their four
coefficients already contribute at least \(4/16\) to
the variance. A Boolean function has variance at most
\(1/4\). Equality fixes its mean at \(1/2\) and leaves
exactly a four-cycle with magnitudes \(1/4\), all
linear terms zero. The displayed cancellation forces
the negative sign product. The same mixed differences
hold at every setting outside the box, hence so does
the same formula.

To extend the labels, add a level of coordinate 1.
Choose opposite labeled levels on 2, 3 and 4. On
this slice \(2f-1\) has the form
\[
        a+b t_2+c t_4+
        (d+(\epsilon_2 t_2+\epsilon_3 t_4)/2)t_3 .
\]
The chord 24 stays zero by invariance of its mixed
difference. The coefficient of \(t_3\) lies between
−1 and 1 for every pair of signs, forcing \(d=0\).
Where this coefficient is ±1 the intercept vanishes.
At the other two points it has magnitude one. Thus
the intercept is one of the two existing choices
\(\pm(\epsilon_2 t_2-\epsilon_3 t_4)/2\).
The choice fixes a label for the new level. Comparing
with an old level by the mixed difference at 1,2
shows the choice cannot depend on outside settings or
the levels chosen on 3,4. Comparing at 1,4 shows
it cannot depend on the pair chosen on 2 either.
Every old level belongs to an opposite-label pair.
Induct one level at a time on any coordinate.

Reading opposite vertices meets all edges. What
remains is an additive Boolean function of the other
variables and can use at most one of them. This proves
the query claim. The [checker](gfn_cm_blocks.py)
found 222 real degree-at-most-two truth tables among
65,536 four-bit tables. Of these 24 had disjoint
edges, all four-cycles. Each of four sign choices on
the surviving two-edge path had exactly two extensions
on a new level. Independent review checked consistency
of the label across overlapping binary boxes.

## Prime support despite missing cells

For each ordered choice of distinct groups A, B, C,
take the set of observed prime values of C at every
setting of A,B. Any two such sets intersect on each
panel and stratum, including when the two settings
are identical. This is weaker than full coverage.

Suppose a Boolean pair sum f accepts every prime and
has a nonzero mixed difference. Swap levels to make
\(f_{00}+f_{11}-f_{01}-f_{10}\) positive on a rectangle
in A,B. Magnitude two forces two permanently zero
positions and violates pair coverage. At magnitude
one, \(s=f_{00}-f_{01}\) and \(1-s=f_{11}-f_{10}\)
are both zero or one. Subtraction removes every term
on two outside variables, so s is an additive Boolean
function of the outside variables. It depends on at
most one C. At each C value either \(f_{01}=0\) or
\(f_{10}=0\), contradicting overlapping C supports
at the two off-diagonal positions. If all mixed
differences vanish, unary coverage already forces
constant acceptance. Hence **no such decision can
reject any regular input while preserving all the
observed primes** on the same exponent and stratum.

Among 89,920 possible assignments on three distinct
groups per stratum, 40, 49, 7 and 19 were missing
in order of E=8 then 16, residue 1 then 2. These
affected 22, 25, 7 and 13 triples. The maximum number
of missing cells per triple was 4, 4, 1 and 4. All
overlap tests passed. The [second implementation](gfn_cm_blocks_check.py)
checked this by intersecting literal support sets.

## Pricing with separate choices by stratum

Use the [same linear optimization](gfn_cm_trees.md#exact-search-on-the-observed-rows)
at a common target ratio. Give every regular row
weight \(w=(cQ+dq_0)[{\rm prime}]-dr_0[{\rm charged}]\).
For a star, maximize on a fixed center then take the
best second query for each response. For triangles
allow arbitrary decisions on any three fixed groups.
For cycles define, separately by stratum,
\[
 L_{ij}=\max_{t_i,t_j}
       \left|\sum_{\rm rows}w\,t_i t_j\right|,
\]
allowing all nonconstant binary labels of each group.
The score of any cycle is bounded by half the total
regular weight plus a quarter of the four largest
distinct edge values L. This permits inconsistent
choices of labels between edges. Add the forced zero
weights once after choosing the best class per stratum.

At the optimal three-fixed-group ratio in each of
six panel and price combinations, the star and cycle
bounds in both strata reached at most .94737 and
.97209 of the relaxed triangle's linear score,
respectively. The aggregate upper bound including
forced rows equaled the target by exact integer
comparison. Thus the three-fixed row below also
**upper bounds** the exact Boolean pair sums.
The larger trees may use genuine third-order terms.

| E | Fixed initial queries | Nominal | Rare nominal | .60 | Kept primes / continued at nominal | Most rejected with all primes kept |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8 | 3 | .932629 | .956013 | .969885 | 431 / 2,057 | 134 |
| 8 | 2 | 1.004074 | 1.054842 | 1.039110 | 416 / 1,622 | 315 |
| 8 | 1 | 1.026205 | 1.082214 | 1.060858 | 414 / 1,523 | 432 |
| 16 | 3 | .913443 | .920734 | .951706 | 577 / 5,983 | 258 |
| 16 | 2 | .979781 | .999165 | 1.013710 | 526 / 4,233 | 397 |
| 16 | 1 | .992503 | 1.013430 | 1.026254 | 526 / 4,106 | 552 |

The rightmost column optimizes a separate finite
criterion. None can remove the 23.19% of all rows
needed even at perfect recall at nominal pricing.
The transcript maxima in bits against all rows, in
table order, were .244532, .433694, .466638, .185487,
.344445 and .375953. Against composites alone they
were .344622, .605943, .657305, .217169, .404775 and
.440120. The nominal requirement is .299062 bits.
Passing that requirement alone does not imply a gain.

The main code counted intersections for all triples
of outcomes. A direct recursive check on four groups
matched all three optimizations in each stratum.
The second implementation shared only panel generation
and enumerated 73 possible final acceptance subsets
up to complement, including the empty set. It checked
the nominal two-fixed and fully adaptive maxima on
both exponents. At each reference, two optima must
differ in retained prime count by a multiple of
\(dr_0/\gcd(cQ+dq_0,dr_0)\), greater than the number
of primes. Thus the counts also agree uniquely.

## Held-out performance

The new E=16 range gave 13,325 eligible rows, 4,971
survivors, 398 full predecessor proofs and 4,573
Euler failures. Thirteen zero rows were composites.
The two frozen choices continued 2,833 and 2,605
rows, keeping 221 and 191 primes. Their apparent
training gains vanished.

| Initial queries fixed | Recall | Enrichment | Nominal | Stress | Rare nominal | Null kept, central 95% | Upper p |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | .555276 | .974331 | .637517 | .604266 | .636911 | 208–245 | .745147 |
| 1 | .479899 | .915770 | .570535 | .542130 | .568844 | 191–228 | .975056 |

The exact within-stratum permutation medians were
227 and 209. Both rules lost even at equal halves,
with ratios .707401 and .629773. No improvement
transferred. These are conditional controls on
reduced instances. Neither the prime density nor
the sign frequencies estimate the physical values.

SHA-256 for the new panel in the earlier format,
then for accepted leaves at two and one fixed queries.
The leaf record is ASCII stratum and three outcome
indices separated by single spaces, LF, in optimizer
order. Number the outcomes from zero in group order,
using the first two negativity bits low bit first
within each four-level group.

~~~text
panel  69ae8cc9bd54db9594f113a3bf1406c5313917f2c93251a4e9b2fd1573d0d131
two    9fba164f25b808830f9330a422d221331e84255b93bbcb1b8a89527ba1fde447
one    462c6384a5b08eae476f48990874d25134ab9a59de2f8cfec44ad67df1ccf8d3
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cm_blocks.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_cm_blocks_check.py
~~~

Final single-thread M4 runs used 2.44 CPU / 2.59 wall
seconds for the main study and 1.30 CPU / 1.37 wall
for the second check. Two preliminary runs used
3.97 CPU / 4.02 wall. Replaying the original sign
trees after sharing the price and permutation code
used 2.47 CPU / 2.60 wall and reproduced all results.
Peak RSS across these runs was 112,033,792 bytes.
The separate first E=8 check used .45 CPU / .48
wall and 66,781,184 bytes peak. No GPU, cloud or
physical power. Retain the [pooled projection](gfn_sign_pairs.md#pooling-proof)
including all retries, proof and independent replay.
The next test should focus on changing the cost of
reaching a necessary condition in the main power.
