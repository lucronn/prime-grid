# Testing two ways to prioritize screened labels

A learned congruence score put 11 of the first 26 primes in the top
quarter of its holdout. **That signal failed to replicate.** On two
further panels the same score put 12 of 48 primes in the selected
quarter, against 11.95 expected from size alone. The model predicted
21.35. Its full log score was 7.95 nats worse than the size baseline.

For a second score based on individual divisibility conditions, the
[grid at the 6,494,721-candidate stage](grid_parallel_pelldiskmiddenserectmore.md)
admits a deterministic upper bound. Using the next 2,097,152 integers
as trial divisors, this model assigns **less than 1.0163 times average
survival weight** to even its best possible subset. This bounds the
model's predictions over that interval. The actual prime count on the
prize grid remains unknown.

[Replay](grid_parallel_pelldiskmiddenserectforecast.py) ·
[Earlier rate experiment](grid_parallel_pelldiskmiddenserectrate.md) ·
[Individual primality proof](grid_parallel_pelldiskmiddenserectangle.md#why-five-suffices)

## Panels and decisions fixed before evaluation

Write \(n=1+2^a3^b\), \(a=a_0+4i,\ b=b_0+4j\) with i and j starting
at zero. All panels have the prize exponents' residues modulo four.
Require \(\gcd(a,b)=1\) and exactly one of a and b divisible by three.
Screen by the product of all primes through \(2^{24}\) and the three
earlier larger divisors 32,295,661, 32,397,061 and 102,036,673.
A product tree reduces the common screening product at every label.
The first exploratory run omitted 32,295,661. Including it left the
training and initial holdout sets identical, verified by their counts
and the fact that an extra divisor can only remove positions.

| Purpose | Origin \((a_0,b_0)\) | Width × height | Screened | Primes |
|---|---|---:|---:|---:|
| Earlier training panel | (22, 13) | 192 × 192 | 3,546 | 182 |
| Initial holdout | (790, 13) | 128 × 96 | 1,155 | 26 |
| Replication A | (1,302, 13) | 128 × 96 | 1,157 | 26 |
| Replication B | (790, 397) | 128 × 96 | 1,178 | 22 |

The four panels have disjoint positions. For the initial holdout both
scores and their top quarters were computed before checking primality.
After seeing the initial result I fixed the two replication origins
and chose pooled top-quarter yield of the congruence score as the
replication criterion. Both new rankings used the original training
panel, with their selections fixed before either set of prime outcomes
was evaluated. In every panel take the highest \(\lfloor N/4\rfloor\)
scores, breaking ties by a fixed seeded shuffle.

The outcome at each eligible label uses the exact order criterion
\(z^2-z+1=0\bmod n,\ z=5^{(n-1)/6}\bmod n\). A separate GMP probable
prime check also passed on every positive result. The entire replay
took 7.61 CPU seconds at low priority on one thread.

## Congruence score

Set \(x=a/2,\ y=b,\ w=1/\log(n-1)\). The features are the joint class
\((x\bmod8,y\bmod8)\) and the projective slopes \(x/y\bmod q\) for
each prime from three through 31. A zero denominator gives a separate
infinite slope. These directions describe the homogeneous congruences
arising from the odd-order parts of the divisor conditions.

For each feature value c in the training sample, let \(H_c\) be
its prime count and \(E_c=182\sum_{i\in c} w_i/\sum_i w_i\) its
size-only expectation. Multiply the eleven ratios
\((H_c+8)/(E_c+8)\), one for each feature. The eight pseudocounts
shrink small classes toward one. The model ranks by this multiplier,
so a high score explicitly predicts excess primes after controlling
for size.

## What the selections delivered

Let T be the selected positions, H the total number of observed primes,
\(s_i\) the positive scores and \(b=\sum_T w_i/\sum_i w_i\).
The reference number in T is Hb. Observed lift divides the actual
count by Hb. Predicted lift divides the size-weighted average score
in T by the size-weighted average over the whole panel.

| Holdout and score | Selected | Primes selected / total | Expected from size | Predicted lift | Observed lift | One-sided p |
|---|---:|---:|---:|---:|---:|---:|
| Initial, unit residues | 288 | 4 / 26 | 6.49 | 1.00029 | 0.617 | 0.919 |
| Initial, congruences | 288 | 11 / 26 | 6.43 | 1.791 | 1.710 | 0.037 |
| Replication A, congruences | 289 | 6 / 26 | 6.48 | 1.798 | 0.926 | 0.660 |
| Replication B, congruences | 294 | 6 / 22 | 5.47 | 1.776 | 1.098 | 0.476 |
| Both replications pooled | 583 | 12 / 48 | 11.95 | 1.787 | 1.004 | 0.548 |

The initial congruence selection contained seven of 16 primes in the
lower 48 rows and four of ten in the upper 48. Its one-sided p-value
after Bonferroni adjustment for the two initial scores was 0.0746.
The independent size-weighted Poisson reference, conditional on H,
gives a binomial count with parameters H and b. Under that reference,
inverting the binomial CDF at 0.025 gives a one-sided 97.5% upper
bound of **1.591** on pooled replication lift. Deterministic labels
can share residue effects across panels. These reference probabilities
rely on a statistical model.

For the full ranking the conditional log score relative to size alone
is \(\sum_{i\text{ prime}}\log(s_i/\bar s_w)\), where \(\bar s_w\)
is the size-weighted mean. The initial unit and congruence changes
were −0.0023 and −0.970 nats. The pooled replication change for
congruences was −7.945 nats.

## Unit-residue score and its prize-grid ceiling

For each trial prime \(2^{24}<p\le2^{24}+2^{21}\), set
\[
 d=\operatorname{ord}_p4,\qquad e=\operatorname{ord}_p(-3),
 \qquad g=\gcd(d,e),\qquad m_x=d/g,\quad m_y=e/g .
\]
Use the [forced-multiplier screen](grid_parallel_pelldiskmiddenserectmore.md#which-axes-need-to-be-scanned).
A strike is impossible unless
\(\gcd(x,d)=m_x,\ \gcd(y,e)=m_y\).
When both equalities hold, write \(x=m_x u,\ y=m_y v\). The residues
u and v are units modulo g. For each fixed v exactly one of the
\(\varphi(g)\) units u satisfies
\[
 (4^{m_x})^u=((-3)^{m_y})^{-v}\bmod p
\]
because both bases generate the same order-g group. The replay
exhaustively checked 262 small unit cases.

Assign \(r_{ip}=1/\varphi(g)\) when the necessary conditions hold at
label i, zero otherwise. The score \(s_i=\prod_p(1-r_{ip})\) treats the
unresolved unit as uniform and the different trial primes as independent.
Conditioning on the actual earlier screen can affect both assumptions.
Of 125,698 trial primes, 22,850 passed the global eligibility conditions.
Their smallest \(\varphi(g)\) was 178. Directly screening the initial
holdout against that interval after ranking eliminated seven labels,
zero among the unit score's selected 288 and two among the congruence
score's selected 288.

For the prize rectangle count column multiples of \(m_x\) in
\(x=83{,}048{,}203+2i\) and row multiples of \(m_y\) in
\(y=104{,}795{,}165+4j\). Split the two counts by divisibility by three,
writing \(X_3,X_*,Y_3,Y_*\) with a star for the complementary class.
The number of eligible positions in the screened grid is bounded by
\[
 H_p=\min(3{,}562{,}597,X_3Y_*)+\min(2{,}932{,}124,X_*Y_3).
\]
This uses the exact branch populations and relaxes the additional
coprimality conditions. Let \(N=6{,}494{,}721\). Rounding each
\(H_p/\varphi(g)\) up to a multiple of \(2^{-48}\) gives
\[
 1-\frac1N\sum_i s_i
 \le\frac1N\sum_{p}\frac{H_p}{\varphi(g)}
 \le\frac{29317247058518282282}{1828101442217208446976}
 <0.016037 .
\]
The first inequality follows by expanding the product bound
\(1-\prod_p(1-r_{ip})\le\sum_p r_{ip}\). Since \(s_i\le1\), even
a perfect selection under this scoring rule has average score at
most **1.016299** times the grid mean. For size-weighted means,
multiplying by \(\max\log(n_i-1)/\min\log(n_i-1)<1.000255\)
gives an upper bound of **1.016558**. Both statements apply only to
the specified score and trial interval.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectforecast.py
~~~
