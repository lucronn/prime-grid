# How often the rounded full reading must change

Consider just the first, full-list [multinomial reading](grid_radial_multinomial.md).
Even an algorithm given the exact screen results, every other batch
and arbitrary real constants has the following lower bounds when it
reads the remaining multiplier as a scalar. The permitted operations
are binary addition, subtraction, multiplication, division and binary
comparisons. The output is a representative in \([0,1)\), within
\(2^{-63}\) in circular distance except on at most 0.005% of draws.

| Information supplied about the remaining multiplier | [One prime step](grid_radial_common_density.md) | [Product step](grid_radial_seed.md) |
|---|---:|---:|
| Remainder modulo the product of primes through 65,536 | 221,366,996 gates | 221,149,885 gates |
| Remainder modulo a chosen multiple with up to 150,000,000 bits | 71,461,023 gates | 71,243,912 gates |

These are worst-case path lengths. The argument applies to the
approximation itself and permits branching, extending the
[integer multiplier bound](grid_radial_multinomial_height.md).
It does not charge each gate as a full modular multiplication. It gives
no wall time or lower bound for unrestricted bit algorithms, a free
fractional-part operation on an unbounded real, or an alternative search
that never approximates the full reading. [Arithmetic and controls](grid_radial_multinomial_oscillation.py)

## Two points with the same screen

Use \(N=332192810,\ X=2^N,\ H=2^{N+44}\). The step \(q<2^u\) has
\(u=110731753\) for the prime distribution, or \(u=110948864\) for
the product of 216,697 distinct 512-bit primes from the
[573-prime viewer seed](grid_radial_seed.md). Put
\[
 K=\lceil X/(2q)\rceil,\quad R=255K>255\cdot2^{N-u-1},\qquad
 n_a(k)=1+2qak .
\]
The varying \(k\) is uniform in \([K,256K)\) subject to
\(\gcd(k,q)=1\). Each batch uses all 920,562 divisors \(a\le2^{35}\)
of \(\operatorname{lcm}(1,\ldots,70)\). Let \(Y(k)\) count primes
in this batch.

Write \(P=\prod_{p\le65536}p\) over primes, and let \(T\) be any
positive multiple of \(P\) with bit length at most \(t\le150000000\).
The period may depend on \(q\), the other batches, the mask and weight
choices and independent algorithm coins, all fixed before varying
\(k\). Grant the algorithm arbitrary preprocessing of these data and
\(k\bmod T\). This includes all remainders used in the initial screen.
On each such residue class the algorithm can use a different tree.

The labels at \(k\) and \(k+T\) have identical trial-division results
through 65,536. We will show that the first batch has a prime and
the second has none on a positive fraction of these ordered pairs.
This requires controlling correlations at the shift \(T\).

## Sieve estimate for shifted pairs

Write \(c(d)=d/\varphi(d)\) and \(C(a)=c(2a)\). Direct integer
products give \(2^{94026}\le P<2^{94027}\) and
\(19.75<c(P)<20\). The [size bound for the selector](grid_radial_common_budget.md#what-may-be-used-to-choose-the-next-test)
gives \(c(d)<36.149\) for \(1\le d<X\). Both step distributions
have \(c(q)<1+2^{-492}\), and excluding nonunits modulo \(q\)
removes a fraction below \(2^{-492}\) of the \(R\) consecutive
integers. Indeed \(q\) has at most 216,697 prime factors, all at
least \(2^{511}\).

For either step distribution use the good-step estimates
\[
 \Pr(Y(k)>0\mid q)>0.0112032,\qquad
 \mathbb E[Y(k)(Y(k)-1)\mid q]<0.005772.
\]
The exceptional step probability is below \(2^{-39}\).
The replay checks the constants using the [divisor sums and marginal
proof](grid_radial_common_density.md), with \(E_{2a}\le2^{-100}\)
on good steps, \(q<2^u\), and the factors of \(c(q)\) included below.
In particular the endpoint discrepancy relative to interval length
is at most \(2H2^{-100}/(255X)<2^{-60}\). The weighted mean lower
bound minus half the ordered pair bound gives the hit probability.

First use the whole interval of length \(R\). For fixed \(a,b\)
consider \(n_a(k)\) and \(n_b(k+T)\), and put
\[
 \Delta=b-a-2qabT,\qquad
 J_T(a,b)=\prod_{\substack{p\mid\Delta\\p\nmid2qab}} \frac p{p-1}.
\]
At primes dividing \(2q\) neither form vanishes. At other primes
there are zero forbidden residues if the prime divides both scales
and one if it divides exactly one. For primes coprime to both
scales, the two forbidden residues coincide precisely when
\(p\mid\Delta\). With \(z=R^{0.499}\) both labels exceed \(z\).
The [Selberg weights and harmonic comparison](grid_radial_common_density.md#correlation-between-two-scales)
therefore bound their joint prime probability by
\[
 \frac{2c(q)^2 C(a) C(b) J_T(a,b)}{(\log z)^2}
 +\frac{z^2(1+\log z)^2}{R}.
\]
In the harmonic comparison forbid primes of \(2qa\) in the first
variable, those of \(2qb\) in the second, and the extra primes
counted by \(J_T\) in the first. This also handles prime factors
of the product step below the sieve limit.

For \(p\le65536\), the determinant reduces to \(b-a\) modulo \(p\).
Thus for distinct scales the small-prime part of \(J_T\) is bounded
by the unshifted weight \(J(a,b)\). On the diagonal it is at most
\(c(P)/2<10\). The [finite pair calculation](grid_radial_common_density.md#bounding-all-pairs-without-a-quadratic-scan)
gives
\[
 \sum_a C(a)<S=3587255.404,\quad
 \sum_{a\ne b}C(a)C(b)J(a,b)<V=16900089223688 .
\]
Since \(2a\) uses only primes in \(P\), the diagonal adds at most
\(10\sum_a C(a)^2<200S\).

For all pairs \(\Delta\ne0\) and
\[
 |\Delta|P<2^{u+72+t+94027}<X .
\]
The contribution from primes above 65,536 to \(J_T\) is at most
\(c(|\Delta|P)/c(P)<36.149/19.75\). This estimate uses only one
copy of the short screen product, even when \(T\) is much larger.
Summing the rounding terms costs below \(2^{-400000}\).
Conditioning the initial \(k\) to be a unit gives
\[
 \mathbb E[Y(k)Y(k+T)\mid q]
 \le
 \frac{2(V+200S)(36.149/19.75)(1+2^{-492})^2}
      {(0.499(N-u-1)\log2)^2(1-2^{-492})}
 +2^{-399999}<0.010566 .
\]
The shifted count can be evaluated outside the sampled interval
for this upper bound. Requiring \(k+T\) to be an allowed draw costs
at most \((T/R+2^{-492})/(1-2^{-492})<2^{-490}\).
Thus, on a good step, the probability of an admissible pair with
\(Y(k)>0,\ Y(k+T)=0\) exceeds
\(0.0112032-0.010566-2^{-490}\). The inequalities are uniform in
every fixed choice of the permitted period.

## From prime counts to different rounded outputs

Let \(B\) be the contribution modulo one of every other batch to the
full reading. It is fixed as \(k\) varies. For the varying batch
write \(G(k)\) for its contribution. Even with shared table cells
the exact full result is \(\{B+G(k)\}\). Consider the binary decision
that the reported representative is farther than \(2^{-33}\) from
\(B\) on the circle.

Use the [coverage and first-hit estimates](grid_radial_multinomial.md#why-a-sparse-multiplier-works)
on the varying batch alone. The two grids together lose at most
\(2\cdot1.48\cdot10^{-8}\) to missed composite coverage. On a hit,
the chance of both tables failing to isolate the first prime in this
batch costs at most \(0.005772/128^2\), since
\((Y-1)^2\le Y(Y-1)\) for \(Y\ge1\). Hits outside the batch need
no isolation because their contribution is in \(B\). The phase
estimate for the isolated cell costs below 0.000015263. The
estimate bounds the unconditional event that a hit occurs and its
batch contribution has norm below \(2^{-32}+2^{-63}\), subject to
coverage, isolation and the digit condition.

For completeness the digit condition holds for either step sampler.
Each specific \(q\) has probability at most \(q^{-0.85}\).
For the prime step use its atom bound, and for the product step use
the [divisibility bound](grid_radial_seed.md) with the prescribed
value of \(q\) as divisor. A given \(p-1<H\) contains at most 650,083
distinct prime factors at least \(2^{511}\). Thus at most \(2^{650083}\)
steps can divide it. For a given step and scale, the multiplier is
fixed and its conditional mass is below \(q/X\) because
\(R(1-2^{-492})>X/q\). The joint mass is at most \(2^{0.15u-N}\).
With \(D=2(N+44)\), a
low-change binary string of length \(D+1\) determines at most one
reduced fraction of denominator below \(H\). The union bound for any
prime position with such a string is at most
\[
 2^{1+D H_2(0.1)+26+650083-N+0.15u}
 <2^{-3306400},
\]
where \(H_2\) is binary entropy. The total loss from the mask, hash,
phase and digit events is below 0.000016.

These losses are subtracted without conditioning the weights on
the event of a shifted empty batch. For the second grid, fix all
randomness except \(k\). Translation by the chosen \(T\) injects
the admissible pairs into the original uniform domain. This bounds
the probability of a bad second evaluation or failed coverage there
by the original marginal bound even if \(T\) depends on the seed.

Allow an error probability \(0.00005\) for the full reading, over
all draws and the program's independent coins. Couple the two
evaluations using the same coins. When both are accurate and the
loss events above are avoided, the decision is positive at the hit
and negative at the empty batch. The probability of this forced
change is greater than
\[
 0.0112032-0.010566-2^{-490}-2^{-39}-0.000016-2(0.00005)
 >0.0005 .
\]

## Counting changes in an arithmetic tree

There are fixed choices of everything except \(k\) for which the
number of changes exceeds \(0.0005(1-2^{-492})R\). Divide those
ordered pairs among the \(T\) residue classes. In one class there
are more than \(2^e\) changes between consecutive progression points,
where
\[
 e=N-u-t-4 .
\]
This follows from \(R>255\cdot 2^{N-u-1}\) and
\(0.0005\cdot255(1-2^{-492})>1/8\). Both endpoints in each counted
pair are allowed inputs.

On one path with \(h\) arithmetic gates and \(c\) binary decisions,
every computed rational function has numerator and denominator
of degree at most \(2^h\) in \(k\). The path is fixed off roots of
the denominator polynomials and of the cross differences at the
comparisons. Each cross difference has degree at most \(2^{h+1}\).
The output decision has at most four boundary values in the real
line, counting 0 and 1 and the two ends of the circular arc. For this
path the exceptional roots number at most
\((h+2c+4)2^h\). Identically zero comparisons give a fixed outcome
where defined, and a path with an identically zero divisor cannot
be valid. The bound allows isolated equality decisions.

For worst-case path length \(g\), sum over paths using \(h\le g-c\)
and \(\sum 2^{-c}\le1\) for a binary tree. No change can occur
between progression points unless a root meets the closed interval
between them. Each root meets at most two such intervals, so
\[
                 2^e < 2(2g+4)2^g .
\]
If \(g<2^{28}\) the prefactor is below \(2^{31}\), giving
\(g\ge e-30\). Larger \(g\) already satisfy the table. A floor
whose quotient lies in a known range of \(2^b\) consecutive integers
can be included at cost \(b\) binary comparisons by interval search.
Uncharged extraction of arbitrary bits or residues of intermediate
results lies outside the argument.

## Replay

The script recomputes the two weighted scale sums, the screen
product, coverage and interval bounds. It also compared the predicted
number of forbidden residues to direct enumeration in 2,304 small
cases, including primes dividing a composite step. A separate control
used \(q=7,11,35\), \(a=1,2,3,6\), shift 6, and dyadic bands starting
at 8,192. Its multinomial had block size one and \(A/2\) blocks in
each band. A fixed \(1/7\) offset modeled the other batches. Across
921 rounded readings the threshold decision agreed with exact
primality, with 139 hit-to-empty transitions. These controls use
scaled parameters and fixed weights. The full-size calculation checks
the bounds without producing the fractional readings.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_multinomial_oscillation.py
~~~
