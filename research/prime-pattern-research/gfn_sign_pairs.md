# Fewer budgeted full tests from a paired sign estimate

## Protocol · December 21, 2026

The [whole-grid estimate](gfn_progression.md#matched-prices)
charges worst-case sensitivity to a change in one sampled
progression prime. If the signs of different candidates
are weakly correlated across those primes, the second
moment of the total error can be much smaller. Bound it
without assuming independence of candidates. Freeze a
fresh confirmation sample before measuring these moments.
Use the original 3,600,000 shallow survivors, quotas,
79-bit intended list, lift and incident models and T4
prices. No extra prime-rate scaling. Require at least
**0.20%** less total work than the 112,281.722 and
113,397.526 T4-year 83-bit plans, and a reduction at both
densities against the doubled-price 82-bit plans.
Report both depths under both prices even on failure.
Charge all tails together and retain the 50% target.

* Use 524,288 independent proposals. Let \(K=2^{55}\),
  \(W=15015,\ T=\lfloor K/W\rfloor\). With Python 3.12
  Random(202612215160), choose j uniformly in 0 through
  3, a block uniformly in \([0,2^jT)\), and an offset
  uniformly in the increasing list of residues from 0
  to W−1 for which \(q=1+2^{24}k\) is coprime to W,
  where \(k=2^jK+W\,\mathrm{block}+\mathrm{offset}\).
  Require randrange(k) below \(2^jK\) and FLINT primality
  of q. Count omitted end fragments as zero benefit.
  Test 82 and 83 bits with the same draws.
* Sample \(s=16,384\) rows uniformly with replacement
  using NumPy PCG64(202612215161), uint32. Use 65,536
  independent pairs of sampled indices, with replacement
  including equal indices, from PCG64(202612215162) as
  a two-column uint32 array. Reproduce position, row and
  pair digests. Check sign bits by literal Jacobi symbols.
  Use the mean positive part of paired row correlations
  to bound the column second moment after multiplying by
  any unknown zero-one row weights fixed by true exposure.
  Check the deterministic inequalities on small matrices,
  including identical and opposite rows and point masses.
* For each depth with m acceptances take
  \(\lambda=\min(.9,1.95s/m)\) and \(U=.05\).
  Use the normalized product for the true row and column
  means, cancelling the latent empirical shortfall.
  Require the largest observed shortfall plus a one-sided
  Hoeffding margin for every sampled row to be ≤U.
  Spend \(10^{-9}\) each for lower harmonic mass, upper
  pair moment, row maximum and the joint product per
  depth. Charge the [existing cap risks](gfn_progression.md#turning-the-mean-into-a-hard-budget)
  of \(10^{-10}\) for each density and depth and include
  the earlier sampling and cap debit of \(4.4\cdot10^{-9}\)
  too. Use the earlier clipped chord and Freedman bound.
  Reproduce all four old caps and price comparisons.
  Require independent validation before adopting the
  revision. One low-priority CPU thread, no device run.

### Second certificate specified before the fresh draws

Also test a combined bound with a single extra
\(10^{-9}\) per depth for the product of the previous
row and column factors with a binomial likelihood ratio.
Use \(\lambda=.15\) at 83 bits and .13 at 82, with
alternative acceptance probability \(p_0=2\log(b/79)/F\),
where \(F=4T\varphi(W)/K\) is the harmonic sampling
normalizer. Lower-bound the log likelihood by its tangent
at the separate mass lower endpoint. Use both endpoints
of the shortfall interval and any crossing of the
affine and constant probability bounds. Debit a total of
\(1.48\cdot10^{-8}\) when reporting this variant.
The first certificate is the primary test.

## Harmonic sampling on a shorter interval

Write \(C=3{,}600{,}000\). A block spans a full wheel,
with exactly \(\varphi(W)=5760\) eligible offsets because
the multiplier \(2^{24}\) is invertible modulo W. Every
progression prime position k inside the sampled portion
of the bands therefore has proposal probability
\[
 \frac{1}{4\cdot 2^jT\varphi(W)}\frac{2^jK}{k}
          =\frac1{Fk}.
\]
For a given depth write \(H=\sum 1/k\) over these prime
positions. Then the retained count m is binomial with
\(M=524288\) proposals and probability \(p=H/F\).
Conditional on m the retained positions are iid with
probabilities \(1/(kH)\). This applies separately at
either depth, even though one sample contains the other.
Omitting the final \(2^j(K-WT)\) raw positions per band
can only decrease the number of composites identified.
The projected screening price still covers every position.

For row i let \(f_i\) be the true probability of matching
the [prescribed sign](gfn_sign_prefix.md) on a retained
draw. Under the existing independent higher-lift model,
survival over the sampled **support** is at most
\(\exp(-Hf_i)\), since each compatible prime position
has hit probability \(1/k\). Count a position once here
regardless of how often it occurs in the estimation
sample. Let
\[
 y_i=(1/2-f_i)_+,\qquad A=C^{-1}\sum_i y_i .
\]
For **every** n-row sublist, the clipped chord on
\([0,1/2]\) gives mean fractional removal at least
\[
             r(p,A)=(1-e^{-Fp/2})(1-2CA/n).
\]
Indeed \(1-e^{-Hf}\) is increasing and concave, and
the sum of the shortfalls on the sublist is at most CA.
This statement is simultaneous even when selection of
the intended 79-bit list favors rows with low exposure.

## Using the observed correlations

For the s sampled rows, write \(w_i=[f_i<1/2]\). These
unobserved indicators depend only on the true distribution
and the row draws. They are fixed before drawing any
sample columns. For column j let \(R_{ij}\) be +1 for a
mismatch and −1 for a match, and put
\[
 a=s^{-1}\sum_i y_i,\qquad
 X_j=(2s)^{-1}\sum_i w_iR_{ij},\qquad
 d=(2ms)^{-1}\sum_i\Big(\sum_j R_{ij}\Big)_+ .
\]
Given the rows and m, the \(X_j\) are independent on
\([-1/2,1/2]\) with mean a. Deterministically
\[
 \overline X\le d,\qquad
 \overline{X^2}\le\frac1{4s^2}\sum_{i,l}
       \left(\frac1m\sum_jR_{ij}R_{lj}\right)_+ .
\]
The first bound maximizes each row term separately.
The second expands the square and uses \(0\le w_iw_l\le1\).
It keeps all ordered pairs, including the diagonal.
No assumption about independent signs down a column
enters this step.

For each fresh ordered row pair sample the summand in
parentheses after clipping at zero. Conditional on the
matrix, these are iid in [0,1]. Use the Bernoulli KL
upper endpoint on their mean, divided by four, for V.
This bounds \(\overline{X^2}\) with failure probability
at most \(\alpha=10^{-9}\). The KL bound for bounded
variables follows by dominating the exponential by its
endpoint chord. Use a separate lower endpoint t for p.
Both endpoints are rounded outward on a trillionth grid.
For the largest sampled \(y_i\), Hoeffding and a union
bound give the upper endpoint
\[
 U_{\rm obs}=\max_i\frac{(\sum_j R_{ij})_+}{2m}
                 +\sqrt{\frac{\log(s/\alpha)}{2m}} .
\]
Require \(U_{\rm obs}\le U=.05\). This third tail only
bounds the rows in the sample. Unseen rows may still
have shortfall up to one half.

## A joint confidence bound for row and column sampling

For fixed m and a positive \(\lambda\le1.95s/m\) below
two, define
\[
 \rho=\frac{1-\exp(-Um\lambda/s)}U,\qquad
 \phi=-4(\log(1-\lambda/2)+\lambda/2).
\]
In particular \(\rho<2\). Consider the nonnegative product
\[
 Z=\prod_{i=1}^s\frac{1-\rho y_i}{1-\rho A}
     \prod_{j=1}^m\frac{1-\lambda X_j}{1-\lambda a}.
\]
Its conditional expectation given m is one. Average
over columns first given the rows, then use the independent
row draws. At m=0 define Z=1 and issue no certificate.
For all m apply the cap on \(\lambda\) to both schedules.
It is inactive for the supplementary observed counts.

For \(y_i\le U\), concavity bounds
\(\log(1-\rho y_i)\ge y_i\log(1-\rho U)/U\).
Summing gives \(-m\lambda a\), canceled by
\(-m\log(1-\lambda a)\ge m\lambda a\).
For \(|x|\le1/2\) the log series gives
\(\log(1-\lambda x)\ge-\lambda x-\phi x^2\)
by bounding all terms of order at least two in absolute
value. Thus, on the moment and maximum events,
\[
 \log Z\ge -s\log(1-\rho A)-m(\lambda d+\phi V).
\]
Apply Markov's inequality to Z **before** imposing the
observed moment gates. Outside an additional tail of
size \(\alpha\) this implies
\[
 A\le A_*=(1-e^{-Q/s})/\rho,\qquad
 Q=\log(1/\alpha)+m(\lambda d+\phi V).
\]
This avoids a separate union cost across the possible
row weight vectors. It only tests the actual fixed vector.

### Coupling the harmonic mass to the shortfall

For the supplementary \(\lambda\) multiply Z by the
likelihood ratio with log
\[
 {\cal L}(p)=m\log(p_0/p)+(M-m)\log((1-p_0)/(1-p)).
\]
The unconditional expectation is one by the conditional
identity above and the binomial law. This derivation uses
the fixed alternative \(p_0\) only to construct the ratio.
It imposes no equality between exposure and the heuristic
depth law. Bound \(-s\log(1-\rho A)\ge s\rho A\).
Convexity gives a tangent lower bound on \({\cal L}\)
at t. With \(g=-{\cal L}'(t)>0\), another Markov tail
therefore gives
\[
        p\ge \max\left(t,\ t+
           \frac{{\cal L}(t)-Q+s\rho A}{g}\right).
\]
Here Q and \(\rho\) use the supplementary stake, while
\(A_*\) uses the primary stake. On each affine piece
substitution in \(r(p,A)\) gives a concave function of A.
The first factor is increasing and concave, the second
nonnegative affine and decreasing, so both terms in the
second derivative are nonpositive. Test 0, \(A_*\)
and any crossing in between. This counts the common
sampling uncertainty once inside the product.

## Measured moments and independent validation

The [driver](gfn_sign_pairs.py) exhausted all 32,768
three-by-four sign matrices with binary weight assignments,
and made 83,230 direct Jacobi comparisons on the real
sample. Here deficit is the numerator of d, peak is the
largest positive row sum and pair sum uses integer inner
products clipped at zero.

| Bits | m | Deficit | Peak | Pair sum | Ft | V | Maximum upper | A upper |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 82 | 25,183 | 1,029,059 | 695 | 4,158,520 | .070823707256 | .000999535598 | .038377932311 | .002911043145 |
| 83 | 33,424 | 1,171,370 | 682 | 4,804,396 | .094526141412 | .000897036877 | .031537006221 | .002451941829 |

Rounded for display. The first pricing attempt omitted
the row-count divisor when converting the clipped sum
to a mean. The probability range assertion stopped the
calculation. The corrected code checks the normalized
mean against the largest observed shortfall and reproduces
the results from a fresh process.

The [second implementation](gfn_sign_pairs_check.py)
used translated wheel residues, a GMP compositeness filter
followed by FLINT prime proofs, trial division of sampled
rows, 10,160,896 prime-sign Jacobi evaluations, 16,384
whole-row checks and GMP Hamming distances. The census,
tariff constants and pseudorandom engines are shared.
Both programs reproduced the draw hashes, moments, four
old caps and all new caps. The second used continuous
KL inversion with adjacent grid checks, integer searches
on the Freedman exponent and an explicit sum of the
charges in the price. SHA-256 of little-endian arrays
in generation order, rows and k as uint64, others uint32

~~~text
ranks 9ae49dc2453a71741a77399cd7ce40b5334d2ec10f2569a8ed50a75ef4a297f9
rows 36fcaac6d714d8e0fd2444f18ad29f6822348aae4bd3c135b3c1b1c81cecf5a0
k b60a2ba6a9f16a4335ea1de9640505969089e6f6ed2b320e55891459e47f455b
pairs 963093370cc0ba357a8866a561bc15827d927b1995676d3867a83609d42a9499
~~~

## Price at the original odds

Use the [same overflow calculation](gfn_progression.md#turning-the-mean-into-a-hard-budget),
with the new lower removal fractions rounded down to
12 places. At a given depth and density, either the
primary cap or the smaller supplementary cap may be
used. A single overflow debit covers the smaller valid
cap selected before exposing the lifts. The larger
cap cannot overflow first. The union debit for both
new certificates, old debits included, is
\(4.4\cdot10^{-9}+10\cdot10^{-9}+4\cdot10^{-10}
=1.48\cdot10^{-8}\). After charging it the nominal and
.99-density scores are .50008761829633 and .50008765352898,
both above the original .500087571661 floor.

The intended lists keep 1,653,856 and 1,670,641 original
positions, with 3,289,210 and 3,322,566 retries. Only
verified composites become holes. Keep all width,
terminal, incident, audits, proof and independent replay
charges as in the [matched prices](gfn_progression.md#matched-prices).
The two columns use 1.25 and 2.50 times .278581776 s per
4,194,304 raw k in the upper bands. All costs are total
T4-years, including the original 58.675 years through
72 bits.

| Density | Bits | Certificate | Removal lower | Full tests | 1.25 price | 2.50 price |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 1 | 82 | Primary | .034351264457 | 1,598,661 | 112,348.498 | 113,106.053 |
| 1 | 82 | Joint | .034465038841 | 1,598,475 | 112,335.684 | **113,093.240** |
| 1 | 83 | Primary | .045670791825 | 1,580,188 | 111,834.226 | 113,350.077 |
| 1 | 83 | Joint | .045847884379 | 1,579,898 | **111,814.249** | 113,330.100 |
| .99 | 82 | Primary | .034355694454 | 1,614,870 | 113,477.528 | 114,235.083 |
| .99 | 82 | Joint | .034469483510 | 1,614,683 | 113,464.646 | **114,222.201** |
| .99 | 83 | Primary | .045675742706 | 1,596,207 | 112,950.168 | 114,466.019 |
| .99 | 83 | Joint | .045852854458 | 1,595,915 | **112,930.053** | 114,445.904 |

The primary 83-bit estimate saves .398548% and .394504%
against 112,281.722 and 113,397.526. At the doubled
82-bit price it saves .341666% and .338301%. Both gates
pass. The supplementary nominal case saves **467.474**
more T4-years than the earlier 83-bit budget, .416340%.
The total projected reduction from the matched 79-bit
117,183.784 is **4.582149%**, or 1.048022×. The stricter
cap reduces the reserve for uncertain removals. It does
not cause the same screen to find additional divisors.

These bounds assume ideal independent randomness for
the specified pseudorandom draws, the original 79-bit
supply and prime model, independent higher lifts, and
the original sustained timing and fault assumptions.
The [separate 43–44-bit census](gfn_progression_holdout.md)
removed 156,304 of 3,427,946, within .002456 percentage
points of its local prediction. That calculation checks
a shallower interval. It cannot establish the physical
79–83-bit law. The price uses the earlier pre-44-bit
supply model throughout. Any switch to conditional
supply and new recovery checkpoints needs a joint
calculation. No gain from those changes is included.

## Offline reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_sign_pairs.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_sign_pairs_check.py
~~~

One low-priority M4 thread used 6.00 CPU / 6.17 wall
seconds, peak RSS 389,070,848 bytes, on the final run.
The initial attempt and corrected price check took
7.55 CPU seconds. No GPU or cloud, no physical target
power and no new primality label. A next test is to
combine independently sampled bounds on the same
harmonic mass under a common risk budget and check
whether the result survives conditioning the earlier
prefix supply on the 44-bit census.

The [independent calculation](gfn_sign_pairs_check.py)
used 7.28 CPU / 7.57 wall seconds, peak RSS 465,420,288
bytes. Its small pilot and theoretical checks consumed
.98 CPU seconds.

## Reuse of the three measured count streams

This follow-up is a retrospective combination. The
[whole-grid signs](gfn_progression_marks.py), paired
signs here, and [44-bit follow-up](gfn_progression_gram.py)
now supply three independent streams of progression
counts under the sampling model. Before repricing, fix
the pooled Bernoulli KL lower endpoint at \(10^{-10}\)
per depth. Use all proposals, keep the smaller support
for the sign bound, and charge all omitted tails.
Require a gain against the paired-only budget and
against the conditioned budget evaluated by itself
at both densities and both timing multipliers. Give no
empirical speed claim for a change to a statistical cap.
Use the published 44-bit inventory, the same proof and
checkpoints and a total \(3.6\cdot10^{-8}\) debit.

### Pooling proof

Let stream i have \(M_i\) proposals and probability
\(H_i/F_i\) of retaining each. Here \(H_i\) is the
harmonic mass on its support and \(H_0\) the full
band mass. The normalizers are 4 for the original
sample, F above for our sample, and
\(4\cdot92160/\mathrm{factor}\) for the newer full-band
wheel, with factor given by its [strata](gfn_progression_gram.py).
Write \(M=\sum M_i\). If the three draws are independent
across streams as well as within them, their pooled mean
satisfies
\[
 \bar p = M^{-1}\sum_i M_i H_i/F_i
               \le H_0 M^{-1}\sum_i M_i/F_i .
\]
The log of \(1+p(e^t-1)\) is concave in p, so the moment
generating function of the total count is at most the
binomial one with mean parameter \(\bar p\). Thus a
one-sided KL lower endpoint for \(\bar p\) transfers
to a lower bound on \(H_0\). The resulting effective
normalizer is 1.971193538865563. A common acceptance
probability across the three samplers would be incorrect.

The j-th truncated band omits \(2^j\cdot4223\) positions
with \(k\ge 2^jK\). Subtract \((b-79)4223/K\) from
the lower bound on \(H_0\) to use the same f as the
paired sign certificate. On 2,621,440 proposals the
retained counts are 98,708 at 82 bits and 131,041 at
83. With the KL endpoint rounded outward on a trillionth
grid, the truncated mass floors rounded down to 14
places are .07266147882443 and .09674630136322.
Insert these in the chord with the **primary** \(A_*\).
The mass and shortfall estimates can be dependent.

The union charge covers even the seven nonempty subsets
of these three streams at both depths. With \(14.8\cdot
10^{-9}\) for the preceding calculation, the 44-bit
analysis's 15 sampling tails and at most 16 cap tails,
14 pooled tails and four new cap tails, the sum is
at most \(33.2\cdot10^{-9}\). Charge \(36\cdot10^{-9}\).
These confidence statements concern the stated sample
sizes and randomization model. They do not bound error
in the physical prime-density or higher-lift models.

### Repricing after the 44-bit census

The [combined replay](gfn_sign_pool.py) uses the new
[44-bit inventory](gfn_progression_holdout.md) and the
[conditional budget](gfn_progression_budget.py). It
recomputes the eight prefix margins for 44 to 79 bits,
the suffix and low-valuation caps, discounts and retries.
The minimum mean supply margin above the original .466
requirement is 12,960.489 rows. Preserve the intended
79-bit jobs and use the smaller of the paid cap and
each original prefix length for incident pressure.
Keep the earlier full proof, verification, recovery,
terminal, audit and T4 timing assumptions.

| Density | Bits | Removal lower | Full tests | Retries | Net score | 1.25 price | 2.50 price |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 82 | .035226538006 | 1,597,234 | 3,181,689 | .50008785055 | 112,015.125 | **112,772.680** |
| 1 | 83 | .046717742883 | 1,578,477 | 3,144,414 | .50008795832 | **111,472.349** | 112,988.200 |
| .99 | 82 | .035231080880 | 1,613,428 | 3,213,870 | .50008793224 | 113,138.415 | **113,895.970** |
| .99 | 83 | .046722807257 | 1,594,479 | 3,176,214 | .50008806475 | **112,582.321** | 114,098.172 |

At nominal density the conditioned calculation alone
gives 111,493.228. The new estimate saves a further
**20.879 T4-years** (.018726%) through a reduction
of 301 full tests and 598 retries. Against the earlier
112,281.722 shared-screen price the savings are
809.373 years (.720842%, 1.007261×), including the
conditioning and recovery changes. Against the matched
117,183.784 baseline the reduction is **4.873913%**
or 1.051236×. At doubled screen prices the pooled gain
over the conditioned estimate is 16.370 T4-years.
At .99 density the gains are 21.642 and 17.064 years.
These differences come from direct repricing on the
same grid and include no independent multiplication
of gains.

An independent replay recovered the normalizer, omitted
mass, caps and costs by searching integer thresholds,
recomputing the group credits and summing the checkpoint
pressures by parts. With continuous KL inversion the
.99-density 83-bit removal floor increases by one unit
in its last decimal. All integer caps agree.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_sign_pool.py
~~~

The driver reuses recorded counts. The sample generation
commands are in this note and the two linked investigations.
Final M4 run 1.20 CPU / 1.23 wall seconds, peak RSS
74,711,040 bytes. The earlier run interrupted by a moved
constant and the first successful replay used 2.44 CPU
seconds together. Independent pricing .74 CPU / .76 wall,
peak RSS 75,169,792 bytes. All were local single-threaded
runs. For further gains, test a mechanism that reduces
the time spent on each surviving full power. At this cap
one T4-year would allow only 19.99 seconds per input
even if all other work were free.
