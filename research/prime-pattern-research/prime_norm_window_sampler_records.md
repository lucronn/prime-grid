# Charging full contributor records even with early stopping

## Result · 2026-12-20

Consider the [folded sampler](prime_norm_window_sampler_fold.md) and
[staircase version](prime_norm_window_sampler_word.md) with 176 blocks
of 32,768 positions per draw and four independent draws. Suppose each
examined root lists its contributing indices at full binary length.
Allow stopping at the first flag, arbitrary interleaving of panels,
unlimited free arithmetic, and a full 365 days at 320 decimal GB/s.
The modeled probability of even **reaching a prime** is below
**.399291** under Dirichlet GRH. This concerns one particular
acquisition cost. Carrying only a leading mantissa, using compressed
records or computing a group sum directly falls outside the cost model.

Fix a priority order independent of each line. For a prime in block
\(g\), numbered from zero, charge only the full records at the
\(k=g\,32768\) sites in earlier blocks on that panel. Even grant
the target block for free. A method checking all flags also qualifies.
The theorem requires processing those earlier blocks. A selector
skipping them using other information would need a different analysis.

## A lower charge with controlled variance

Let \(M=109499888,\ Z=2^M,\ W=2^{26},\ K=2^{219000000}\).
For each \(r=9,\ldots,21\) use squarefree \(1<d\le Z\)
with at most \(r\) prime factors, all exceeding \(W\). Call
this set \(\mathcal D_r\). At site \(j\) set
\[
 L_j=\sum_{d\in\mathcal D_r,\ d\mid n_j}\lambda_d,\qquad
 \lambda_d=\log_Z d,\qquad
 \mu_r=\sum_{d\in\mathcal D_r}\lambda_d/d.
\]
These records require at least \(M L_j\) bits with the stated
representation. Every index has nonzero weight. The level is
twelve bits below the harmonic cutoff, so even the rounded
magnitude exceeds zero by the \(H_{128}\) check. The staircase
is positive throughout this range. All signed products at the
stated multipliers are nonzero in the full reply ring.

Condition on a prime at \(i\), then freeze \(x+iy\) in
\(n_j=o+m(x+jy)\). The remaining slopes form an interval and
each off-target divisibility condition prescribes one residue of
the slope modulo \(d\), since \(m(j-i)\) is invertible there.
Two indices \(d,e\) contributing at different off-target slots
\(j,h\) have to be coprime. Any common prime would divide
\[
 (h-i)n_j-(j-i)n_h=(h-j)n_i .
\]
The gap is too small, and the prime \(n_i\) exceeds every index.
Thus even a list deduplicated across the panel must emit each
counted index separately. At the same slot the joint period is
\(\operatorname{lcm}(d,e)\).

Average the endpoint errors over prime lines as in the
[conditional Gram estimate](prime_norm_window_sampler_bulk.md).
There are at most \(NK\) frozen values, \(N\le 2^{26}\),
and at least \(\rho K^2\) prime draws, \(\rho>2^{-24}\).
The error per pair of slots, including all indices, is below
\(\epsilon=NZ^2/(\rho K)<2^{-170}\). Hence
\[
 |\mathbb E L_j-\mu_r|\le\epsilon,\qquad
 \mathbb E L_j L_h\le\mu_r^2+\epsilon\quad(j\ne h),\qquad
 \mathbb E L_j^2\le S_r+\epsilon,
\]
where \(S_r\) majorizes \(\sum_{d,e\in\mathcal D_r}1/[d,e]\)
and brackets denote the lcm. The moments here are conditional on
the target prime. Center at the true \(\mu_r\) before rounding.
The variance of the prefix sum is at most
\(kS_r+k^2(1+2\mu_r)\epsilon\). With
\(\mu_r\le1+\ln Z<2^{27}\) the total correction is below \(2^{-60}\).

## First moment by marking one prime

Mark each prime of \(d\) in turn, using additivity of log:
\[
 \mu_r=\sum_t\frac1t
  \sum_{\substack{W<p\le Z/t\\p\nmid t}}\frac{\ln p}{p\ln Z}.
\]
Here \(t\) is squarefree, has at most \(r-1\) primes above \(W\)
and no other primes. The inner sum is at least
\[
 \left[1-(26+30)/M-\log_Z t\right]_+ .
\]
For details, \(D(x)=\sum_{p\le x}\ln p/p\) differs from \(\ln x\)
by less than six for \(x\ge W\). The lower estimate follows
from \(\ln(\lfloor x\rfloor!)\ge x(\ln x-2)\) and subtracting
\(\sum_p \ln p/(p(p-1))<4\), bounded by
\(2\sum_{j\ge2}\ln j/j^2\) and an integral. The upper estimate
uses \(\sum_{p\le x}\lfloor x/p\rfloor\ln p\le\ln(\lfloor x\rfloor!)\)
and the dyadic binomial bound
\(\sum_{p\le x}\ln p\le4x\ln2\). Omitting at most 21 primes
costs at most \(21/W\) in normalized units, covered by the
slack of 30 bits. A negative right side before clipping costs zero.

Use eight consecutive bands in \(\log_Z p\) of width \(1/8\)
with the first left endpoint raised to \(26/M\).
For a band \((2^l,2^h]\) the [explicit product bound](quadratic_line_radius_strip_square_budget.md)
bounds the reciprocal prime mass by \(\ln(h/l)\) plus or minus
\[
 \ln((1+\Delta)/(1-\Delta))+2^{-l},\qquad
 \Delta=1/(2(l\ln2)^2).
\]
The \(2^{-l}\) term pays for the higher powers in the logarithm
of the product by summing \(1/(p(p-1))\). Round the lower mass
down to units of \(10^{-8}\). Round the upper conditional mean
of \(\log_Z p\) up to units of \(1/1000\) using
\((h-l+12/\ln 2)/M\) divided by the lower mass.

For ordered tuples of \(j\) primes use independent reciprocal
weights within each fixed band sequence. Jensen on the positive
part gives the same lower expression evaluated at the sum of
rounded conditional means. The code convolves these eight discrete
steps, dropping totals at least 1, where the bound is zero.
Subtract at most \(\binom j2 H_*^{j-2}/W\) for repeated primes
when \(j\ge2\), where \(H_*\) bounds the full reciprocal prime
sum. Divide by \(j!\) and add for \(0\le j<r\). The final
integer \(m_r\) rounds down and subtracts one more unit so
\(\mathbb E L_j\ge m_r\) after endpoints.

## Second moment by shared primes

Let \(s,t\) bound the reciprocal prime sums over \((W,\sqrt Z]\)
and \((\sqrt Z,Z]\) respectively. Write
\(P_j=\sum_{h=0}^j s^h/h!\) for \(j\ge0\) and \(P_{-1}=0\).
If \(g\) small primes are common to both indices, allow all
additional small-prime tuples up to the remaining size limits.
Each index has at most one prime above \(\sqrt Z\). A large
prime can be private to either side, private to both with
different values, or shared. This gives
\[
 S_r=\sum_{g=0}^r\frac{s^g}{g!}
 \left[(P_{r-g}+tP_{r-g-1})^2+tP_{r-g-1}^2\right].
\]
Relaxing disjointness and the remaining size restrictions only
adds nonnegative terms. The rounded coefficient \(b_r\) satisfies
\(b_rm_r^2>S_r+2^{-60}\). Example results are

| Maximum primes \(r\) | \(m_r\) | \(b_r\) |
|---:|---:|---:|
| 9 | 78,563 | 234 |
| 12 | 323,975 | 1,317 |
| 15 | 692,687 | 9,556 |
| 18 | 978,907 | 70,160 |
| 21 | 1,107,082 | 418,995 |

## Calendar and adaptive stopping

For \(B\) available bits set \(v_r=B/(M m_r)\).
If \(k>v_r\), Cantelli bounds the chance of paying for the prefix
conditional on the target prime by
\[
                 \frac{k b_r}{k b_r+(k-v_r)^2}.
\]
Use the minimum over all 13 caps and the trivial bound one for
each block separately. These are simultaneous necessary conditions
on the same stream. Sum over sites multiplying by
\(\rho_+=1/(.04(332192840-34)\ln2)+2^{-180}\) from the
[progression bound](prime_norm_window_sampler.md). This bounds
the probability that **some** prime can be reached on that panel.
Each panel can be pre-sampled, with its own independent priority
order. Even giving each the full time separately, success in any
interleaving implies at least one of those panel-local events.

| Seconds available | One panel below | Four-panel union below | Independent draws below |
|---:|---:|---:|---:|
| 31,536,000 | .119629 | .478514 | .399291 |
| 16,246,043 | .068730 | .274917 | .247851 |
| 3,116,248 | .019224 | .076893 | .074704 |

The second row budgets the reserve and only one primary and
one replay. The third uses the full four-primary calendar. All
times round in favor of the listing method. Even with a full
year the 240- and 512-block variants, three draws of 832 smaller
blocks and four of 2,304 smaller blocks have union ceilings below
.480. These estimates concern full records for every contributing
index before any further arithmetic cancellation. The
[logarithm calculation](prime_norm_window_sampler_log.md) changes
which indices have a nonzero coefficient.

## Reproduction

The [control](prime_norm_window_sampler_records.py) tested the marked
identity against independent sums through 4,096 and checked 1,948,040
ordered pairs across three toy caps. On 458 prime fibers, including
30 singletons, 3,206 first and second moments and 9,618 cross moments
met the endpoint estimates. All 68,691 paired positions respected
coprimality. There were 272 collisions without the target-prime
condition. One low-priority M4 run took 4.15 CPU seconds, 4.29 wall
seconds, 164,462,592 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_records.py
~~~
