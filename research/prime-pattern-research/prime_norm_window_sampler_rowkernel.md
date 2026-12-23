# How much can local spacing improve the best two picks?

On the [moving grid](prime_norm_window_sampler_rowpass.md), give each
address its own score that may inspect the screening history at 25
positions anywhere. Under Dirichlet GRH, the probability of a prime
among the first two is at most **1.000122 times** that for two uniform
survivors. This includes the [reflected spacing score](prime_norm_window_sampler_rowspacing.md)
with its center and 24 neighbors. Even free ranking could increase the
hit rate by less than 0.0122% here. Without GRH the absolute probability
is below **0.000001486**. These bounds concern two checks on one fresh
grid, including the chance of a failed draw.

## Information and prices

Use the 6,144 rows and 4,096 columns of the moving grid, with
\(N=25165824\) addresses, \(K=2^{219000000}\), \(W=2^{20}\),
\(P=2^{22}\), \(Z=2^{35}\) and \(Y=8\cdot3^{209590327}\).
Freeze movements, independent training and coins. Disclose wraps,
the first 64 bits for the guard, further fixed leading or trailing
bits of the initial word up to 100,000 bits total, and all its
residues at primes in \((W,P]\). This gives the entire early grid.
For \(P<p\le Z\) a query asks whether a position was struck by
\(p\). Reading its whole list costs one site at each such prime.

Allow a shared adaptive computation using at most \(b\) sites
per prime. Given its output and the early data each score, including
eligibility and tie breaking, must be reproducible on its own using
at most \(s\) additional sites per prime. These can change with
the prime, the address and previous answers. Every path must
terminate within budget, including on synthetic answers. Rank all
addresses with ineligible ones last. The rule may return up to the
first two eligible positions. Querying only a binary primality
verdict permits stopping on success by following the all-failure
list. Full candidate integers, further arithmetic observations
and unrestricted joint processing of the late grid are outside
these bounds.

The final row permits two arbitrary choices made by the shared
computation. The other rows use a degree parameter \(k\) for the
proof. The uniform comparison uses all survivors or the fixed
interior after removing a three-site border, matching the spacing
experiment. The columns give upper bounds under Dirichlet GRH.

| Sites per score \(s\) | Shared \(b\) | \(k\) | Log cutoff \(L\) | Hit probability | Ratio to uniform |
|---:|---:|---:|---:|---:|---:|
| 25 | 0 | 16,550 | 15,385,000 | .000000375674 | 1.000121 |
| 25 | 90,000 | 15,000 | 15,360,000 | .000000375898 | 1.000717 |
| 25 | 260,000 | 12,000 | 15,350,000 | .000000380465 | 1.012875 |
| 49 | 0 | 9,200 | 15,320,000 | .000000415746 | 1.106801 |
| 64 | 0 | 7,200 | 15,300,000 | .000000523024 | 1.392398 |
| 0 | 1,048,576 | 0 | 15,180,000 | .000000375629 | 1.000001 |

For example, group 256 whole rows at a time. If each group can
independently nominate its best two and the final choices must
come from the nominations, a union bound gives less than .00000902
for all 24 groups. Arbitrary scores computed separately within
individual rows satisfy this condition.

## Adaptive comparison with the actual prime density

Write \(E_i,S_i\) for the indicators of primality and survival
through \(Z\) at address \(i\). Put
\[
 V_{35}=\prod_{p\le Z}(1-1/p),\qquad
 \theta=1/(V_{35}\ln Y),\qquad n=b+(2k+2)s+1.
\]
For any signed function \(|f|\le1\) obtained from a tree within
\(n\) sites per prime including a reserved target site, we use
\[
 \left|\mathbb E[(E_i-\theta S_i)f]\right|<2^{-2k-450}.       \tag{1}
\]
The expectation includes the initial intercept. The tree may
depend on the early information. The same density in every term
is essential when the signed contributions are combined.

Use the [two reference measures](prime_norm_window_sampler_signedpanel.md)
with 6,144 wrap intervals in place of 768. The early prime product
costs at most
\(B=\sum_{g=21}^{22}g(\pi(2^g)-\pi(2^{g-1}))=4632698\)
bits. There are at most \(2^{14+100000+B}\) cells. Each is an
interval \(I\) and a progression of step \(Q\) fixing low bits
and early residues. Within it a label is \(A_i+mx\) in the
initial uniform word \(x\), with
\(Y\le A_i+mx<Y(1+2^{-364000})\) including interval endpoints.

The ordinary reference assigns cell mass \(|I|/(KQ)\) and
independent uniform residues at remaining primes. The prime
reference has zero mass on a cell with an early target hit.
Otherwise it assigns mass
\[
 \frac1{KQ V_{22}}\int_I\frac{du}{\ln(A_i+mu)}
\]
and independent uniform residues excluding the target root at
each remaining prime. This is the ordinary reference restricted
to target survival and multiplied by \(\theta\), within total
absolute error \(2^{-364000}\). Keep the integral intact through
each signed expansion. The [progression estimate](prime_norm_window_sampler_local.md)
gives absolute error at most \(2^{-52903550}\) per assignment
per cell for prime mass under Dirichlet GRH. For ordinary mass
the error is at most \(1/K\).

To extend the fixed panels to adaptive trees, process one root
at a time. In the prime reference every query of the forbidden
root is a known miss, including other positions with that root.
At each prime number fresh allowed roots by order of first query.
Choose an independent uniform ordinal on \(1,\ldots,p\) or
\(1,\ldots,p-1\) respectively. A fresh query hits when it reaches
that ordinal. After a hit the residue fixes all subsequent answers
there. This reproduces the independent reference even with repeated
and interleaved queries, since after \(d\) exclusions all remaining
residues are equiprobable.

Stop when the log base two of the product of distinct hit primes
first exceeds \(L\), with overshoot at most 35. The reference
probability of crossing is bounded by that for the independent
ordinals at most \(n\). Put \(a=\ln P,\ z=\ln Z\) and
\[
 A=\ln\frac{z+1/(2z)}{a-1/(2a)},\qquad
 M=n(1+1/P)\left(13+\frac{70}{2a^2-1}\right),\qquad
 T=\frac{L\ln(L/M)-L+M}{35\ln2}.
\]
The [partial summation estimate](prime_norm_window_sampler_signedpanel.md)
gives \(\sum_{P<p\le Z}1/p\le A\) and mean log cost at most
\(M\) for the dominating sum. Convexity of the exponential
on \([0,35]\) at parameter \(\ln(L/M)/35\) gives crossing
probability at most \(\delta=2^{-T}\).

A completed or stopped record is determined by its hit primes
and their fresh ordinals. Replaying the deterministic queries
with all other primes blank reconstructs the same record. Hence
there are at most \(2^{L+35}\exp(nA)\) records by summing
\(n^{|J|}\) over prime sets of log cost at most \(L+35\) and
weighting by \(2^{L+35}/\prod_{p\in J}p\). Each hit fixes one
residue. Earlier misses there are implied. On primes without a
hit, the record excludes at most \(n\) residues each.

Apply the [centered square](prime_norm_window_sampler_signedpanel.md)
to these fixed exclusions at log level \(L\). Its independent
mean is at most the exact blank probability divided by
\(1-\delta\). The same dominating sum bounds the omitted norm
for every frozen set of exclusions. Each centered factor has
absolute coefficient sum at most \(cn\), \(c=(P+1)/(P-n)\).
Counting both copies of the square and all records gives log
coefficient cost at most
\[
 C=3L+35+(1+2c)nA/\ln2 .
\]
The replay checks \(T>2k+500\),
\(52903550-14-100000-B-C>2k+10000\) and
\(113000000+B+100000+3L+35<332192840-34\) for the progression
moduli. For each actual measure and its reference, the upper
bound for any event \(F\) is
\((\nu(F)+\delta)/(1-\delta)+2^{-2k-10000}\), counting all
crossing records in the event. The constant assignment bounds
the error of the total mass. Apply the same upper bound to the
complement, then integrate superlevel sets for each sign.
Comparing \(f\) for prime mass and \(S_i f\) for ordinary mass
proves (1). The density identity uses the original unstopped
functions on the allowed words.

## A polynomial for the first two ranks

Ranks \(r\) start at zero. For \(\alpha=0,1\) set
\(m'=N-1-\alpha\) and \(w(x)=\binom{x+\alpha}{\alpha}\).
Sample \(j\) elements without replacement from \(m'\) containing
\(x\) marked ones. If \(T_j\) are marked in the sample, put
\[
 Q_j(x)=\mathbb E\left[(-1)^{T_j}
 \binom j{T_j}/\binom{\alpha+T_j}{T_j}\right].
\]
These Hahn polynomials have \(Q_j(0)=1\). For a direct check put
\(A_j(x)=\binom{x+\alpha}{j+\alpha}\binom{m'+j-x}j\).
The forward difference product rule gives
\(\Delta^j A_j=\binom{m'}j w Q_j\) by the hypergeometric formula.
The zeros on \(0,\ldots,j-1\) and \(m'+1,\ldots,m'+j\) remove
the boundary terms in summation by parts. Thus \(Q_j\) is
orthogonal to every lower degree under \(w\). The leading term
gives
\[
 (-1)^j\nabla^j Q_j=
 \frac{\binom{2j+\alpha}j}{\binom{j+\alpha}j\binom{m'}j}.
\]
Using Vandermonde's identity for \(\sum_{x=j}^{m'}A_j(x)\)
gives the squared norm for the two values of \(\alpha\)
\[
 h_j=\frac{(m'+j+\alpha+1)!(m'-j)!}
 {(2j+\alpha+1)(m'!)^2\binom{j+\alpha}j^2}.
\]
Define \(D_\alpha=\sum_{j=0}^k1/h_j\) and
\(\psi_\alpha=\sum_{j=0}^k Q_j/h_j\,/D_\alpha\).
Use the nonnegative rank weight
\[
 W(r)=\psi_0(r)^2+r\psi_1(r-1)^2
\]
with second term zero at rank zero. It is at least one on
both first ranks. Orthogonality gives total mass exactly
\(D_0^{-1}+D_1^{-1}\), below 2.000241295 for the first plan.

For each square use two independent samples, choosing the degree
of each by the convex weights \(1/(h_jD_\alpha)\). For the
second term sum over each possible distinguished higher rival,
multiply by its higher-rank indicator and sample from the other
\(N-2\) competitors. For the first term sample from all \(N-1\).
Each signed outcome has magnitude at most \(2^{2k}\) and needs
at most \(2k+2\) scores including the target. The shared tree
runs once per term. Averaging these sampling identities costs
no multiplier from the number of subsets. The distinguished sum
and all targets together cost at most \(N^2 2^{2k}\) in (1).

Consequently the probability of a selected prime is at most
\(\sum_i\mathbb E[E_i W(r_i)]\), bounded by
\(\theta\sum_i\mathbb E[S_i W(r_i)]+2^{-100}\).
Each rank occurs once, giving the stated mass bound. For the
shared-only last row apply (1) directly to each inclusion event.
The numerical ceilings use
\(e^\gamma(z-1/(2z))<1/V_{35}<e^\gamma(z+1/(2z))\).

Independently, apply the [unconditional signed upper square](prime_norm_window_sampler_rankproxy.md)
to the first plan with primes above \(Z\) at level \(R=84000000\).
Its ordinary reference has the same ordinal domination. The
spacing margin \(219000000-B-100000-14-3L-35-2R\) exceeds
\(2k+5000\). The weight \(U_i\ge E_i\) in that argument
transfers to a constant at most
\(e^\gamma(z+1/(2z))/(R\ln2)\) with signed error below
\(2^{-2k-440}\). Nonnegativity of \(W\) and the same sample
expansion give the unconditional ceiling.

## Uniform pair, with the guard charged

Let \(X\) count primes and \(M_s\) count survivors in the full
grid or its fixed interior. Let \(G\) indicate a clear wrap
guard. Uniform sampling without replacement, taking all if
fewer than two remain, has hit probability at least
\(2t-t^2\ge2t/(1+t)\) for \(t=X/M_s\), zero for the empty
list. Cauchy gives the lower bound
\[
 \frac{2(\mathbb E[GX])^2}{\mathbb E[X(M_s+X)]}.
\]
Write \(\mu=\mathbb E M_s\) and \(\epsilon=2^{-100}\).
Applying (1) to the guard and to single survivor bits yields
\[
 \mathbb E[GX]\ge\theta(\mu-N\Pr(G=0))-\epsilon,\qquad
 \mathbb E[XM_s]\le\theta(\mu^2+\operatorname{Var}M_s)+\epsilon .
\]
Every slot has the same ordinary survival law. Within each row,
distinct slots have distinct roots above the wheel. Their joint
independent-residue probability is at most the product of the
marginals since \(1-2/p\le(1-1/p)^2\). The [Bonferroni comparison](prime_norm_window_sampler_occupancy.md)
at orders 199 and 200 costs at most
\(2^{200(35+1)+1}/K+2^{200}/200!<2^{-352}\)
for one or two sites. This gives the required upper covariance
bound \(2^{-350}\).

Under the ideal stationary walk, row covariances at distance
\(d\) are at most \(\lambda^d\) times the product of row
standard deviations, with \(\lambda<1.849\cdot10^{-10}\).
Thus variances add with inflation at most
\((1+\lambda)/(1-\lambda)\). Use the [two-mark upper bound](prime_norm_window_sampler_rails.md)
for two primes within a row, since both survive through the
70-million cutoff. The replay gives \(\mu>14334013\),
\(\operatorname{Var}M_s<6291457\) and \(\mathbb E X^2<10.012\).
Charge \(6144(1+2\cdot6144)/2^{64}\) for guard ambiguity in
the numerator, and less than \(2^{-100}\) for the remaining
finite tape coupling once on the final probability. Uniform
selection then gets more than \(2\theta\cdot.9999997094\).
The ratio uses the same exact \(\theta\) in both bounds.

## Replay

The [192-bit interval replay](prime_norm_window_sampler_rowkernel.py)
also enumerates literal subsets at populations 3 through 12,
checking 570 exact inner products and 570 rank inequalities.
Direct residues and independent ordinals agree on 46 ordinary
and 31 restricted adaptive records, including 59 crossings.
Every hit-ordinal code determines one record. Independent
algebra checks covered the Hahn norms, sampling expansion and
stopped-record charges. The small-grid observations provide a
separate empirical check of one rule. They use a different
draw from the full-size calculation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_rowkernel.py
~~~
