# Does the actual progression density change the adaptive ranking limit?

## Protocol · December 23, 2026

The [adaptive signal comparison](gfn_family_four_adaptive_rank.md)
uses every integer $t\ge2^{60}$ in the variance bound.
Actual remaining screens require $1+2^{24}t$ prime beyond
$2^{84.375}$. Use $T=\lfloor1.29\cdot2^{60}\rfloor$ and
the first 36 odd primes to bound the reciprocal-square mass.
Compare the earlier bound, the cutoff alone, and sieving by
4, 8, 16 and 36 odd primes. Use exact arithmetic and direct
interval counts at small scales. No candidate data needed.

Set $k=K-1$ and let $\tau$ be the K-th prior. On a simultaneous
good event all rows whose priors exceed $e^{2\epsilon}\tau$
must enter the best independent posterior list of size k.
Try centering these indicators at one and the remainder at
$k/M$. Test whether this excludes even one omitted trial at
the two [current quotas](gfn_family_four_marginal.md).
Keep the previous assumptions on gates, signals, replies and
terminal coins. Allow priors anywhere in $[0,9\cdot10^{-7}]$
and require only $\tau\ge10^{-9}$ for the numerical comparison.
Use exponent 50 for concentration and account for bad
transcripts, selection and correlated outcomes. Check small
distinct, tied, heterogeneous and zero priors against exhaustive
selection. Treat this as a bound under a synthetic law and
give it no campaign credit. One low-priority CPU thread.

## Result

**The free signals in this model cannot replace one whole
trial** at equal expected gross discovery probability, at
either quota. The independent comparison ranks by the true
public marginal probabilities. The result covers adaptive
responses satisfying the [specific posterior caps](gfn_family_four_adaptive_rank.md#synthetic-law-and-scope-of-adaptation),
including dependence between candidates within one screening
gate. It gives no upper bound for a signal that reveals a
definite exclusion, links unrevealed gates, or predicts the
terminal outcome. The prior cap, K-th prior floor and access
to exact priors are sensitivity assumptions. An ordering by
published lower estimates need not attain this comparator.

The [exact calculation](gfn_family_four_gate_density.py) uses
$M_0=4,093,353$, $D=2^{20}$ and $B=256$. The last two columns
bound the possible improvement in units of the cost of omitting
the K-th row, normalized as below. Less than one rules out
one fewer test. An entry above one leaves the question open.

| Restriction on t | Upper mass times $2^{60}$ | K = 1,548,532 | K = 1,564,182 |
| --- | ---: | ---: | ---: |
| $t\ge2^{60}$ only | 1.000001 | 1.954224 | 1.957907 |
| Actual cutoff rounded down | .775194 | 1.714173 | 1.717416 |
| Plus 4 odd primes | .322159 | 1.094223 | 1.096313 |
| Plus 8 | .253626 | .968919 | .970774 |
| Plus 16 | .207412 | .874872 | .876549 |
| Plus 36 | .169280 | .789267 | .790782 |

### Reciprocal-square mass

After the 84.375-bit cutoff $q=1+2^{24}t$ must have
$t\ge T=\lfloor1.29\cdot2^{60}\rfloor$. Indeed,
$(1.29+2^{-60})^8<8$, so $2^{84.375}-1>1.29\cdot2^{84}$.
For each of n distinct odd primes through 157 exactly one
class of t is unavailable. Each intersection of forbidden
classes is one arithmetic progression by the Chinese
remainder theorem. On any interval of integer length L,
the allowed count differs from $\delta L$ by at most $2^n-1$,
where $\delta=\prod_p(1-1/p)$. This follows by
inclusion-exclusion, with rounding error below one per
nonempty intersection. Sum by parts against the decreasing
weights $1/t^2$ from T. The discrepancy contributes at most
its uniform bound times the first weight. Therefore

$$
\sum_{t\text{ eligible}}t^{-2}\le
S=\frac{\delta}{T-1}+\frac{2^n-1}{T^2}.
$$

Only the divisibility restrictions enter this bound. No
asymptotic assumption about primes in progressions is used.

### The last prior controls the whole comparison

Use the finite independent-gate model and posterior likelihood
ratios $L_i$ of the [earlier proof](gfn_family_four_adaptive_rank.md#variation-of-a-single-rows-survival-probability).
Replace $1/(T-1)$ by S in its variance and pair estimates.
With $r=D/T$, $v=DS/(1-r)^2$ and $x=50$ this gives

$$
\begin{aligned}
 E(L_i-1)^2 &\le V=\exp(DS/(1-1/T)^2)-1,\\
 \epsilon &=\sqrt{2xv}+\frac{2xr}{3(1-r)}+\frac{DS}{2(1-r)},\\
 \Pr(G^c)&\le\beta=2M_0 e^{-x},\qquad
 G=\{\max_i|\log L_i|\le\epsilon\}.
\end{aligned}
$$

A zero prior can use the same gate likelihood ratio since
its terminal success probability is zero. With 36 primes,
$V<1.54\cdot10^{-13}$, $\epsilon<3.924\cdot10^{-6}$ and
$\beta<2\cdot10^{-15}$. Put $h=9\cdot10^{-7}$,
$u=10^{-6}$ and $\ell=10^{-9}$. On G every posterior is
at most $he^\epsilon<u$. The two integrated errors from
[replacing correlated gates](gfn_family_four_adaptive_rank.md#cost-of-replacing-correlated-outcomes)
sum to less than $1.291\cdot10^{-12}$, using

$$
R(d)=\binom{M_0}{2}
  \frac{u^2(B+d)S}{(1-d/T)^2}
  \exp\!\left(\frac{Bd^2S}{(1-d/T)^2}\right),
\qquad d=D,1.
$$

Sort the priors $\theta_i$ in decreasing order and let
$\tau=\theta_K\ge\ell$. Pad any shorter list to $k=K-1$.
As in the earlier proof, take the policy's branch on which
all primary trials fail, preserving adaptation to signals.
On G first bound the replacement error for this arbitrary
list, then optimize its independent probability. This lets
us take the k highest posterior marginals for the upper
bound, even when the original policy exploited correlations.

Every index in $H=\{i:\theta_i>e^{2\epsilon}\tau\}$
strictly outranks every index with $\theta_j\le\tau$ on G.
At most k rows have prior strictly above $\tau$. Hence all
of H must be present in **every** maximizing posterior list.
For list indicators $I_i$ use centers $c_i=1$ on H and
$k/M$ elsewhere. On G,

$$
\sum_i(I_i-c_i)^2=
\frac{k(M-k)}M-|H|(1-k/M)^2.
$$

Write $Z_i=\theta_i(L_i-1)/(1-\theta_i)$. The centered
term vanishes on H, so Cauchy–Schwarz bounds the expectation
of $\mathbf 1_G\sum_i (I_i-c_i)Z_i$ by
$\tau e^{2\epsilon}\sqrt{k(M_0-k)V}/(1-h)$.
The center term has zero unconditional expectation because
$E L_i=1$. Its expectation restricted to G is at most
$\beta M_0h/(1-h)$ since $Z_i\ge-h/(1-h)$ everywhere.
This argument uses unconditional second moments even though
the optimizing list depends on all replies.

The public independent miss probability
$m=\prod_{i\le K}(1-\theta_i)$ is at least
$\exp(-Kh/(1-h))>1/8$ by $Kh/(1-h)<3/2$ and $\log 2>1/2$.
Omitting the last row loses at least $\tau$ in prior hazard.
Use the [hazard comparison](gfn_family_four_adaptive_rank.md#why-the-average-comparison-is-tighter)
with that loss. Dividing the gross probability difference
(adaptive minus public) by $m\tau$ gives an upper bound
$-1+U$, where

$$
\begin{aligned}
 U={}&\frac{e^{2\epsilon}}{1-h}\sqrt{k(M_0-k)V}
 +\frac{M_0 h^2 V}{2\ell(1-u)^2}\\
 &+\beta\left(1+\frac{M_0h}{(1-h)\ell}\right)
 +\frac{8(\beta+R(D)+R(1))}{\ell}.
\end{aligned}
$$

For the larger quota the first term is below .780440 and
all other terms together below .010343. The gross discovery
probability loss from omitting a single test is at least
$2.61\cdot10^{-11}$ for either quota with the stated floors.
The result concerns a trial cap. It leaves the cost of each
test and the possibility of earlier stopping separate.

### Independent checks

Direct interval counts and weighted sums passed 10,240
small checks. Enumerating four-row choices over priors
drawn from $\{0,3,6,7,12\}/32$ tested 2,707 maximizing
lists including 1,094 with fixed high rows. There were 587
tied replies and 1,213 optimizers differing from the initial
order. The good signals change the priors by factors 7/8
and 9/8, with factors 1/2 and 3/2 for the bad-event control.
The calculation checks the centering identity, restoration
of the mean, the hazard inequality and the linear norm bound.
The earlier three-row replay separately exercises dependence.
All numerical inequalities use rational bounds before printing.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_family_four_gate_density.py
~~~

The one-thread M4 run used .29 CPU and .31 elapsed seconds
with 19,709,952 bytes peak resident. No new labels or GPU work.
