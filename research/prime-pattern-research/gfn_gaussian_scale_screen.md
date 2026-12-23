# A physical split screen on the rational-scale grid

## Protocol before any parent strikes · December 21, 2026

Use the [selected scale grid](gfn_gaussian_scale.md)
with h=9, rational cutoff 113 and Gaussian cutoff
197. No changes to the grid after inspecting the
labels. Orient each Gaussian point modulo units as
\(x+iy,\ x,y>0\), assign its plus label, and place
the conjugate immediately adjacent. Use scale-major
order and the saved axis hash. The prime-researcher
was asked to replicate the 32-bit control independently.

* Run the actual common power plan at every split
  prime below \(2^{36}\), check its outputs against
  direct powers, and require sign recovery on both
  sides. Keep the 32-bit checkpoint. Save first-hit
  SHA-256, little-endian uint16, one-based position
  among ascending split primes and zero for survivors.
  Require direct two-coordinate agreement on 512
  uniform distinct raw labels, Python 3.12
  Random(20261221629), including the first hit.
  Check the necessary inert condition at every inert
  position through 36 bits and verify any matches
  by direct evaluation. The main inventory and
  projection use only split removal. Inert screening
  may be deferred to the deterministic proof.
* Test supply on this fixed 5,760,000-label population.
  Use fresh independent higher lifts conditional on
  rational parities as in the [parity study](gfn_gaussian_parity.md).
  Use the previous harmonic proposals, with the
  additional one-sided upper cut \(H\le1.73\) at
  log risk −14 and the existing 1.6 lower cut.
  Keep the previous \(\sum 1/u^2\) bound. Check
  the pair argument on small complete cyclic groups.
  Bound covariance using the actual post-36-bit
  counts per norm and per conjugate pair. Require a
  Cantelli shortfall probability below .001 for J
  including sampling allowances and below .005 at
  the .99-density count 1,586,320. Also report at
  least 1,654,046 and 1,670,831 available, the
  pre-omission targets in the previous campaign.
* To assess any price margin, calculate both the
  common per-job independent prime probability needed
  to cover the supply debit at .50 and a conditional
  comparison with \(e^{\gamma}(83+\log_2(5/4))/
  \log_2 N\). Charge the full proof and replay
  sensitivities and determine the allowable increase
  in mixed-step time or loss of prime density before
  break-even. Neither prime density nor hardware
  efficiency follows from the shallow counts.

## Actual split and inert positions

For \(q=1+4mk\) prime and \(j^2=-1\bmod q\), set
\[
 L_D=-j2^{-hm/2}D^{-m},\qquad R_\gamma=(a+bj)^m.
\]
Here all axes are invertible because the smallest q
is 167,772,161 and all their prime factors are
smaller. A match \(R_\gamma=L_D\) strikes the plus
label of that orientation. A match \(R_\gamma=-L_D\)
strikes the adjacent conjugate's plus label. These
cover both projections of \(F\gamma^m+i\) modulo q.
Use every match in an equal-key chain. The [replay](gfn_gaussian_scale_screen.py)
computed the full graphs, checking all 1,502,400
keys independently with GMP powers. The direct control
at 512 random cells used Gaussian doubling on both
coordinates. All first positions agreed including
126 cells with a strike.

| Cutoff | Split primes | Incidences | Distinct composites | Unresolved |
| ---: | ---: | ---: | ---: | ---: |
| 32 bits | 24 | 883,464 | 823,651 | 4,936,349 |
| 36 bits | 313 | 1,495,964 | 1,321,405 | 4,438,595 |

The two first-position hashes in cutoff order are

~~~text
da7baa9b0507f830783c88dec2ac73f8986383ca3646bb9cd84ff6cbdad5c1c1
4939ba7f5d495b9fcf43f7ba44a59092a74b25207002674dbd3b058ee1b50bf5
~~~

An independent prime-researcher constructed the
[axes](gfn_gaussian_scale.md#why-the-grid-is-large-and-distinct)
by subset multiplication and an alternative scale
sieve. Direct powers of \((1+j)^h\gamma\) against
inverse scale powers reproduced all 32-bit counts
and the first hash. The 36-bit result has a direct
sample check and complete scalar key comparison.

For an inert prime divisor q the entire Gaussian
element vanishes in the residue field, so
\(\pi^m=-i,\ q^2\mid N\) and its order gives
\(q=2mk-1\). Frobenius conjugation then implies
\(K=\pi^{q+1}=(-1)^k\bmod q\). The 669 inert
positions below \(2^{36}\) gave zero necessary matches
on the entire grid. Grouping by the 100 distinct G
sufficed. No inert position received a removal credit.

A further exact option covers all inert primes at
once. Any one of them divides \(K^2-1\), so test
\(\gcd(N,K^2-1)=\gcd(2+2\sigma FT,K^2-1)\)
using short modular powers. A nonunit value is a
proper divisor since \(K^2-1<N\). For both signs
at once work modulo \(K\pm1\), where \(\pi^2\)
has norm one. Iterate \(x\mapsto 2x^2-1\) on
\(\Re(\pi^2)\) for \(\log_2m-1\) steps to obtain
\(\Re(\pi^m)\). Only a nonunit gcd with that real
part can strike. Confirm the sign by direct modular
evaluation. A separate check on 3,120 unsigned
small rows matched both real parts, all 102 nonunit
gcd incidences and 89 inert factor occurrences.
An Euler pass already forces all prime divisors to
be one modulo four, so this optional deep inert
screen is omitted from the projected schedule.

## The dependence calculation

Use true split primes from \(k=4096\) to
\(k<5\cdot2^{57}\), \(u=4k\). Fix the rational
quadratic characters at each q and the ramified
generator's power. Model a rational prime's m-th
power index by \(r=e+2t\bmod u\), with fixed parity
e and a fresh uniform t modulo \(u/2\). At a split
rational prime its two factors have indices x and
\(r-x\) with x fresh uniform modulo u. Take all
choices independent across primes and positions.
This is the [conditional parity model](gfn_gaussian_parity.md#a-model-with-the-correct-norm-parities).
The 36-bit history is fixed throughout.

Write \(\theta\) for the signed split-exponent
vector of the primitive direction, with entries
0 or ±1. Let d denote the vector of odd rational
exponents of D. Up to fixed shifts the two projections
are the following linear forms, using positive and
negative parts of \(\theta\).
\[
 L=\theta\cdot x+(d+\theta_-)\cdot r,\qquad
 L'=-\theta\cdot x+(d+\theta_+)\cdot r .
\]
Every form has a unit coefficient so a single strike
has probability \(1/u\). In a pair of forms with
nonparallel angles, condition on all r. Different
supports have a two-column minor of magnitude one.
The same support with nonparallel signs has a minor
of magnitude two, hence simultaneous probability
at most \(2/u^2\). This follows by solving with a
unit coefficient first, then solving one scalar
congruence. Equal support here means equal norm.

For parallel angles subtract or add the forms to
eliminate x. With equal orientations the residual
coefficient vector on r is \(d-d'\). For distinct
scales this is nonzero, because the scale ratio
is strictly between one half and two and cannot be
a nontrivial power of two. For the same scale and
distinct labels coincident forms have opposite
targets and give zero joint probability. With
opposite angles the sum has coefficients
\(d+d'+|\theta|\), nonzero also for one label's
two projections. A nonzero component in either
case has magnitude at most 34 since \(K<2^{81}\),
all odd primes used are at least five, and both
scales are below \(2^{22}\). The parity constraint
on r costs at most twice this magnitude. Thus the
parallel upper bound is \(68/u^2\). Denote the
applicable pair coefficient 1, 2 or 68 by B.

At one q, set \(x_0=1/u\). Each label has survival
\(p_i=1-2x_0+a_i x_0^2,\ 0\le a_i\le68\).
By Bonferroni on four strikes, two distinct labels
survive together with probability at most
\(1-4x_0+(a_i+a_j+4B)x_0^2\). The excess relative
to \(p_i p_j\) is at most
\[
 x_0^2[4(B-1)+272/16384]/(1-2/16384)^2.
\]
This uses the diagonal intersections explicitly and
allows either sign to be struck. The parent checked
704 small cyclic laws. The independent check tested
336 marginals, 13,440 cross intersections and 3,360
joint bounds at four cyclic orders including parity
translations and angles with repeated factors.

## Late survivor projection

Use the [harmonic pilot](gfn_gaussian_dependence.md#late-marginal)
with 18,140 occurrences in 524,288 proposals. The
one-sided KL log risk against \(H\ge1.73\) is
−15.903032, with \(H=\sum 1/k\). Retain the lower
bound 1.6 and the [inverse-square ceiling](gfn_gaussian_parity.md#survival-with-dependent-orientations)
\(S_2=\sum 1/u^2\le.000001578348\). Over all late
q, survival lies between
\[
 s_0=\exp[-1.73/2-2S_2/(1-2/16384)]
 \quad\text{and}\quad
 \exp[-.8+68 S_2]<.45 .
\]
The lower bound follows by summing
\(\log(1-2x_0)\ge-2x_0-2x_0^2/(1-2x_0)\).
Use the ceiling for \(S_2\) in both expressions,
giving .4210502233 and .4493771922. These are
conditional probabilities in the lift model.

For \(n=4438595\) retained labels, counting ordered
distinct pairs within a conjugate pair of columns
gives \(P=16414274970\). Grouping by norm gives
\(C=224121413578\). The total excess coefficient is
\(E=67P+C-P\). The product of per-position relative
bounds minus one is at most 1.001 times the sum of
their excesses, since even at B=68 the exponential
of the sum is below 1.001. For the final count X,
\[
 EX\ge ns_0,\qquad
 \operatorname{Var}X\le n/4+
 \frac{.45^2\cdot1.001 S_2}{(1-2/16384)^2}
 \left(4E+\frac{272n(n-1)}{16384}\right).
\]
The lower mean is 1,868,871.4160, the variance
ceiling 2,887,937.716 and standard deviation ceiling
1,699.394. The prime-researcher separately reproduced
the arithmetic from the three census totals.

| Jobs required | Cantelli upper shortfall including harmonic allowances |
| ---: | ---: |
| 1,570,382 | .000035795 |
| 1,586,320 | .000039554 |
| 1,654,046 | .000065955 |
| 1,670,831 | .000077011 |

Each row uses \(V/(V+(ns_0-J)^2)\) plus .00000255
and \(e^{-14}\). The first two tests meet their
declared gates. The larger two are sensitivity
checks. No deep prime labels were obtained.

## First price diagnostic

With only the supply debit, the common independent
rate needed to reach .500088250031 is
\(4.41545526423\cdot10^{-7}\) per delivered job.
The conventional \(e^{\gamma_{\rm E}}(83+\log_2(5/4))
/332911991\) gives \(4.45770629943\cdot10^{-7}\),
so the required fraction of that benchmark is
.990521799. The corresponding supply-only score
is .503393963. At the preliminary prices the
mixed-step margins are .472168% / .499486%.
Spending the entire margin on initial jobs while
giving away all extra setup and retry costs allows
7,002 / 7,402 more, giving optimistic density floors
.986125 / .985875. The [calibrated comparison](gfn_gaussian_scale_price.md)
also charges execution and witness risk.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_gaussian_scale_screen.py
~~~

Two full low-priority M4 runs took 5.44 CPU / 5.64
wall seconds combined, peak RSS 98,222,080 bytes.
The independent 32-bit replay, cyclic law checks
and small inert controls together took 2.05 CPU /
7.47 wall seconds, peak RSS 41,582,592 bytes.
No GPU, cloud resources or target primality tests.
