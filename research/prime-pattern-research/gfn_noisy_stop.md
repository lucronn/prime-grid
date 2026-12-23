# How much noise can a cheap primality predictor tolerate?

## Protocol before pricing · December 21, 2026

Rejecting on the first adverse bit required extremely accurate
positive labels in the [XOR study](gfn_pooled_bits.md). Test a
sequential likelihood ratio instead. Keep the 3,271,642 measured
44-bit survivors, nominal and .99 high-height marginal p, gross
goal .504091771761 and one final full test with replay. Assume
independent flags and fresh independent observations conditional
on them. A reply of one has probability .5 on a composite and
a = .10 or .20 on a prime. Answers here concern single candidates.

* Use a likelihood ratio starting at one, multiplied by 2a on
  one and 2(1−a) on zero. Admit at the first crossing of
  \(2^{44}\). Abandon a row at or below a lower threshold
  or after 640 probes. Look for adjacent lower thresholds in
  [.005,.5] bracketing the required prime recall. Randomize
  independently between them with a 32-bit uniform draw. Pay
  a probability allowance of .000002 above the gross target
  before charging false admissions and excess cost. Reserve
  a deterministic total probe cap by Bernstein with exponent
  16 on the sum over all rows.
* Compare with every adaptive schedule of single-row probes,
  including switching, retesting and choosing which row gets
  the full verdict. On the all-composite path use the product
  likelihood of misses, convexity, and a finite-horizon
  Bellman lower bound on the log cost. Allow arbitrary later
  work by setting the potential to zero after 640 probes.
  Choose the penalty per query from the slope between the
  two adjacent plans. Target a gap below 2% in calls. Compare
  against the limit from relative entropy alone.
* Use exact path counts, directed rounding for probabilities
  and independent numerical checks. Verify the proposed rules
  by exhaustive short paths and the lower bound on tiny
  adaptive trees. Check time per call at the two paired prices.
  Retain the long campaign estimates. This measures what
  would be sufficient for a hypothetical indicator. It
  cannot establish the existence of informative replies.

### Fixed observation counts after the adaptive calculation

The adaptive upper and lower limits differ by less than .34%.
Test whether this small gap leaves a substantial advantage over
giving candidates a fixed number of observations. Hold all
prices, priors, accuracy and the one winning proof fixed.

For the same number of queries on every row, choose the
largest posterior, breaking ties by row index. Bracket the
smallest passing number by exact binomial probabilities and
the largest of the M posteriors. As a separate lower bound
allow arbitrary unequal numbers chosen before the replies.
Use a clipped log-likelihood potential with clip levels
.01, .02, .04, .08 and .16, and a per-call upper envelope
through 256 observations with an analytic tail. Check on tiny
exhaustive examples. Require at least a fivefold reduction
in worst-case calls against the lower bound at both noise
levels. Include the dependence on a nonzero cost per probe.

## Measured calculation and scope

An adaptive stop rule reduces the **modeled number of binary
observations by at least 88.23%** in all four cases. It
comes within .34% of a lower bound for any adaptive choice
of which individual row to observe. This is a calculation
under an assumed signal. The actual grid has supplied
the candidate count. The indicator, its error rates and
the independence of its successive answers remain unverified.

| a | Density | Any fixed allocation needs at least | Adaptive lower bound | Adaptive hard cap | Minimum call ratio |
| ---: | ---: | ---: | ---: | ---: | ---: |
| .10 | 1 | 158,948,888 | 16,356,201 | 16,410,388 | 9.6858× |
| .10 | .99 | 160,649,654 | 16,919,649 | 16,975,295 | 9.4637× |
| .20 | 1 | 318,073,446 | 35,959,290 | 36,073,470 | 8.8173× |
| .20 | .99 | 321,499,020 | 37,693,181 | 37,812,943 | 8.5023× |

The [executable selector](gfn_noisy_stop.py) takes a probe
callback and a stream of candidates. A positive nomination
must still go through the [deterministic proof and independent
replay](gfn_late_window.md#one-independently-verified-winner).
An ignored or abandoned candidate remains unresolved.

## Constructing the rule

At step n with j ones the likelihood ratio is
\(L_{nj}=(2a)^j[2(1-a)]^{n-j}\). Draw a fresh 32-bit
uniform integer on each row. For a draw below the listed
threshold, reject only if the likelihood falls **strictly**
below the lower boundary. Otherwise include equality.
Always nominate at or above \(2^{44}\). At 640 replies
abandon if still undecided. End the entire search at
nomination, list exhaustion or the call limit.

| a | Density | Boundary (n, j) | Strict draws out of 2³² | Mean calls on composite | Prime recall |
| ---: | ---: | ---: | ---: | ---: | ---: |
| .10 | 1 | 1, 1 | 3,902,071,048 | 4.999682 | .911469 |
| .10 | .99 | 23, 7 | 2,905,494,587 | 5.171931 | .920676 |
| .20 | 1 | 25, 10 | 2,256,230,428 | 10.991688 | .911469 |
| .20 | .99 | 10, 5 | 1,100,251,809 | 11.521702 | .920676 |

Let \(M=3271642,\ q=1-p,\ G=.504091771761\).
Use the [44-bit upper-height calibration](gfn_size_conditioning.py)
for p. Given the iid flags, and with fresh random choices
and independent probes, the chance of at least one accepted
prime among all virtual walks is \(1-(1-pR)^M\), with
R the per-prime recall. Pick successive attainable cutoffs
bracketing \(R_*=[1-(1-G-.000002)^{1/M}]/p\).
The more expensive boundary's mixing weight is rounded
up to a multiple of \(2^{-32}\). The neighboring cutoffs
give exactly the two possible treatments of equality.

Compute the counts of prefixes reaching each node by addition
from the previous level. On termination a path contributes
\(2^{-n}\) to its composite probability and \(2^{-n}L_{nj}\)
to its probability under a prime. Summing over all paths gives
both probability totals exactly one. The independent false
admission probability f per composite is below
\(4.21\cdot10^{-14}\) in all cases. Since every admitted
path has likelihood at least \(2^{44}\), one also has
\(f\le2^{-44}\).

For the time cap let m and s be the first and second raw
moments of a composite's call count. With \(H=640\), a
virtual walk has mean at most \(m+pH\), variance at most
\(v=s+pH^2-(qm)^2\), and length at most H. At \(z=16\)
reserve
\[
       T=\left\lceil M(m+pH)+\sqrt{2Mvz}+2Hz/3\right\rceil .
\]
Bernstein bounds overflow by \(e^{-z}\) even on the sum
over the entire list. This funds the actual prefix as
well. The resulting gross floor
\(1-(1-pR)^M-Mf-e^{-z}\) is at least .5040935215.
After the [short-list debit](gfn_single_tag.md#annual-sensitivity-for-one-deterministic-proof)
of .0040042001 the floor exceeds .50008932. Prime recall
here is for a row run to termination. A real policy that
terminates after success need not reach every other prime.

## A lower bound for any adaptive schedule

Let \(P_0\) be the reference experiment with all fair answers.
Write \(L_i\) for the final likelihood ratio at row i. A
policy may interleave rows, keep partial walks, use randomness,
and nominate at most one row J. Give it a free nominee if
it would end without one. On each transcript, the choices
of which query to make are fixed. Under a specified set of
prime flags, the likelihood factorizes over the queried
rows. Summing over all label sets missing J gives the
exact failure probability
\[
     F=q^M E_0\exp\left(\sum_{i\ne J} g(L_i)\right),
     \qquad g(x)=\log(1+px/q).
\]
Adaptive allocation still permits this identity. It needs
the conditional independence law for replies and labels.

For \(\lambda>0\) form the following one-row potential
with r steps left in its accounting horizon:
\[
 V_0(x)=0,\qquad V_r(x)=
 \min\left(x,\lambda+
 \tfrac12[V_{r-1}(2ax)+V_{r-1}(2(1-a)x)]\right).
\]
It satisfies \(0\le V_r(x)\le\min(x,r\lambda)\).
At each query decrease only that row's remaining horizon
to a minimum of zero. Its conditional expected decrease in
potential is at most \(\lambda\) under \(P_0\), even if
more than H queries are made. Put \(B=H\lambda\) and
\(\eta=g(B)/B\). Concavity gives \(g(x)\ge\eta V_r(x)\)
on the whole nonnegative axis. The final nominee's
potential costs at most B. Jensen therefore gives for
any hard query budget t
\[
   \log F\ \ge\ M\log q+
        \eta\left[M V_H(1)-\lambda t-B\right].
\]
Choose the slope \(\lambda\) of the gain in prime recall
per extra expected composite call between the two rules
used for mixing. Any positive value is valid. Round this
slope, the likelihood obstacle and every Bellman update
down to units of \(2^{-64}\). These choices preserve the
one-step inequality. Solve for the least possible integer
t using \(F\le1-G\). The four ceilings in the results table
come from this relaxation.

The relative entropy comparison uses
\(D=-\tfrac12\log[4a(1-a)]\).
Then \(E_0\sum_i\log L_i\ge-Dt\).
Each \(L_i\) is a mean-one martingale at bounded time,
so \(E_0\log L_J\le\log M\). Jensen on the remaining
\(M-1\) terms with the convex function \(g(e^x)\)
gives
\[
  \log F\ge M\log q+(M-1)
      g\left(\exp[(-Dt-\log M)/(M-1)]\right).
\]
In table order this requires at least 15,526,936,
16,230,170, 35,544,638 and 37,154,497 calls.

## The fixed comparison

For any counts chosen before the answers, even randomized
and unequal, cap each term g at C, with \(C>g(1)=-\log q\).
The largest possible mean decrease per call is bounded by
\[
 d_C=\sup_{n\ge1}
   \frac{g(1)-E_0\min(C,g(L_n))}{n} .
\]
The final choice can remove at most C. Applying Jensen
to the same failure identity gives
\(\log F\ge-C-td_C\). Sum the exact fair binomial weights
through 256 and bound the remaining ratios by \(g(1)/257\).
The strongest tested bound uses \(C=.04\) in all four
cases. The independent calculation put the maximizing
counts at 45 and 89 at the two respective noise levels.
This permits arbitrary final processing of the replies
and full knowledge of the true error mechanism.

For uniform n the largest posterior is attained at the
minimum count of ones. Let \(S_j\) be the marginal
probability of at least j ones. The exact hit probability
is
\[
    \sum_{j=0}^n (S_j^M-S_{j+1}^M)
                   \frac{pL_{nj}}{q+pL_{nj}} .
\]
Tied rows have the same posterior. Extra replies can be
ignored, so the optimum cannot decrease. For the four
cases in table order the first passing n is 53, 54, 106
and 107. The success probabilities at \(n-1\) are
.500728, .501718, .503903 and .502347. At n they are
.505206, .505694, .505839 and .504177.

## Cost and sensitivity to persistent errors

Here the per-call time includes acquisition, generation,
preparation beyond setup, selection, and any additional
validation. The [short-list tariff](gfn_pooled_bits.md#cost-at-the-earlier-paired-prices)
charges 5,213,728.437 or 5,491,039.394 seconds separately
for setup, one verdict, eight retries and independent
confirmation. The following amounts are budget thresholds.
No physical predictor timing was measured.

| a | Density | Seconds/call at 1 T4-year, earlier | Slower | Slower at 10 T4-years | Fixed/adaptive total time at 1 s/call, slower |
| ---: | ---: | ---: | ---: | ---: | ---: |
| .10 | 1 | 1.605317 | 1.588418 | 18.895651 | ≥7.508× |
| .10 | .99 | 1.551895 | 1.535559 | 18.266838 | ≥7.395× |
| .20 | 1 | .730284 | .722596 | 8.595928 | ≥7.784× |
| .20 | .99 | .696689 | .689356 | 8.200498 | ≥7.551× |

For an additional price sensitivity charge the entire
[earlier screen and fixed reserves](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
of 1,953.681937 and 119.125625 T4-years on top of the
slower proof bill. Even using the .99 caps, the available
seconds per call for half the 112,353.622917 T4-year
historical total are 100,580 and 45,153 rounded down.
For one tenth of that total they are **17,033 and 7,646**
respectively. This transfers a monetary allowance only.
The high-height iid prior, predictor performance and
short-list reliability law require separate validation.

As a stress test let a fraction \(\delta\) of composites
independently receive exactly the same distribution of
all possible replies as primes. Even revealing which rows
are prime-like leaves the single-verdict success ceiling
\[
       \frac{p}{b}\left[1-(1-b)^M\right],
       \qquad b=p+q\delta .
\]
Conditional on a nonempty prime-like set all its members
have posterior p/b. Under this assumption, at the .99
density a fraction above **3.969567 × 10⁻⁸** defeats the
gross target, regardless of query count. The nominal limit
lies between 4.4559642 and 4.4559643 × 10⁻⁸. A hypothetical
zero-event binomial validation at one-sided 95% would
need 75,467,483 or 67,229,719 independent labelled
composites respectively, assuming this persistent class
could be recognized exactly. A small test of average
classification accuracy cannot certify such a tail.

## Reproduction and decision

The [driver](gfn_noisy_stop.py) implements the row selection
rule in `nominate`. It takes the rate in tenths and the exact
lower likelihood from the boundary pair, with the integer
draw cutoff and call cap in the tables. It returns the
candidate or an empty result along with the actual number
of calls. The caller must supply the source of evidence.
Use the [probe environment](gfn_ring_probe.md#resources-and-reproduction)
to replay the calculation locally.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_noisy_stop.py
~~~

There were 2,040 exact one-row paths, both equality
decisions with hard cutoff tests, 65,536 adaptive trees
and 2,730 fixed comparisons. Independent forward counts,
a 62-digit Bellman calculation and a separate tied-posterior
and clipping calculation agreed on all four integer caps,
necessary counts and fixed thresholds. The final M4 run
used 2.55 CPU / 2.58 wall seconds. Including the initial
adaptive, fixed and selector runs gives 9.58 CPU seconds,
peak 79,642,624 bytes. Independent replays and the pilot
used 2.90 CPU seconds. No cloud or accelerator work.

The missing operation is a cheap source of fresh evidence.
The next experiment should try to falsify that independence
on known composites before treating many replies as separate
information. The practical estimates remain 112,353.623
historical and 113,261.547 replicated T4-years at .500088250031,
including recovery, screening, proof, audit and replay.
