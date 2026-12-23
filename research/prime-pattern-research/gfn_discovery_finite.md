# Scoring short Proth windows with conditional period overlaps

## Fixed design · December 21, 2026

Can a multiplier with unusually many later strikes **already
covered** by a first sieve yield more primes in a short window?
The [signed-row test](prime_norm_window_wheel_signedrank.md)
reused the early survival rate, and the [cubic test](gfn_cubic_bands.md)
used an earlier whole-period score across disjoint prime bands.
Here a later prime's strike progression can intersect the actual
earlier exclusion classes unevenly. Measure its residual frequency
conditional on those classes. Apply one fixed product of these
frequencies to all eight members of the multiplier window.
Compare to an ordinary independent-period product and to direct
sieving through the very same later band.

* Use \(N=k2^{n_0+12j}+1\) with \(0\le j<8\). For 2,048 columns
  take \(t=6(2^b+i)+1,\ 0\le i<2048,\ k=t^d\). Fix
  \((n_0,b,d)=(48,18,1)\) for development, (154,19,1)
  for a disjoint Proth holdout, and (260,20,4) for transfer
  to the generalized Fermat family. Reserve (376,21,4)
  for confirmation on passage. All columns, exponents and
  integers are distinct between panels. Use no training.
* Use every odd prime through 31 as the common sieve. For each
  multiplier form the exact bit mask of eligible j in one full
  period P of this wheel. For each prime \(31<q\le257\)
  determine its strike class modulo \(e=\operatorname{ord}_q(4096)\)
  or its absence. Take the fraction of remaining j that strike
  over \(\operatorname{lcm}(P,e)\). Rank by the product of one
  minus the fractions, descending. Compare to using \(1/e\)
  whenever a class exists. Round products to 13 decimal places.
  Use only the coefficient and phases for the score, with no
  individual later divisibility result of a nominated member
  needed in selection. Check this against direct enumeration.
* Select a quarter rounded down within each exponent and use
  common independent tie values from NumPy PCG64 seed
  \(20261221111+n_0\). Compare to those ties alone and to
  those ties after direct sieving through 257 at the same trial
  quotas. If any direct quota cannot be filled, report that
  and reject a cost advantage. Separately rerank the deeper
  survivors with the original score at one quarter of *their*
  size. This second check tests residual information after
  giving the full later sieve to every arm.
* The primary metric is prime count divided by the conditional
  expectation over uniform choices at each exponent.
  Report retained prime fraction, and a 95% interval by
  resampling whole multiplier columns with replacement 1,999
  times. For significance shuffle complete eight-bit prime
  patterns among columns with identical eight-bit eligibility
  masks 999 times, keeping nominations fixed. Include the
  observed sample in the tail. Require at least 1.10× over
  the stratified mean, lower bootstrap endpoint above one and
  one-sided shuffle p at most .025 on both held-out panels,
  both initially and after deep screening. Also require more
  hits per charged CPU second than random and direct screening
  initially, and at least as many primes as direct screening.
  No alternate score can promote a failed test.
* Use the Proth test at base three on every survivor.
  Independently replay every positive with base six and
  a fixed sample of negatives with Python integer powers.
  Verify procedural sieve masks independently and freeze
  decisions before labeling. Include common preparation,
  all scoring, screening, nomination, selected proof tests,
  independent successful replays and the audit cost of
  every rejected candidate. One low-priority M4 thread.
* At physical size analyze the maximum mass that can be
  lost to **any** later prime of period at most 512 after
  a hypothetical 79-bit screen. Use both linear and quartic
  multipliers in an interval shorter than the sieve cutoff.
  With 3.6 million surviving positions per exponent,
  determine the first period where that bound can no
  longer exclude 0.5% enrichment in later survival. Give
  the assumptions for a discovery and proof projection.
  No target-sized powers, accelerator or cloud work.

### Diagnostic after the first evaluation

Initial and deeper rankings gave different results. Without
changing any nominations, check how many of the initially
ranked cells survive the later sieve and their expected
prime count given this survival, separately by exponent.
Check the wheel score by an independent direct calculation
using positive rather than negative powers. Freeze all
original mask digests. Also refine the physical upper
bound. Use \(6(2^{27}+i)+1,\ 0\le i<2^{27}\) and
\(n_0=332192808\) for both d. At that size ask whether
distinct positive t can produce the same fourth power
modulo a prime beyond the screen. Keep the generic bound
for arbitrary t intervals. These extra checks cannot
revive a failed holdout.

## Conditional period calculation

For each odd prime q, a strike is equivalent to
\(k=-2^{-n_0}4096^{-j}\pmod q\). Enumerating this cycle
once maps k to a single residue r of j modulo e when there
is a match. Let A be the set of phases surviving the earlier
wheel, of period \(P=2310\). Write \(g=\gcd(P,e)\). The
Chinese remainder theorem gives a unique compatible phase
modulo \(\operatorname{lcm}(P,e)\) for each \(a\in A\)
with \(a=r\bmod g\). Each a is represented e/g times in
the joint period. Thus the conditional strike probability
for uniform phases is exactly
\[
 \frac{g\,\#\{a\in A:a\equiv r\bmod g\}}{e|A|}.
\]
This is zero for an absent r. Empty A never enters the
choices. Multiplying the complements is a heuristic because
later primes may share phase information. The eight actual
phases also need not realize this frequency.

The [replay](gfn_discovery_finite.py) computes the numerator
by one population count of the intersection of two bit sets.
For the first four active columns of each panel, direct
positive powers through the full earlier period and direct
visit counts on all 44 later progressions reproduced the
scores, 528 prime-column checks. Independently taking gcds
with the two prime products matched both masks at all
49,152 raw positions. Both sieve masks and all five
nomination masks are determined before labels, with
a digest including every control. The second run reproduced
the first run's full digests. No base t was an odd perfect
power of exponent greater than one.

The common base-three label is deterministic. Every k is
odd, \(k<2^n,\ n\ge48,\ N=1\bmod8,\ N=2\bmod3\). For a
prime N both three and six are quadratic nonresidues, so
Euler's criterion gives \(-1\) modulo N at exponent
\((N-1)/2\). Conversely, this residue at either base requires
the order at every prime divisor to be divisible by \(2^n\),
forcing each divisor above \(\sqrt N\). The [Proth
argument](shared.md#why-the-common-chain-could-work) applies
to each cell. GMP at three classified all 27,550 survivors.
Python integer powers at six agreed on all 1,299 positives
and 881 sampled negatives, using columns 0,31,62,… for
the negative checks. The two arithmetic backends share
the same primality theorem.

## Actual prime yield

Here E is the sum by exponent of its nomination count
times its prime fraction. Every prime passes both sieves.
The overlap column gives hits, and the independent column
uses the later-prime frequencies before conditioning on the
wheel. Ties alone select the random arm. Direct screening
uses the identical ties and filled all quotas.

| Panel | Through 31 | Through 257 | Primes | Tests | E | Overlap | Independent | Random | Direct |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Development | 7,490 | 4,855 | 654 | 1,870 | 163.28 | 224 | 219 | 168 | 240 |
| Proth | 7,532 | 4,886 | 331 | 1,880 | 82.61 | 102 | 96 | 94 | 132 |
| Fourth power | 12,528 | 8,528 | 314 | 3,128 | 78.40 | 92 | 89 | 78 | 109 |

Bootstrap resampling holds nomination marks and each
exponent's random nomination fraction fixed, resampling
both numerator and denominator contributions of complete
multipliers. Each shuffle conditions on a whole column's
eligibility mask, so its mean can differ from E. These are
diagnostics under column exchangeability within masks.
Correlation across different multipliers remains possible.

| Panel and common cutoff | Tests | Hits | Recall | Lift | Bootstrap 95% | Shuffle mean | p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Development, 31 | 1,870 | 224 | .343 | 1.372 | 1.197–1.566 | 168.41 | .001 |
| Proth, 31 | 1,880 | 102 | .308 | 1.235 | 1.011–1.465 | 83.58 | .004 |
| Fourth power, 31 | 3,128 | 92 | .293 | 1.173 | .962–1.393 | 78.62 | .052 |
| Development, 257 | 1,211 | 176 | .269 | 1.079 | .908–1.242 | 177.12 | .589 |
| Proth, 257 | 1,217 | 79 | .239 | .958 | .757–1.175 | 82.41 | .711 |
| Fourth power, 257 | 2,130 | 73 | .232 | .931 | .720–1.148 | 73.81 | .610 |

Of the original nominations, 1,546, 1,556 and 2,815
survived through 257. Given those counts separately by
exponent, random selection among deeper survivors predicts
209.17, 105.68 and 103.62 primes. Both held-out results
fall below these expectations. The model missed 229 and 222
held-out primes in the initial selections. The apparent
Proth gain is consistent with avoiding some predictable
later strikes. Direct screening found more primes on each
panel. Retire this score. The reserved fourth-power panel
has no generated labels.

## What short orders can remove at target size

Suppose \(q>2^{79}\) is prime with \(e=\operatorname{ord}_q
(4096)\). Then q divides \(\Phi_e(4096)\). The other
cyclotomic factors of \(4096^e-1\) divide powers with
smaller exponents. The product over the primitive e-th
roots shows \(|\Phi_e(4096)|\le4097^{\varphi(e)}\).
Since \(4097^{1000}<2\cdot4096^{1000}\), the total
number of such primes of order at most H is bounded by
\[
 C(H)=\sum_{e=1}^H\left\lfloor
                \frac{12001\varphi(e)}{79000}\right\rfloor.
\]
At \(H=512\) the result is **11,876**. Each fixed exponent
gives one possible k modulo q. On any t interval shorter
than q this hits at most d columns for \(k=t^d\). Given
3,600,000 already screened positions per exponent, removing
all such hits can multiply later survival density among
chosen positions relative to random by at most
\(3600000/(3600000-dC(H))\). The generic ceilings are
1.003310 and 1.013373 at d=1 and 4. The first H at which
this bound permits 0.5% improvement is 629 and 317,
respectively.

The proposed target-size interval has \(t<2^{31}\).
For distinct positive \(s,t\) in that range neither
\(s^2-t^2\) nor \(s^2+t^2\) vanishes modulo q. Thus
\(s^4\ne t^4\bmod q\), even when fourth powers exceed q.
The stronger **1.003310** bound and threshold 629
apply to both d on this interval. It has \(2^{27}\)
different inputs per exponent before screening. The
chosen exponents put N above \(10^{99999999}\), with
the same deterministic certificate as in the miniature.
Actual survival to 79 bits, eligibility and novelty have
not been verified. The bound concerns only avoiding the
indicated strikes. A prediction of primality among the
remaining cells needs a separate argument.

For a sensitivity use independent first trials and the
same projected screened hazard
\(p=e^\gamma79/332192807\) on both candidate types.
Neither transfer from the ordinary density law nor
independence is established. Borrow the [optimistic
step price](gfn_discovery_ladder.md#exact-checks-and-sensitivity)
of .006480088699308169 T4-seconds for 332,192,807 steps,
giving the rest of each power away. Grant free preparation,
79-bit screening, scoring, discarded inputs, retries,
storage, and audit and pay one more full power for
independent verification. With 13 trials plus replay,
the projected discovery probability is .00055063% at
p and .00055245% at \(1.003309808p\). The work to
reach one half is 1,636,466 tests and 111,628.34
T4-years or 1,631,068 and 111,260.12 T4-years, respectively.
Even a fourfold lift across an exact quarter would still
cost 27,907.17 T4-years at these prices. The middle
scenario supposes all advantage comes from the bounded
short orders, with equal prime prospects after those
events. Together the holdouts and uncertainty warrant
0% saving and 1× credit against the [current full
campaign](gfn_skip_weave.md#campaign-sensitivity).

## Reproduction and resource costs

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_finite.py
~~~

All CPU times below are milliseconds on one Apple M4
thread from the second run. Setup includes generation,
ties and the common sieve. The feature pass forms both
scores together. The arm totals include setup, the
applicable extra computation, nomination, all selected
GMP proof tests and Python replay of every selected
positive. There is no training. These single passes
establish costs at miniature sizes only.

| Panel | Setup | Scores | Direct extension | Overlap tests | Overlap replay | Overlap total | Random total | Direct total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Development | .956 | 8.198 | 1.730 | 4.975 | 2.142 | 17.074 | 7.614 | 10.178 |
| Proth | .679 | 8.321 | 1.593 | 11.616 | 4.124 | 25.443 | 16.000 | 19.385 |
| Fourth power | .749 | 6.505 | 1.578 | 58.264 | 20.170 | 86.760 | 76.033 | 84.052 |

On the two holdouts the score returned 4,009 and 1,060
primes per CPU second against direct screening's 6,809
and 1,297. Full-list label audits added 18.801, 45.994
and 234.228 ms and their independent checks 8.841,
24.115 and 151.761 ms. Direct wheel and algebraic audits
took 40.409, 43.460 and 53.128 ms. The final run including
all controls, bootstraps and shuffles used 1.53 CPU and
1.66 elapsed seconds, peak RSS 68,829,184 bytes. Including
the first run gives 2.97 CPU and 3.21 elapsed seconds.
No GPU or cloud use.

A further study would need a way to evaluate a later
band more cheaply than directly extending the wheel,
or information predicting primes after those same
events are known. Exact overlap counts alone failed
both cost and residual-yield tests.
