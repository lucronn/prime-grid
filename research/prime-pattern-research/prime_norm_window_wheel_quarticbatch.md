# Short releases and a held-out quartic sieve band

## Protocol · December 20, 2026

Test the [20-release TF56 plan](prime_norm_window_wheel_quarticfifo.md)
with its actual 20 starts and lengths, before
claiming any saving at production scale. Freeze all
calendar slots and pricing assumptions. Keep the
original independent-prime and prefix moment models
as assumptions. The new band probes local arithmetic
and exposure at a vastly smaller cutoff.

1. Recreate the native 102-unit widths using the
   original fields. Independently rebuild TF17 and
   advance the sieve to \(2^{18}\) on the entire
   exponent strip, including the unused tail. Use
   the shortest even period of powers of two for
   each prime. For primes above \(256\cdot63\)
   replay the byte filter, with padding followed by
   exact clipping. For smaller primes use ordinary
   residues. Require the TF17 total and every
   schedule prefix to match the previous build.
   Check all 512 TF17 counts against the previous
   histogram during the initial run. Use independent
   ordinary scalar evaluation on a systematic sample
   of the larger periods and require equality of
   complete strike lists.
2. At every release inspect both the prefix and
   the newly added batch. Compare TF18 survivors
   against \(17/18\) times TF17 survivors and the
   ordinary prime product over the new band. Flag
   observed survival below .9 of nominal and report
   the minimum and maximum ratio. As a sharper test
   of equal thinning, compare odd and even exponents,
   the two signs of \(v\) and individual multipliers
   using the same pre-existing cuts. Report signed
   standardized residuals under independent Bernoulli
   thinning as descriptive controls. Evaluate the
   first ten releases separately from the final ten.
   Check whether sign and magnitude of any residual
   recur outside the first ten. Report new prime
   contacts, overlaps and distinct removals.
3. With seed 20261220361 draw two sets of eight
   distinct 55- or 56-bit primes, one set per bit
   width. Time three paired CPU passes of a monolithic
   scan to the final used endpoint and the same scan
   split into 20 releases. Alternate pass order. Verify
   ordered exact hit sets and coarse retention on each
   pair. Check two smaller primes on actual nonempty
   full strips. Compare each median batch price to
   \(10{,}000+.8b\) ns for \(b\) exponents. Include
   the full restart, initial powers, final tests and
   strike extraction in each timer. Keep the 5 ns per
   integer charge for generating primes separate and
   unmeasured. Recompute the calendar at the observed
   median and worst sampled batch times, including
   the scalar reference and all handoffs. Reject a
   universal empirical upper price if any batch median
   exceeds it.
4. No TF56 scan, production powers, GPU or cloud.
   Target below six CPU seconds on one M4 thread.
   Keep the measurement distinct from the survival
   and total-cost extrapolations.

### Before execution

The prime-researcher agent suggests a sharper transfer
test. For release \(j\) with TF17 and TF18 cumulative
counts \(N_j,M_j\), freeze
\(\beta_j=-\log(M_j/N_j)/\log(18/17)\). If this
exponent persisted to TF56 the earlier mean floor
would require
\(\beta_j\le1+\log(1/.9)/\log(56/17)\).
Report the largest value and largest implied positive
slot shortfall. A failure challenges this particular
transfer rule. These projected prefix counts need
not be monotone and supply no prime labels.

Split the new primes at \(\lfloor2^{17.5}\rfloor\).
Measure each half on the same TF17 labels even when
both halves strike. Compare half-band exposure slopes,
the intersection deviation from independent thinning
and the first four bins versus the unused tail. Treat
nested prefixes as a single correlated observation.

For a shuffled-label control permute the second
half-band strike flags independently inside each
disjoint batch, multiplier and parity cell. For
cell size \(n\), half counts \(a,b\) and double
hits \(x\), track the cumulative sum of \(ab/n\)
and \(x\). Use the equal mixture of the agent's
exponential tests with parameters .03, .1, .3
and 1. Flag a deficit of simultaneous hits at
a mixture value of 100 over the first 20 releases.
Also compare actual prefix deficits to a permutation
of the final survivors over all 512 original bins,
using the one-sided terminal-variance martingale
bound. Both tests describe their random controls.

Finally keep the earlier slots, penalty quotas and
time prices fixed and test the updated prefix means
\(.9\cdot18M_j/56\). Report whether the earlier
score still passes and how many reserved slots are
available within 137,839 years on that same clock.

### Follow-up after the first run

The first 10 versus final 10 releases shared 35 of
41 residual signs at the combined new band. The
largest positive residual in each half was \(v=-47\).
Both halves used identical prime divisors. To test
transfer, rank the 41 values by survival relative
to the common TF17 denominator in A on releases
1–10. Take the four highest ratios, with lower
signed \(v\) breaking ties. Test B alone, ignoring
A strikes, on releases 11–20. Compare against B on
the entire corresponding TF17 list and report the
weighted relative yield, the discovery set's rank
correlation with the test set and the number of
centered signs that repeat. Use an exact permutation
control over the \(\binom{41}{4}\) quartets for
the weighted test yield. Require a one-sided tail
below .01 and a positive gain to advance the ranker.
This test is exploratory because the joint A and B
totals were used in choosing the question. A final
confirmation would require a fresh band. No transfer
of survivor enrichment to prime enrichment.

Repeat the measurements with the same samples. Also
reprice the observed median and worst scan plus a
full additional 10 microseconds per prime for emission,
marking and other unmeasured work. Retain the original
paired results. Include the 2.5 ns scalar sensitivity
on the frozen schedule.

## Results

Every prefix cleared its prespecified TF18 supply
floor. The same-prime multiplier pattern weakened
substantially when the test also changed primes.
The four highest training multipliers gave only
.0428% extra survivors on the separate band. Their
permutation tail of .1523 fails the .01 criterion.
The short-batch M4 medians all fit the projected
scan allowance, with several individual overruns.
No target prime labels were obtained.

### Independent period census

The [counter](prime_norm_window_wheel_quarticbatch.c)
uses the previous [byte kernel](prime_norm_window_wheel_quarticstrip.c)
over exactly one even period per prime, rounded up
to 16 sites for evaluation. Discard padded hits
before repeating the exact strikes up to each
multiplier's field limit. For small primes use the
ordinary modular recurrence with every admissible
representative of \(v\). The shortest even period
is \(2\operatorname{ord}_p(4)\). Each parity visits
a coset of the subgroup generated by four exactly
once, hence each multiplier has at most eight hits
per period by the degree-four root bound.

The census used 1,941,786,170 period positions and
162,222 padded positions. All 83 sampled scalar
period replays agreed on complete strike sequences.
The full 512 TF17 counts agreed with the earlier
histogram. Through TF17 there were 131,278,519 raw
contacts over eligible prefixes. The two subsequent
halves generated 2,062,123 and 2,007,939 contacts
before accounting for earlier exclusions and repeats.
The new primes are in
\(A=(131072,185363]\), \(B=(185363,262144]\).
All four columns condition on the same TF17 labels.

| Population | TF17 | Survive A | Survive B | Survive both |
|---|---:|---:|---:|---:|
| First four bins | 102,150 | 99,267 | 99,354 | 96,550 |
| All 20 releases | 9,785,671 | 9,509,542 | 9,517,265 | 9,248,679 |
| Unused tail | 1,124,059 | 1,092,028 | 1,093,354 | 1,062,186 |
| Whole strip | 10,909,730 | 10,601,570 | 10,610,619 | 10,310,865 |

There were 598,865 distinct removals and 8,406
labels struck by both halves. The total survival
fraction was .94510726 versus .94444444 at \(17/18\)
and .94455482 for the ordinary prime product.
The excesses were 7,231 and 6,027 positions.
Relative to \(17/18\), the 20 prefix ratios ranged
from 1.0002025 at release 3 to 1.0009118 at 6.
The disjoint increments ranged from .9997687 at 3
to 1.0017713 at 5. Neither crossed the .90 floor.
The two consecutive half-band slopes were .98846
and .98697. The largest prefix slope .99646
fell below 1.08838, with zero projected quota
shortfall in the constant-slope sensitivity.

The [frozen-queue replay](prime_norm_window_wheel_quarticbatch.py)
uses the actual TF18 exposures in place of the
TF17 extrapolation, retaining the further .90
mean factor and variance multiple 100. The bound
on discovery probability at 2,351,260 slots moves
from .500000078 to .500007104. At the old clocks
2,359,415 slots fit in 137,839 years with .501200336
under the updated law. These are projections about
the remaining 38 levels of screening. The observed
single level cannot establish the TF56 distribution.

### Dependence and ranking controls

Relative to independent thinning at \(17/18\),
even/odd residuals in standard-deviation units were
+3.63/+3.17 on the first ten releases and +7.00/+4.21
on the next ten. For negative/positive multipliers
they were +4.27/+2.54 and +7.94/+3.32 respectively.
Of 41 multipliers, 35 retained their residual sign.
The largest positive residual in both halves was
\(v=-47\), at +4.08 and +6.99. These numbers
describe departures from the chosen reference.
Repeated phases can induce dependence between
the two exponent ranges.

To break the shared-prime effect, the top four
A survival ratios on the first ten batches selected
\(-23,17,25,-61\). On B alone in the next ten
batches their ranks were 17, 7, 9 and 32.
The cross-band rank correlation was .2411 and
25 of 41 centered signs repeated. The four yielded
487,154 of 500,685 positions, versus 7,083,690
of 7,283,560 over all multipliers, a ratio of
1.000428. Of the 101,270 possible quartets,
15,423 met or exceeded this. The two ranks of
\(-47\) were 7 and 2. Further ranking would need
a fresh prime band and a mathematical explanation
of transfer. No evidence here supports prime-yield
enrichment after all sieving.

For the cell shuffle let \(a,b\) count strikes from
the two halves among \(n\) TF17 labels in a fixed
batch, multiplier and parity cell. A random
permutation of B yields a hypergeometric overlap
with mean \(ab/n\) and variance
\(ab(n-a)(n-b)/(n^2(n-1))\) for \(n>1\).
The first 20 batches gave 7,543 overlaps versus
7,572.76 expected, standard deviation 84.59.
Write \(M,X\) for cumulative expected and actual
overlaps. Sampling without replacement bounds the
negative exponential moment by the corresponding
binomial moment. Thus
\(\exp((1-e^{-\theta})M-\theta X)\)
is a nonnegative supermartingale at cell boundaries
under independent cell permutations. Its equal
mixture over the four fixed parameters peaked at
.50463 over releases, far below 100.

For the whole-strip permutation, let \(N\) be total
TF17 supply, \(p\) the final survival fraction and
\(M_j\) survivors among the first \(N_j\).
Conditioning on the flags seen so far makes
\(Z_j=(pN_j-M_j)/(N-N_j)\) a martingale by the
remaining proportion rule. Its terminal variance is
\(V=p(1-p)N_{20}/((N-1)(N-N_{20}))\).
Stopping at the first threshold crossing gives
\(\Pr(\max Z_j\ge b)\le V/(V+b^2)\) for \(b>0\)
by the stopped second moment and Cantelli. The
observed maximum .00002046 gives only .98999.
Both shuffle models are artificial controls.

A deterministic alternative from the prime-researcher
agent explains why common phases deserve attention.
For \(y=(-2)^a\), the strike polynomial becomes
\(y^4+s_v y^3+vy^2+1\) where \(s_v=-v\bmod3\)
is chosen in \(\{\pm1\}\). For two primes take
periods \(d,e\) of \(-2\), with at most four
striking indices per multiplier per period. For
a fixed exponent gap let \(C\) be the count of
pairs compatible modulo \(g=\gcd(d,e)\) after
the shift. Each compatible pair yields a progression
of period \(de/g\). The simultaneous density is
\(gC/(de)\), and on any strip of length \(L\)
the joint count differs from \(LgC/(de)\) by at
most \(C\le16\). This exact statement concerns
raw pairs, before conditioning on all earlier primes.

### Physical short scans

The original high pilot used 24 pairs per bit width.
All split hit lists and coarse retention counts agreed
with their contiguous scans. The scalar lists also
matched. The two smaller complete controls gave 469
and 391 strikes at primes 131,213 and 131,221. The
high samples gave zero natural hits. The maximal
ratio compares each of 20 batch medians to its
\(10000+.8b\) ns budget.

| Run and prime bits | Scalar ms | Contiguous ms | Split ms | Median scalar/split | Maximum median ratio |
|---|---:|---:|---:|---:|---:|
| First, 55 | 4.1110 | 1.1435 | 1.1655 | 3.536× | .7792 |
| First, 56 | 4.2200 | 1.1580 | 1.2025 | 3.547× | .8097 |
| Repeat, 55 | 4.2675 | 1.1870 | 1.2350 | 3.479× | .8184 |
| Repeat, 56 | 4.2885 | 1.1910 | 1.2420 | 3.477× | .8184 |

The original 55- and 56-bit median batch times
project to 136,690 and 136,751 years, retaining
prime generation at 5 ns per integer. Taking each
batch's maximum across the sampled passes gives
136,932 and 136,993 years. Two 56-bit batch maxima
exceeded the allowance. On repeat, eight 55-bit and
four 56-bit batch maxima exceeded it. Charging the
full additional 10 microseconds per prime on top
of the measured repeat scans gives 137,416 and
137,386 years at median prices and 141,273 and
140,193 at per-batch maxima. The frozen schedule
at the previous scalar sensitivity of 2.5 ns gives
272,357 years. These results include the earlier
fixed reserve and deterministic replay. The
microbenchmarks omit production prime generation,
emission, marking and full GPU arithmetic. The
small lead over the [direct estimate](prime_norm_window_queueprice.md)
remains sensitive to unmeasured costs.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -O3 -Wall -Wextra -Werror -std=c11 prime_norm_window_wheel_quarticbatch.c -o /tmp/prime_norm_window_wheel_quarticbatch
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u prime_norm_window_wheel_quarticbatch.py
~~~

One build and two full runs took 4.96 CPU and
5.19 wall seconds on a low-priority M4 thread,
peak RSS 68,747,264 bytes. No production-depth
sieve, target powers, GPU or cloud. Next separate
prime-specific root counts from the fraction of
roots reached by the exponent orbit, and test if
either contribution predicts a fresh band.
