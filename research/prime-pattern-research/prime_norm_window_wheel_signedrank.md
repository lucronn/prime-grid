# Can the survival rate of a signed row predict its surviving primes?

## Frozen design · December 20, 2026

Before generating labels, use a single positive-direction score.
For \(N=2^{2r}+u2^r+1\), measure the fraction surviving division
by every prime through \(2^{17}\) among algebraically eligible
exponents with the same signed \(u\) and \(r\bmod12\), in the
12,288 positions starting at 166,096,404. This gives 1,024
exponents per phase before exclusions. Hypothesis: a higher
density of survivors predicts more primes **among survivors**.
An ordinary uniform-residue model predicts that conditioning on
the wheel already consumes the benefit. Use no labels from the
profile. Estimate the cost even if the predictor fails.

1. Primary panel \(64\le r<192,\ u=3,9,\ldots,225\).
   Transfer \(192\le r<320,\ u=-231,-237,\ldots,-453\).
   The two panels share neither signed magnitudes nor exponents.
   Remove \(u=123,\ 5\mid r\) and \(u=-291,-363,\ 2\mid r\)
   before both profile and evaluation. Apply the identical
   complete wheel through \(2^{17}\) in all arms. Verify
   surviving small labels with separate base-three and base-six
   Euler powers. Check divisibility independently on samples,
   including positions in the large window. Leave \(320\le r<448\)
   and magnitudes 459 through 681 untouched for confirmation.
2. In ascending exponent order use
   \(h_r=\lfloor C_r/4\rfloor-\lfloor C_{r-1}/4\rfloor\),
   with \(C_r\) cumulative survivor counts within a panel.
   Select the highest \(h_r\) scores. Break ties by ascending
   independent Python Random keys in row order, seed
   \(332000+\min r\), drawn once per survivor in the listed
   multiplier order. The conventional control screens all
   survivors through \(2^{19}\), using the same keys within
   the remaining set. Record any unfilled slots and use the
   actual control size for its stratified expectation. Also
   report the full extra sieve yield without random thinning.
3. Primary metric is selected prime count divided by the
   exact random expectation \(\sum_r h_r P_r/m_r\) at the
   same row sizes \(m_r\) and prime counts \(P_r\). Require
   at least 1.25×, strictly more hits per tested slot than
   the deeper control, and one-sided conditional shuffle
   probability at most .025 **in both panels** to advance.
   No sign reversal or refit. Retain recall and missed primes.
   Calculate the exact within-exponent shuffle distribution
   by hypergeometric convolution. Check against a separate
   integer or enumeration calculation on small cases. Report
   a 95% equal-tail conditional interval for mean hit lift
   by exponential tilting, under a common within-row odds
   ratio. Show sensitivity to dropping each entire multiplier
   from the fixed selections and to resampling 16 consecutive
   exponents as blocks, 4,096 replicates with seed
   \(332500+\min r\). These diagnostics address dependence
   incompletely. Report the observed prime rate against the
   existing \(17e^\gamma/(2r+1)\) model and the number of
   within-row prime pairs against its independent prediction.
   No supplementary comparison can promote this ranking.
4. Charge the common screen, extra sieve, feature pass,
   selection, all labels, checks and rejected positions.
   Even perfect ranking has a near-fourfold ceiling in pooled
   yield at this cutoff. Check panel supply before proposing
   any calendar change. The transfer panel lies beyond the
   current short-transform magnitude cap. One low-priority
   M4 thread, no cloud or GPU, aim under five CPU seconds
   for the first complete evaluation.

## Results

The ranking missed the threshold in both panels. The primary
sample had 29 primes in 178 selected slots, versus 22.59 expected.
The transfer sample had nine in 160, versus 9.16 expected.
There was one more primary hit than the deeper control and an
exact tie in transfer. The conventional extra division step
discarded 139 proven composites in the two full panels combined.

### Population and controls

The [consecutive-exponent sieve](prime_norm_window_wheel_signedrank.c)
starts \(x=2^r,\ y=2^{-r}\) separately at each window and updates
by doubling and modular halving. A strike occurs precisely at
\(u=-(x+y)\bmod p\). For small primes enumerate every signed
representative in the allowed range. The common screen uses
12,249 primes from five, the extension another 31,139. Two and
three never divide these labels. The C pass also processes the
crossed combinations of signs and exponents for simplicity.
Only the prescribed arms enter selection and labeling. A
[second implementation](prime_norm_window_wheel_signedrank.py)
checked the flags at every one of 9,728 small study positions by
direct gcd against primorials, and at 152 profile positions by
separate modular powers. All matched.

The [signed algebra](prime_norm_window_wheel_signedfold.md)
still applies. The prime-researcher agent independently checked
that \(291-2=17^2,\ 363-2=19^2\) give the even-exponent losses
on the transfer panel. The next fifth and seventh trace values
724 and 843 exceed 453. Exactly 900 phase classes have nonzero
eligible denominators. Survival fractions range from zero to
\(257/512\). No fitted labels enter these values.

For each retained small integer, \(N=17\bmod24\) and \(u^2<2^r\).
At a prime, both witnesses must return minus one at \((N-1)/2\).
A pass forces every prime divisor to be one modulo \(L=2^r\).
A composite with such divisors would have
\(N=(1+xL)(1+yL)\), with positive \(x,y\).
For negative \(u\) this exceeds \(N\). For positive \(u<L\)
we must have \(xy=1\) and \(x+y=u\), impossible for odd \(u\).
Python integers at base three and FLINT at base six agreed on
all 1,355 labels. This procedure generates the labels on demand.

| Panel | Raw | Eligible | TF17 | Primes | TF19 | TF19 primes |
|---|---:|---:|---:|---:|---:|---:|
| Primary | 4,864 | 4,838 | 715 | 93 | 640 | 93 |
| Transfer | 4,864 | 4,736 | 640 | 35 | 576 | 35 |

No deeper-control slot went unfilled. For each row with \(m\)
survivors, \(P\) primes and \(h\) selections, the conditional
shuffle has integer weights
\(\binom Pj\binom{m-P}{h-j}\). Multiply the row polynomials
and divide by \(\prod_r\binom{m_r}{h_r}\). The replay checks
the coefficients against all subsets through size eight, the
exact mass and the rational stratified first moment. Column
\(p\) is the inclusive upper tail under within-row exchangeability.

| Panel and rule | Slots | Hits | Expected | Lift | Yield | Recall | \(p\) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Primary score | 178 | 29 | 22.5874 | 1.284 | 16.29% | 31.18% | .05367 |
| Primary TF19 thinned | 178 | 28 | 22.5874 | 1.240 | 15.73% | 30.11% | .08940 |
| Primary TF19 full | 640 | 93 | 85.5407 | 1.087 | 14.53% | 100% | .000078 |
| Transfer score | 160 | 9 | 9.1587 | .983 | 5.63% | 25.71% | .59137 |
| Transfer TF19 thinned | 160 | 9 | 9.1587 | .983 | 5.63% | 25.71% | .59137 |
| Transfer TF19 full | 576 | 35 | 31.6774 | 1.105 | 6.08% | 100% | .01399 |

The score left 64 and 26 primes unselected. A common odds ratio
\(\theta\) within each panel tilts the coefficient of \(z^j\)
by \(\theta^j\). Invert each .025 tail and divide the two tilted
means by the random mean. The 95% lift intervals are .946–1.645
and .482–1.635. Deleting one multiplier at a time from the
fixed selections gives 1.216–1.386 and .856–1.063. Resampling
the eight consecutive 16-exponent blocks with replacement gives
central ranges .925–1.574 and .646–1.304. These diagnostics
leave moderate effects unresolved. Sign, magnitude and exponent
range all change together in transfer.

### Dependence and cost

The independent rate predicts 93.15 and 38.73 primes, with
standard deviations 8.93 and 6.03. The observed totals are
.998 and .904 times the predictions. Counting unordered prime
pairs in the same exponent gives **54 versus 34.94** and
**one versus 5.62**. The direction changes. A row with several
primes contributes several pairs. This descriptive comparison
does not establish an exploitable correlation. No confirmation
labels were read.

For the full matched panels, deeper screening saves 75/715
and 64/640 primary proof attempts at identical prime coverage,
10.49% and 10.00%, or 1.117× and 1.111× in counts. The added
sieve cost was .02025 CPU seconds. Average primary timings
on the two arms imply only about .030 s combined gross savings
if times for the removed inputs equal the sample averages.
The profile alone cost .40206 s, above the .32363 s for
all base-three powers. The common wheel cost .00924 s,
profile aggregation .00472 s, ranked selection .00153 s,
control selection .00022 s, base-six replay .02856 s,
independent sieve checks .69104 s and analysis .01459 s.
These tiny timings do not price a large GPU trial.

The two [production frames](prime_norm_window_wheel_signedfold.md)
would supply at most 2,788,031 and 5,610,420 top-quarter
trials. Even assigning every such trial the most favorable
unadjusted TF17 rate at \(r=166096404\) gives at most .22240
and .39833 after .002002 loss under independence and no lift.
There is no validated improvement to either the 531,179-year
signed projection or the [roughly 138,000-year direct
projection](prime_norm_window_queueprice.md) including the
primary proofs, independent replay and reserve. No production
prime was tested.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -O3 -Wall -Wextra -Werror -std=c11 prime_norm_window_wheel_signedrank.c -o /tmp/prime_norm_window_wheel_signedrank
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u prime_norm_window_wheel_signedrank.py
~~~

Compilation and replay took 1.68 CPU seconds and 1.72
wall seconds on one M4 thread, peak RSS 50,446,336 bytes
including compilation and 38,010,880 for the replay.
No training, GPU or cloud resources.
