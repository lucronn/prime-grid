# Seven and nine checks at full GFN width

## Protocol · 2026-12-21

Use the [streamed T4 trial](gfn_live.md) at D = 90,999,989
(100,301,039 digits). Hold the two-term primary and joint
correction fixed. Compare nine geometric rows with six
geometric rows and [one coded row](gfn_coded_rows.md).
The latter requires five additional, separately updated
accumulators and correction words. Use B = 20, five
transitions and four consecutive intervals starting after
step 28. This spacing satisfies both fault theorems.

* Verify the first 429 exponent bits from a certified
  interval against the full GMP power checked with FLINT.
  The existing schedule contains just 413 bits. Check all
  20 transferred words against independent literals before
  dispatch. Reject a changed bit and a transposition.
  Verify every endpoint on two small moduli and cross-check
  the direct cache widths before requesting a GPU.
* Use one supervised T4 with a 145-second ceiling. Check
  the initial GMP control and both implementations against
  a third primary using ordinary 31-bit fields. Alternate
  the two arms in each pair, synchronizing the GPU before
  every wall timer. Include seed widening in accumulation.
  Measure instruction readback and primary work, accumulation,
  finishing the checks, full checkpoint I/O and interval wall
  time. Independently recompute timings from the receipt.
* Require all clean intervals, controls, source hashes and
  release checks to pass. Require at least three wins in
  four for accumulation, finalization, combined checking
  and complete interval wall time, with aggregate savings
  of at least 10% on checking and 5% on wall time. Require
  aggregate primary drift within 5% and unexplained wall
  time below 1% per interval. Report disk separately.
* Outside the timing comparison, damage only K0 by multiplying
  it by three, and require mask 64 with the correct endpoint.
  Corrupt the saved parity, reject a stale step and reject
  the damaged file. Restore the seed. In both arms toggle
  bit 1 of each of the final two words in interval zero
  after validation. Require erroneous endpoints and failure
  masks 510 and 126. Replay the clean coded interval and
  require the original fields, parity and independent endpoint.
* Archived primitive prices predict 16.30 versus 12.77 s
  for checking these four intervals per arm. Charge the
  actual general products and fused squares used. Do not
  count the spare product budgeted for a long interval.
  Even a successful comparison warrants a separate check
  at production spacing before applying a job discount.

## Result

All gates passed on one T4. The [offline replay](gfn_coded_replay.py)
and independent review matched the receipt, 18 archived source
hashes and all eight clean intervals. Each column sums four
100-step intervals using the same two-term primary.

| Timed component | Nine seconds | Seven seconds | Seven wins | Saved |
| --- | ---: | ---: | ---: | ---: |
| Primary | 2.082446 | 2.040550 | 4 | 2.012% |
| Widening and accumulation | 4.167334 | 3.527591 | 4 | 15.351% |
| Finishing checks | 11.951649 | 9.084468 | 4 | 23.990% |
| Combined checking | 16.118984 | 12.612059 | 4 | 21.756% |
| Disk | 2.276371 | 2.420861 | 2 | −6.347% |
| Whole interval | 20.477817 | 17.073485 | 4 | 16.624% |

The measured checking speedup was 1.27806×. The nine-check
arm issued 1,887 squares and 295 general products, compared
with 1,279 and 355 for seven. Each arm used 24 widenings.
The extra two 96 MiB accumulator buffers were included in
the implementation. Summing the primitive prices predicted
21.668% savings. The primary difference is timing drift.
At most 4.17 microseconds per interval fell outside the four
timers after synchronizing the independent reference.

The independently reconstructed step-428 residues on the
two small moduli were 381,845,111 and 289,431,779. In the
[full-width run](gfn_live.cu), the final two altered words
in the first interval changed by +2 and −2. This makes
the discrepancy exponent at row k equal to \(2(2^k-1)\).
Row zero passed, the other geometric rows and the coded
row failed. The observed masks were 510 and 126. The isolated
K0 error gave only 64. Replaying from step 28 after the
damaged step-128 file restored every field, parity byte and
the independently checked endpoint in 4.3111 seconds.

These measurements cover 400 primary steps on each arm.
Their ratio of checking time to primary time is much higher
than at production spacing. The 16.624% interval result
cannot be applied to the 333,192,837-step search price.

The [supervisor](gfn_coded_t4.py) recorded 89.68 seconds
leased, 14.655 s building and 58.043 s executing. One
poll timed out and the same worker returned its result.
Six meter checks, zero assignments and zero CU/hour on
release, .032883 estimated CU, zero metered CU. The M4
controller used 2.71 CPU seconds, peak RSS 90,537,984 bytes.
Offline replay used 1.07 CPU seconds and 332,054,528 bytes.

Report SHA-256 e5ca36c41fdfde2c600f7abeb02eaa02b68d8f83588d93ee47b749b78d451dff.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_coded_replay.py f08eb42ecbc6496f989925c1fbf10948
~~~

## Separate comparison with a common retry count

Fix the original admission prices F,G, the quotas and the
3,848,014 retries in the [two-witness model](gfn_witness_budget.md).
Price the worst mix of admitted jobs for each checker, then
reserve every retry at its respective worst interval price.
Allow arbitrary correlation of witness counts. Compare nine
separate, nine joint, seven single-code and the new
[two-code design](gfn_coded_pair.md). Preserve all setup,
primary, screening, proof, and audit charges. Recheck the
same two incident tails using the largest attempt count.
Test the relaxation against exhaustive small integer menus.
Retain a checker for further search-cost study if it reduces
the matched mixed budget by at least 1% versus nine separate
and still saves time with 10% higher verification charges for
that checker alone. Report the effect of reallocating unused
reserve separately from changed arithmetic. This comparison
is a model sensitivity pending sustained device validation.

### Maximum admitted work

Keep the order and integer admission rule from the
[witness budget](gfn_witness_budget.md#shortage-proof).
Let \(n\) be the job quota, \(l\) the premium count,
\(E=C-C_0\) the maximum number of added slower jobs and
\(A=nF+l(G-F)\). The actual counts \(q,s\) of jobs with
witnesses three and five respectively always satisfy

\[
 q+s\le n,\qquad Fq+Gs\le A,\qquad 0\le s\le E .
\]

Use F and G to decide admission throughout. For each
checker, price each initial job at its primary time,
4,625 s for setup and the upper checking charge. Call
these costs \(a\le b\) for three and five. For a given
s, filling the largest possible q maximizes work. For
\(s\le l\), this gives \(q=n-s\), with a maximum at
\(s=l\). Above l, take \(q=\lfloor(A-Gs)/F\rfloor\).
The cost then satisfies

\[
 aq+bs\le [aA+(Fb-Ga)s]/F.
\]

If the slope is nonpositive the maximum is already at l.
Otherwise start with the largest feasible s and descend
until this upper bound is at most the best integer cost
seen. This gives the exact worst cost over the relaxed
admission set, even when several slower jobs replace
more fast ones than the premium count suggests. It is
an upper bound over realized lists, since sieving can
remove slow candidates. Add the full retry pool to
this worst cost. The admission rule then fits for every
mix covered by the original shortage proof.

For all four checkers the maximizing pairs \((q,s)\)
were (1,237,935, 583,607), (1,178,079, 679,712) and
(1,194,759, 652,924) for the three plans in table order.
The mixed maximum occurs one below the largest s and
the one-debit maximum occurs sixteen below it.

### Checking bounds in seconds

| Schedule | Base three | Base five | Checking per retry |
| --- | ---: | ---: | ---: |
| Nine separate | 133,569.91 | 181,565.39 | 1,146.68 |
| Nine joint | 110,361.24 | 157,105.58 | 849.03 |
| Seven with one code | 90,668.90 | 119,873.88 | 619.20 |
| Seven with two codes | 83,635.78 | 114,183.03 | 584.07 |

The [nine joint schedule](gfn_live.md#joint-correction-and-long-schedules)
uses spacings 3,100 and 2,750. The single-code alternative
uses 2,372 throughout. The [coded pair](gfn_coded_pair.md)
uses 2,842 then 2,444. Each mixed interval pays one
additional generic product for every possible base-five
correction bit. In table order the bit counts are 41,085,
40,014, 25,000 and 26,149. The pair's two plain tails use
the simultaneous maximum of the first gap and the number
of interior samples in each upper bound. The other
envelopes use the respective earlier tail bounds.

Every retry adds the slower primary-step price for
\(2^{20}\) steps and another full setup. With the prior
maximum 1,914,013 jobs, at most 612,504,148 interval
attempts are allowed. For a Poisson mean .00622298 and
one transition or row error per independent incident,
the bound on exceeding five errors anywhere is
\(4.941\times10^{-8}\). The retry exhaustion bound is
at most \(\exp(-7.60151)<.0005\). With two affected
equations per incident, mean .000169825 also fits
.0005 for each tail. This requires the same incident
assumptions per interval across implementations. Other
failure modes still require the separate risk allowance.

### Matched cost results

| Modeled T4-years | Nine separate | Nine joint | Seven, one code | Seven, two codes |
| --- | ---: | ---: | ---: | ---: |
| Mixed | 133,035.27 | 131,636.20 | 130,147.15 | 129,761.73 |
| GFN only, two debits | 133,164.56 | 131,735.03 | 130,169.94 | 129,780.53 |
| GFN only, one debit | 132,351.79 | 130,930.75 | 129,386.86 | 128,998.57 |

The previous mixed price of 134,637.07 included unused
reserve. Pooling the same number of retries reduces
the provision by 1,601.81 years before changing any
arithmetic. Against the resulting 133,035.27 years,
the single-code schedule saves **2.171%** (1.02219×)
and the two-code schedule **2.461%** (1.02523×).
Comparing the two versions using joint corrections on
the T4, the projected reduction from nine joint checks
to seven with one code is **1.131%** (1.01144×).
This includes the change in long-run spacing. The
short trial held spacing fixed at 20.

Adding 10% to each challenger's verification cost alone,
including checking in retries, gives 132,370.02,
130,732.06 and 130,308.10 mixed years respectively.
All three pass both thresholds. Primary throughput,
setup time and incident rates are held fixed for this
stress. The mixed plan includes 5,563.79 years outside
the GFN job budget for screening, the Mersenne plan
and fixed costs including proof and independent replay.
The conditional probability floor remains .500087571737.
Deep survivor counts, conditional prime probabilities
and throughput over full jobs remain unmeasured.

The [pricing replay](gfn_retry_pool.py) passed 3,780
small integer comparisons. Independent calculations
reproduced all envelopes, worst mixes and rounded
prices. The M4 run used 5.24 CPU and 5.55 wall seconds
with 300,056,576 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_retry_pool.py
~~~
