# Pricing the split first row inside one full recovery attempt

## Protocol before the integrated risk replay · December 21, 2026

Use the four [late-sign price controls](gfn_wave_late_signs.md#results-at-the-same-modeled-odds)
including their achieved discovery and proof scores. The
[shorter interval limit](LEDGER.md) treated two separately
dispatched halves as two attempts. Here test one attempt
of up to \(2^{20}\) steps with a midpoint decision and
the original conditional incident ceiling over **all**
its work. Assume the controller can retain the protected
midpoint, suffix and first weighted accumulator as needed.
The timing and incident assumptions require physical tests.

* In a full span use a left and a right geometric row at
  k = 0 and one global row at k = 1. Keep the existing
  widths 1,584 and 1,537. Also report a separate pilot at
  widths 1,825 and 1,794. In both cases check the exact
  integer operation counts, draws and exports. Reserve an
  extra second per full first attempt. Charge two complete
  two-row half checks on repairs and a deferred k = 1
  diagnostic on a rejection. Keep all 4,625 seconds of
  setup per retry. Check the extra 160 seconds per retry
  against the coverage needed, including the 5% premium.
* Keep 155,000 full retry allowances. Cover 25,000 original
  tail retries and 130,000 possible promotions or other
  exceptions. Use the original two conditional Poisson
  alternatives and the signed arithmetic guard. Include
  clean alarms on repeated attempts. Exercise the higher
  guard risk from the earlier sensitivity too. Require a
  positive probability margin at every existing checkpoint,
  even after charging each extra tail in full.
* Report a strict 100 T4-year minimum saving on each
  original-cadence control or retire this price proposal.
  A preliminary calculation gives 101.90 to 103.63 years.
  Verify the net benefit after 5 and 7 additional seconds
  per initial full span. Check a failed pricing variant
  that credits a half on both sides of the same retry.
  Use at most one CPU second for the integrated replay.
  No accelerator or cloud tests.

## What earns a half-span credit

Use the [midpoint proof and controller](gfn_wave_bisect.md).
An original-mode attempt checks the first equation in
each half and the second equation over the entire span.
Its saved second-row prefix and global answer share one
fault domain. If the left check fails or the midpoint is
zero, the next attempt reopens the full original span.
Each such granted ticket can charge one short attempt
to its predecessor. In repair mode a ticket is charged
against the incoming attempt itself. A failed left repair
retains the old midpoint and old suffix, and stays in
left mode. A failed right always restarts just the right.

After a full rejection reserve a ticket before choosing
which part to repair. An eighth rejection goes to
quarantine. On a denied ticket the campaign stops.
Neither case needs a diagnostic. Where required, evaluate
the saved second-row prefix in the rejecting attempt,
charging that work to the granted ticket. This choice
does not add an independent incident draw. Check each
recomputed half with both fresh equations. A repaired
left with matching midpoint can reuse the old nonzero
right. If the midpoint changed or the old output was zero,
run a fresh right in the **same** attempt. This latter
attempt gets no half credit. Call it a promotion.
If this right fails, keep the just-verified midpoint
and go to right-only repair.

Let H be the number of short attempts, J the granted
tickets and E the promotions in an ordinary full span.
Every original-mode retry has a distinct short predecessor
in original mode. Every repair-mode retry uses either a
short repair or a promotion. These charging sets are
disjoint, hence \(H\ge J-E\). Equivalently at most
\(2+J+E\) halves are spent, including the first attempt.
The [price checker](gfn_wave_bisect_price.py) exhausts 312
trajectory prefixes through eight attempts. To see why
the mode rule matters, take a full original, a failed
short left repair and a successful full original. This
would charge the middle attempt twice, predicting four
halves where five are spent.

## Operation charges

Use the [direct row price](gfn_warp_checks.md#optimizing-the-matched-control).
For \(S=2^{20}\), spacing w and \(n=\lfloor(S-1)/w\rfloor\),
the first chunk has width \(f=S-nw\). The right half takes
the closest integer to \(S/(2w)\) whole chunks. Write
\(n_L,n_R\) for the interior counts of the two halves.
Then \(n_L+n_R=n-1\). All first widths exceed 28 and all
attempts use at most 683 primary transitions. The maximum
half length in this comparison is 524,801 steps.

For a row with m interior samples, initial width a and
index \(k\in\{0,1\}\), form the saturated correction
\[
 (2^a-1)2^{km}+(2^w-1)\sum_{i=0}^{m-1}2^{ki}
\]
on mixed work, zero on plain work. With t its leading
bit index (−1 for zero), cache c, \(q,r=\operatorname{divmod}(w-k,c)\)
and \(h=\max(a+km,w-c)\), charge the scan
\(c-1+\max(h,t)\) squares and
\(\lfloor\log_2 c\rfloor+\operatorname{popcount}(c)-1
+q+r+{\bf1}_{t\ge h}\) products. The prefix diagnostic
uses the first half's saved weighted accumulator taken
before consuming the midpoint. It requires only its scan.

The three primary accumulators take \(n-1\) squares and
\(2n-4\) products. Price six further product slots for
copies including the midpoint and weighted accumulator,
their restoration and protected handoff. Include five
comparisons for the equations and both nonzero tests,
\(n+2\) conversions and exports, \(n+1\) draws, and 11
seconds administration instead of ten. The extra second
and copy slots must cover the fast path's protection and
bookkeeping. Two frozen canonical 333,192,839-bit values
take at most 83,298,210 bytes packed, with space also
needed for metadata, the rejected output and trusted
copies. Protect the old suffix endpoint with its original
identity and immutability until the splice decision.

Each fresh two-row repair half with m interiors pays
\(m-1\) accumulator squares, \(2m+2\) products including
four spare slots, both scans, \(m+2\) conversions and
exports, \(m+1\) draws, four comparisons and ten seconds
administration. The two separate halves include the
extra boundary at their shared midpoint. The deferred
diagnostic pays its scan, two conversions, two comparisons,
two more copies and ten seconds administration. The
individual prices in nanoseconds are 6,885,231 per square,
11,020,750 per product, 917,122 per conversion, 803,926 per
comparison, 23,203,218 per draw and 7,853,344 per export.

Cache columns below give left zero, right zero, global one,
left one and right one. All prices are seconds, rounded
here for display. The script uses integer nanoseconds.

| Width | Half lengths | Caches | First | Diagnostic | Both fresh halves |
| ---: | --- | --- | ---: | ---: | ---: |
| 1584 mixed | 524272, 524304 | 48, 48, 56, 56, 56 | 91.164631 | 24.144562 | 112.002110 |
| 1537 plain | 524459, 524117 | 512, 48, 512, 512, 48 | 85.356967 | 20.733447 | 108.020351 |
| 1825 mixed | 524801, 523775 | 48, 48, 48, 48, 48 | 90.249459 | 25.379746 | 112.625072 |
| 1794 plain | 524728, 523848 | 256, 64, 256, 256, 64 | 84.862506 | 22.547035 | 109.035121 |

Keep the original check budget on every retry including
the full setup. Even discounting that check to 72 seconds,
the added bill at a 5% premium is at most
\(1.05(25.379746+112.625073-72)<69.306\) seconds.
Charge an extra **160 seconds on every retry** to include
protected persistence, restoration, verification of the
bindings and any serial preparation. Over 90.69 seconds
of this supplement remain after the counted work. This
is a price scenario. The device and storage rates for
these particular operations remain to be measured.

## Extra tail allowances

Keep the [13 recovery checkpoints](gfn_prefix_recovery.md#incident-and-retry-bounds)
and both hardware alternatives. Given the full history,
chosen attempt, list and true flags, require stochastic
Poisson domination at \(x=.00622298\) incidents with
at most one fault apiece or \(y=.000169825\) with at
most two. A single attempt includes any midpoint action,
delayed weighted diagnostic and promoted right half.
Specify this conditional law for every retry as well,
including attempts reached after a sequence of failures.
No assumption about the location of a fault inside the
attempt enters the calculation.

Use the [signed guard](gfn_pair_envelope.md#range-and-probability-result)
with fresh draws at each frozen input, including restarts.
A promoted two-half repair still has at most
\(2^{20}+683\) states counted under that guard. Charge
a clean alarm in the incident count and the overload count
on **every** exposed attempt, without assuming independence.
Write e for its conditional upper probability. The standard
case uses \(e=2\cdot10^{-11}\). Repeat the calculation at
\(e=1.8699203787435258\cdot10^{-10}\).

The largest list plus retry cap gives fewer than 510 million
attempts. Each retry subsequence has fewer than 3.2 million
starts. The two unsplit tails per job give fewer than
3.2 million tail attempts until 25,000 tail tickets have
been issued. The ticket that would exceed this limit is
demanded by a rejection already in that subsequence.
Condition on the history immediately before each attempt
and pad stopped subsequences with zeros. For a conditional
probability cap p, m such slots and \(b>mp\), use
\[
 \Pr(T\ge b)\le \exp\{- (b-mp)^2/[2(mp+(b-mp)/3)]\}.
\]
This follows by sequential binomial domination and
Bernstein with variance at most mp. The bounds below use
the larger alarm rate and round upward.

| Event counted | Slots | p | b | Upper probability |
| --- | ---: | --- | ---: | ---: |
| At least two incidents or alarm under x | 510000000 | \(x^2/2+e\) | 20001 | \(4.73\cdot10^{-1681}\) |
| Retry with incident or alarm under x | 3200000 | \(x+e\) | 30001 | \(4.87\cdot10^{-950}\) |
| Incident or alarm under y | 510000000 | \(y+e\) | 100001 | \(3.21\cdot10^{-428}\) |
| Tail with incident or alarm under either law | 3200000 | \(x+e\) | 24714 | \(2.525\cdot10^{-233}\) |

A left repair requiring both halves follows either a
two-fault original or an affected repair, outside the
contaminated cases. A promoted repair can happen at most
once per span. After it, any further work on the span is
right-only. Under x charge all 20,000 multiple incidents
and all 30,000 affected retries. Under y charge all 100,000
affected attempts. Give every one of 41 permitted overloads
every attempt in its span and the following span as well.
The [component argument](gfn_wave_bisect.md) restores
saturation when the following span completes normally.
Even \(100000+2\cdot8\cdot41<130000\). For the separate
tail-ticket ceiling, keep all \(7\cdot41=287\) possible
clean repeated rejections after contamination. Thus 25,000
tail tickets plus 130,000 further exceptions suffice.
The sum of the four additional probability bounds is
below \(2.525\cdot10^{-233}\).

### Checking the old probability charges

Put \(p_0=1-e^{-x}, q_0=x^3/6,\ p=p_0+e\). Both
hardware overload probabilities plus e are bounded by
\(q=4\cdot10^{-8}\) at the reference alarm rate and
by \(q=q_0\) at the higher one. Use the exact Poisson
tails above two and one incidents respectively. Keep the
old overflow term at \(q_0\) and follow the [first-prime
recurrence](gfn_wave_dispatch.md#recovery-coverage-including-clean-arithmetic-alarms).
At every rank k the available difference from that term is
\[
 318\sum_{j=0}^7 [q_0p_0^j-q(p-q)^j].
\]
Against this subtract \(318k(p^8-p_0^8)\), the increase
of the old Robbins bound on \(318k+J\) attempts at threshold
\(J-287+1\), and the entire new terminal and slow-slot
Bernstein tails. Those have \(k+12000\) and \(81k+J_s\)
trials, where \(J_s\) is the original slow cap. Reserve
287 clean rejections in both thresholds. Include all
four additional tails above. The old controls round
vanishing bounds upward, so comparing to the old
unfloored value here is conservative.

At each of the 13 checkpoints in each plan the balance
is positive for both alarm rates. The tightest values
occur at the final checkpoint. The smallest margin across
all plans exceeds \(5.2685390\cdot10^{-8}\) at the
standard rate and \(2.4132272\cdot10^{-13}\) at the
higher one, checked by 256-bit balls. This covers the
extra risks within the original checkpoint charges.
No additional discovery probability is credited.

## Matched costs

The [same valuations](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
give \(M=310C-8B\) mixed checks and \(P=316C-M\) plain
checks for job cap C and moved-block cap B. The step
price difference times \(2^{23}\) still exceeds eight
times the check-price difference at either spacing.
Maximizing at the existing upper B therefore remains
valid. Use 91.165 / 85.357 seconds at the existing
widths or 90.250 / 84.863 in the retuned sensitivity.
For new prices m and a, the saving in seconds is
\[
 (J-155000)(2^{20}-524801)\cdot.00648008869930816857
 -160J -M(m-78.277509747)-P(a-72.986281359).
\]
This gives every short attempt its saving at the faster
mixed rate, with no premium on the saving. A rejected
original can end early even when the next attempt costs
a full retry. The counting argument accounts for that
time on the original attempt. Padding actual tickets to
J still increases the billed cost since the per-ticket
saving is less than the setup charge alone. Keep all
slow, terminal, proof, independent replay, audit and
screen charges. A T4-year is 31,557,600 seconds.

| Quantity | Original 1 | Original .99 | Wider 1 | Wider .99 |
| --- | ---: | ---: | ---: | ---: |
| Jobs C | 1569433 | 1585300 | 1562424 | 1578221 |
| Moved blocks B | 8194941 | 8244645 | 8166905 | 8223408 |
| Tickets J | 3126441 | 3157973 | 3112512 | 3143905 |
| Slow cap | 1009654 | 1018469 | 1005760 | 1014536 |
| Discovery and proof | .500088366109306193 | .500088598812504819 | .500088362461610258 | .500088676974111191 |
| Control T4-years | 112680.937743 | 113804.353259 | 112623.480312 | 113741.961589 |
| Extra first checks | 201.304505 | 203.344040 | 200.404369 | 202.433987 |
| **Total T4-years** | **112578.506778** | **113700.730345** | **112521.576692** | **113638.870348** |
| Saved | 102.430965 | 103.622915 | 101.903620 | 103.091241 |
| Saved, percent | .09090354 | .09105356 | .09048168 | .09063607 |
| Speedup | 1.00090986× | 1.00091137× | 1.00090564× | 1.00090718× |
| Further seconds per full span at break-even | 6.517865 | 6.527716 | 6.513398 | 6.523352 |
| Saved at +5 seconds | 23.853882 | 24.251416 | 23.677458 | 24.074169 |
| Saved at +7 seconds | −7.576951 | −7.497183 | −7.613007 | −7.532661 |
| Retuned total | 112565.127405 | 113687.212168 | 112508.257984 | 113625.414198 |
| Retuned savings | 115.810338 | 117.141091 | 115.222327 | 116.547391 |

The fixed controls use 3.6 million distinct products,
3,129,803 measured 46-bit survivors and a conditional
wider expected supply of at least 1,673,666.78. Keep the
conditional 79-bit calibration, later columns, thinning
and delivery assumptions and every sampling debit. The
ledger prices include 41 recovery pairs, 164 independent
powers, 100 audit years and the deterministic certificate.
This calculation changes the price of a fixed delivery
schedule. No target label or device saving was measured.
The wider screen and changed checking work both need
timing. First compare full spans at the original widths
with protected saves, endpoint recovery and fresh draws.
Test left-only, right-only and promoted repairs and include
their persistence and restoration time. The increased
work must still satisfy the single-attempt incident model.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_bisect_price.py
~~~

The checker uses the four archived lists, prices and scores
as inputs. It recomputes their cost differences and all
extra risk charges. Three preliminary standard-library
calculations on one priority-19 Apple M4 thread used .10
CPU / .16 wall seconds, peak 17,350,656 bytes. The first
full replay took .11 CPU / .14 wall, peak 45,187,072
bytes. A second run after reserving both entire spans
per overload reproduced all 23 output lines in .10 CPU /
.18 wall, peak 45,367,296 bytes. No GPU or cloud use.
