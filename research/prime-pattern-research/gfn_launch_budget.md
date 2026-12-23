# Reserving work in smaller batches for the generalized Fermat search

## Design before the dispatch replay · December 21, 2026

The [recovery policy](gfn_prefix_recovery.md#the-event-and-its-budget)
stops on a confirmed discovery and charges a hard ceiling. It permits
earlier cancellation. Compare two explicit procurement contracts on
the [current screened list](gfn_joint_exposure.md#matching-the-earlier-scores).
In one, every retained job inside each of the 13 recovery blocks is
booked and paid for on entry to that block. In the other, split each
block into batches of 1,024 original ranks, also testing 8,192. Commit
only the next batch and resolve every hit and quarantine before
continuing. Use identical ordered potential outcomes, screening,
omission offset and retry budgets. The price metric is occupied or
irrevocably booked T4 time. Free idle capacity can be released between
batches. Account separately for paid idle time.

An independent planning calculation suggested average bills under
83,000 T4-years and over 110,000 fewer prepaid tasks relative to buying
the first block as a unit. Test the following claims on both archived
density cases with the original historical arithmetic rates.

* Match the unrounded delivery probabilities and the original primary
  and retry caps. Price one additional hour of planning and one T4-second
  per batch even on misses. Compare the unconditional mean spent across
  hits and misses, with screening, recovery, fixed proof and replay
  reserves charged in full. Also give the full reserve. Treat a drop
  in average spend separately from any reduction in the full amount
  needed for the 50% probability projection.
* Bound the mean charge using the old sign and count evidence for every
  prefix, four standard deviations of slack and positive-part bounds.
  Include a control charging each original rank until the paid cap.
  Require the 1,024-rank mean ceiling below 84,000 years in both cases.
* Prove at least 100,000 fewer expected prepaid starts in the matched
  comparison, using only work avoided in the first recovery block.
  Use .89 as a lower bound for individual late survival. Check the
  existing full-support and quarter counts at an additional \(2\cdot10^{-9}\)
  failure risk for this comparison. Use both the previous pilot's loose
  variance bound and the sharper Bernoulli variance at .89. A difference
  between two upper bounds cannot prove this saving.
* Exercise cyclic omissions, nonuniform batch sizes, empty and truncated
  lists, exhaustion and all possible first winners on small instances.
  Check the expectation inequalities with dependent stop decisions.
  Verify both physical-size dispatch schedules on synthetic ranks and
  compare the independent calculation. Use one low-priority CPU thread.

## Refinement after the first replay

For 1,024 ranks the preliminary comparison gave 115,358.58 and
118,624.15 fewer prepaid jobs using variance at .89. The 8,192
lower bounds were larger because the proof charged one penalty per
batch. An independent pilot proposed applying the old convex
replacement lemma to each entire remaining suffix, with a 1,200-row
buffer and exponential parameter .012. Test this version against
the original two bounds. Require at least 119,000 and 122,000 fewer
starts respectively at 1,024, and a weakly greater saving than
at 8,192. Price avoided prepaid slots using only 332,192,433
steps at the faster phase price and no overhead credit. This is
more conservative than applying the last marginal of the aggregate
reservation tariff. Preserve every cost in the expected upper bill.

## Results

Each price is in T4-years. The mean includes trials that exhaust the
list. The last column covers the maximum booking at the modeled odds.
The projected maximum includes the new service charge.

| Density | Batch limit | Batches | Mean jobs upper | Mean cost upper | Full reserve |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | Old blocks | 13 | 1,290,145.483 | 92,899.353 | 112,353.623032 |
| 1 | 1,024 | 1,621 | 1,135,521.621 | **82,153.420** | 112,353.623083 |
| 1 | 8,192 | 211 | 1,137,204.124 | 82,270.340 | 112,353.623038 |
| .99 | Old blocks | 13 | 1,304,935.510 | 93,937.660 | 113,470.930245 |
| .99 | 1,024 | 1,637 | 1,147,037.029 | **82,964.306** | 113,470.930296 |
| .99 | 8,192 | 213 | 1,148,719.449 | 83,081.218 | 113,470.930251 |

The mean estimates are upper bounds on spending under the historical
rates. An individual campaign can run to the full reserve.
The projected discovery and proof probabilities are .500088250030704
and .500088407581535. The primary caps are 1,570,382 and 1,586,320.
The retry limits are 3,128,327 and 3,160,000 starts respectively.
All schedules pay the complete screen, proof, audit and independent
verification reserves. Both densities use the same measured inventory
of 3,271,642 survivors through 44 bits. Supply
through 79 bits, higher lifts, prime incidence, long-run execution
rates and the incident bounds remain modeled.

### Matched booking difference

The next table bounds the saving on matching outcomes. It uses the
**first** prepaid legacy block only, ending at intended rank 854,046
or 870,831. The mean price difference uses the suffix calculation.
All job and T4-year savings below round down. Each lower bound on
saved slots refers to expected bookings.

| Density | Batch limit | Loose variance | Sharper variance | Whole suffix | T4-years saved at least |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,024 | 112,933 | 115,358 | **119,103** | **7,914.987** |
| 1 | 8,192 | 116,188 | 117,056 | 118,151 | 7,851.736 |
| .99 | 1,024 | 116,150 | 118,624 | 122,447 | 8,137.228 |
| .99 | 8,192 | 119,482 | 120,367 | 121,488 | 8,073.505 |

The original search already permits stopping at confirmation. These
figures require nonrefundable bookings of whole groups in the stated
comparison. Both contracts resolve jobs in the same order, with
identical incident, confirmation and exhaustion outcomes. Only
the amount committed in advance differs. A service charging only for executed operations can
already implement cancellation. There is no experimental gain in
per-square speed or in the chance that a selected candidate is prime.

At 1,024, a confirmed stop commits at most 1,023 more paid tasks
than a serial release on the same ordered path. This bounds the
extra reservation by 71.175 T4-years at the largest one-job charge
including all new scheduling fees. The 8,192 excess is at most
569.883 years. The stopping point is defined by resolving in order,
also on cap failure. Any unused slots in a purchased batch are paid
for. No credit is taken for overlapping proof and other work.

At 1,024 and nominal density the matched saving can absorb about
1.74 **additional billed idle days per slot per batch** if all 1,024
slots are held for all 1,621 batches. This is a break-even sensitivity.
Hardware heterogeneity and waiting for a slow job could matter when
idle time is billed. Calendar time depends on capacity and the time
to settle each group.

## Release rule and prefix delivery

Use the [dispatcher](gfn_launch_budget.py) after forming the old
[cyclic selection](gfn_cyclic_cap.md#selecting-on-overflow).
Pass the increasing list of retained zero-based original ranks to
`bookings(kept, tuple(boundaries(n, 1024)))`. Each yielded slice
indexes that list. Request a slice only after resolving the previous
one, stopping on confirmation or on a cap failure. Keep the original
rank order for disputes and all recovery accounting. The launch rule
does not inspect future prime flags. All nonempty batches lie within
the original recovery boundaries. Every complete miss sees exactly
the old paid list.

Let the old block endpoints be \(b_j\) in increasing order. The
[original prefix floor](gfn_prefix_recovery.md#first-prime-distribution)
is \(F(k)\) and the conditional failure ceiling for block j is
\(R_j\), evaluated at \(\min(b_j,C)\) paid jobs and the original
retry caps. Let d include every inherited fixed loss, replacement
error, sample debit and cyclic omission risk. For
\(b_{j-1}<k\le b_j\), use the delivery floor
\[
 D(k)=\left[(1-R_j)F(k)
       +\sum_{i<j}(R_{i+1}-R_i)F(b_i)-d\right]_+ .
\]
Set \(D(0)=0\). Expand the event of the first original prime in
each preceding block or in the current partial block. An earlier
block retains its own larger delivery weight. Collecting like
terms gives the expression above with the actual cumulative
probabilities. The nonnegative weights sum to at most one, so
one replacement error suffices. Subdivision can only reduce work
before resolving that first prime. As before, delivery requires
the incident bound even conditional on identities, true flags
and prior results. The calculation reproduces the two original
unrounded scores at n to within \(10^{-47}\).

## Expected bookings and cost

Let \(k_i\) be increasing batch ends, \(Q_i\) the number of retained
positions through \(k_i\), and \(J\le C\) the total booked. If a
confirmed stop occurs in batch i then \(J\le Q_i\). Use nondecreasing
deterministic thresholds \(m_i\), with \(m_0=0,\ m_{\rm last}=C\).
Count delivery by each end only when all inherited sampling and
count gates hold. These events are nested and the debit d includes
their failure allowances. On a successful path ending at i, the reduction from C is at least
\(C-m_i-(Q_i-m_i)_+\). On paths outside the good events charge C.
Sum the increments of \(C-m_i\) backwards, using the confirmation
floor at each earlier end. This gives
\[
 E J\le C-\sum_{i\ge1}(m_i-m_{i-1})D(k_{i-1})
            +\sum_i h_i,
 \quad h_i\ge E[(Q_i-m_i)_+;\ \text{good}].
\]
The same argument applies to the full price function G evaluated
with the same retry and fixed costs. Replace each increment by
\(G(m_i)-G(m_{i-1})\) and multiply the last sum by \(G(1)-G(0)\).
This is valid because the two [price discounts](gfn_progression_holdout.md#joint-count-width-and-recovery-budget)
are convex positive-part sums at the historical mixed and plain rates
6.450033048 and 6.313053088 ms, so G is increasing and concave.
Bound each positive part before conditioning on the stop or the
prime flags. This permits dependence between the stopping event
and the late job count.

The crude choice \(\min(k_i,C)\) has zero excess and bounds nominal
mean bookings at 1,152,833.943 for 1,024-rank releases. To improve it,
pad short original lists to n for count analysis and use the
[joint exposure inequality](gfn_joint_exposure.md#matching-the-earlier-scores).
For \(B=11520000(.002046745514357)\), \(a=7200000x\),
\(h=1-\exp(-.09674630136321/2)\) and \(x\in[0,.002452]\), take
\[
 r(k)=\min_x\{(B-a)h+(k-B)
      [1-\exp(-(.104138249816+.43909591818x)/2)]\}
\]
when \(k\ge B\). This lower-bounds the expected number removed
on each fixed prefix. The two endpoint values suffice by concavity.
For shorter prefixes use only \((k-7200000(.002452))_+h\).
These are simultaneous sublist bounds because the entire population's
nonnegative sign shortfall was charged to each subset. Round r down
to a billionth of a row.

Put \(\mu=k-r,\ s^2=\mu r/k\), and
\(m=\min(C,k,\lceil\mu+4s\rceil)\) except at the final end.
If the cap or prefix size binds, the excess vanishes. Otherwise the
[convex replacement bound](gfn_cyclic_cap.md#an-upper-bound-on-expected-excess)
applies to this positive part. The resulting binomial has probability
\(\mu/k\ge1/2\). Its variance decreases under positive exponential
tilting, so integrating the second derivative of the log moment
generating function gives the centered upper bound
\(s^2\lambda^2/2\) on the log scale. Apply
\(u_+\le e^{\lambda u-1}/\lambda\) with \(\lambda=4/s\) to obtain
\[
 h_i\le s e^{-9}/4 + \delta(k),\qquad
 \delta(k)=\frac{k(k-1+34912)}{2(2^{55}-1)}.
\]
The sum is below 9.312 / 9.453 jobs at 1,024, and 1.208 / 1.226
at 8,192. On failure of a screen or protection condition the delivery
debits cover the bad event, and the ledger stops at the hard cap.

## A lower bound on slots avoided

The [full-support Gram count](gfn_progression_holdout.md#holdout-results)
and [quarter count](gfn_quarter_band.md#sample-and-covered-positions)
give one-sided KL upper masses .101087296433333 and .008053088074425.
The latter includes \(46922/2^{59}\) for the uncovered final fragment.
The two additional tails cost \(2\cdot10^{-9}\) by a union bound.
Even if every sign is compatible, the union of the strike probabilities
on a single row is below .11. Hence every padded row survives the
late screen with probability at least .89 under the existing lift model.
Use \(D'(k)=(D(k)-2\cdot10^{-9})_+\) only for the booking comparison.

For each batch of length \(\ell\) in the first old block let Y count
its padded survivors. Given the original list, the variance is at most
\[
 V=v\ell+\ell(\ell-1)\,169/(2^{55}-1).
\]
The off-diagonal term follows by comparing the two-row joint survival
product with the product of its marginals one gate at a time. A fixed
gate contributes at most \(169/k^2\). Take \(v=1/4\), or
\(v=.89(.11)\) by the survival floor. For the event of confirmation
by the preceding end k, the contribution is at least
\((.89\ell D'(k)-\sqrt V/2)_+\). Indeed the expected negative
deviation below a conditional mean is half its mean absolute
deviation, at most half the standard deviation.

For the stronger bound put \(g(s)=(\lfloor.89s\rfloor-1200)_+\)
on suffix length s remaining in the first block. For the first
confirmed stop at a batch end, all remaining paid slots there are
avoided. The threshold for its suffix telescopes as the sum of
subsequent decreases of g. Thus credit
\((g(s)-g(s-\ell))D'(k)\) on the next batch, charging the shortfall
of each possible stopping suffix once. For \(g(s)>0\), the convex
replacement applies also to \((g(s)-Y)_+\) by the identity
\((g-Y)_+=(Y-g)_++g-Y\). Under independent replacement the expected
number of deletions is at most \(.11s\). Bound its centered exponential
moment by the Poisson moment using \(1+u\le e^u\). With
\(\lambda=.012\) charge at most
\[
 \frac{\exp[-1-1200\lambda+.11s(e^\lambda-1-\lambda)]}{\lambda}
       +\delta(s).
\]
For zero thresholds charge zero. These inequalities remain valid
when the earliest successful position and the number of surviving
rows are dependent.

Both calculations subtract expected missing original ranks and all
cyclic omissions once, at most 66.074 / 108.735 jobs. The first bound
is \(n(1-\mathrm{fill})\). For the second, multiply the existing cyclic
loss by C, which covers the mean excess even on the padded list.
Divide the [minimum initial steps](gfn_symmetric_carry.md#step-and-price-limits)
times 6.313053088 ms by the T4-year length. Each irrevocable full
booking costs at least .0664546247 T4-year in this tariff. Subtract
the entire extra hour and one second per launch group from the
resulting credit.

## Reproduction

Run the [replay](gfn_launch_budget.py) with the
[offline environment](gfn_joint_exposure.md#checks-and-reproduction).
The replay exercised 31,980 outcomes including exhaustion and every
first winner on the small retained lists. It rejected four invalid
rank sequences. A separate 16,384 finite event and count comparisons
tested the deviations without assuming independence. Replaying each
full-size synthetic list at both widths took .132 and .127 CPU seconds
for the two densities. The comparison uses existing aggregate data
and no discovery workloads.

Final M4 run 2.68 CPU / 2.79 wall seconds, peak RSS 79,118,336 bytes.
Two earlier runs used 2.90 / 3.27 and 3.75 / 4.59. Independent planning
and replay used 4.36 CPU / 4.90 wall seconds, peak RSS 75,972,608 bytes.
A separate 60-digit replay integrated the disjoint masses of the
delivery distribution and reproduced the six upper prices and all
four suffix savings bounds.
No GPU or cloud resources were used.
