# Preparing the next job during the current span

## Protocol · December 21, 2026

Use the [32-way quotas](gfn_wave_quantile.md) at their achieved
unrounded scores with the [matched rates](gfn_ring_interval_cost.py).
Prior work ruled out [shorter spans](LEDGER.md) under the same
per-attempt incident law. The reserve for risks outside that law
cannot be reduced by adding up overlaps without a joint bound.
The [one-family sensitivity](gfn_prefix_recovery.md) already
measures an accounting change. Keep all those charges.

Test a second host buffer on one CPU lane alongside one T4. Run
each job to rejection or completion. Within one recovery block,
alternate two jobs and replace a completed job with the next
unused job. Respect ticket limits at rejection and order
confirmations by original rank. The pilot upper bound leaves
13 first starts plus at most 7 × 318 serial retries per block.
The [inherited allowance](prime_norm_window_wheel_quarticexchange.md)
contains 3,600 s for setup and transfer. Test 0, 1,800 and
3,600 seconds stageable per start plus an extra 60 seconds
serialized on every start. Keep the remaining setup and I/O
and price all overlapping host work. These are sensitivities.

* Exercise a dispatcher without looking ahead at outcomes.
  Check every prefix of small retry, terminal, quarantine and
  confirmation schedules with cap failures, early returns and a
  final singleton. Require a tight cold-start bound, a bound on
  held completions, and a failure of a policy that stages across
  a recovery boundary. Test protected checkpoint staging and
  cancellation with distinct immutable inputs, injected damage
  and a single host worker. Keep fresh draws at GPU dispatch.
* Recover both archived prices, all 13 probability checkpoints
  and every retry cap. Independently charge the [earlier
  check schedules](gfn_warp_checks.md) at the current phase
  rates, jointly maximizing the plain-step and mixed-check cost
  over the same valuations. Include the two tails, additional
  terminal work, both retry classes, proof, replay and audit.
  Require a positive saving even at the inherited widths,
  with no credit for overlap. Report wider spacings separately.
* Test the pipeline on the unchanged tariff alone first.
  The half-hour scenario must save 200 T4-years at each density
  after the extra charge. Check independent costs, break-even
  prep and throughput, and worst-case idle and cancellation
  costs. Require a separate sustained device experiment before
  using a concurrent price as the new baseline.

## Further test of the incident model

The [signed lift](gfn_pair_envelope.md) permits a clean
arithmetic alarm probability of \(2\cdot10^{-11}\) per
attempt. Its earlier delivery check slightly raised the
incident means. The current quota margin can be as small
as \(3.59\cdot10^{-11}\). Directly compare all 26 checkpoint
failure ceilings under *both* original Poisson laws, covering
the alarm in both retry and overload probabilities. A pilot
using the exact Poisson probability instead of the factorial
bound suggests enough slack. Also test the largest alarm
allowance compatible with that same overload cap. Use
outward intervals, require the old probabilities to remain
valid without rounding them, and keep the same charged work
at both densities. This is a robustness check. A larger
alarm ceiling earns no time credit.

## Alternating two jobs

Let C be the initial quota, J the global retry cap and S its
slow-interval subcap. A dispatch starts a fresh job or resumes a
single reserved retry. It continues through the next rejection
or completion. Within each [recovery block](gfn_prefix_recovery.md#first-prime-distribution)
use the [dispatcher](gfn_wave_dispatch.py) on the retained ranks
in increasing order. End each block at the smaller of its rank
limit and the retained length. Resolve outstanding reports in
rank order before starting another block.

Prepare the first start serially. During the first attempted
interval of a dispatch, prepare the other job's pending retry.
If there is none, prepare the next unused job of this block
if available. Use separate storage. At rejection reserve one
retry against the total and every applicable subcap before
returning its span index. On a refused reservation close the
dispatcher immediately. On eighth failure send the job for
independent replay and signal completion to the dispatcher.
Handle apparent positives in the same ordered queue. Stop
on a verified winner. An abandoned stage already has a unique
initial rank or a reserved retry ticket. Keep the trusted
identity, checkpoint, input, parent and digest through handoff.
Draw fresh randomness only after freezing the actual input.

At a block's last singleton each of at most 318 intervals
can require seven more starts. All other starts after the first
have a preceding distinct job to run under. Hence at most
\(K=13(1+318\cdot7)=28{,}951\) serial starts in total. The
maximum deferred rank gap is 2,226 completions. While an
older job remains unresolved each later dispatch needs a
different rejection of that older job. Both bounds are
attained in the [finite replay](gfn_wave_dispatch_check.py).
The 60 s charge must cover bookkeeping and out-of-order
storage including cleanup. The proof and replay queues keep
their full separate fees. One extra staging buffer suffices
in addition to storage for the two protected job states
and deferred reports. The device only runs one job at once.

The first attempt of a fresh job has a full span of \(2^{20}\)
steps. Every retry is priced at a full span even on a partial
tail. The cheaper phase alone budgets over 6,794 s per full
span. Transfer h seconds of each 4,625 s setup to a single host
lane. This requires *both* remaining serial preparation bounded
by \(4625-h\) and the concurrent part by h. A bound on host time
alone is insufficient. The retired hour included transfers. The
full 1,024 s I/O and one-second terminal allowances stay serial.
When a first attempt aborts early, allow the other stage to
finish. The maximum of its duration and actual first-attempt
duration is bounded by the cost already charged to the attempt.
A later confirmation, denial or cancellation cannot require an
additional staged job. The old setup bill for d paid starts,
including any abandoned standby, becomes at most

\[
 A(d)=(4625+b)d-h\max(0,d-K).
\]

Both slopes are positive, so fill to \(d=C+J\) before computing
the saving. A shorter search need not realize this difference of
hard ceilings. All proof, screening, checkpoint and audit charges
remain in the budget. The scenario requires a host preparation
lane able to run alongside GPU control at the assigned prices.
At h = 1,800 the staged work totals up to 267.904 / 270.607
host-years if CPU-bound throughout. At h = 3,600 these bounds
are 535.807 / 541.213. The host still performs all the work.
An empirical concurrent setup envelope is outstanding.

### Recovery coverage including clean arithmetic alarms

The [prefix risk argument](gfn_prefix_recovery.md#incident-and-retry-bounds)
conditions on the list, true flags and pre-attempt history,
including the interval being dispatched. A pending ticket
already has a preceding rejection. A denied request therefore
still requires the same number of rejections and the same
padded attempt bound. Classify each requested retry by the
interval that just failed, retaining both slow and terminal
caps and seven clean starts per contamination. A later job
cannot consume tickets from beyond the protected rank block.
The block ending at k covers at least the first
\(\max(0,k-(C-T))\) physical jobs for retained length T, as
used in the padded [width proof](gfn_wave_shared.md). A
cross-block dispatch would fail this argument. For example,
a later job could take the second of two retry tickets between
two failures of the first job.

Use the [signed guard](gfn_pair_envelope.md) inside each
attempt. Let \(x=.00622298,\ y=.000169825\). The probability
of any incident is bounded by \(p_0=1-e^{-x}\) and a hardware
overload by
\[
 v=\max(1-e^{-x}(1+x+x^2/2),1-e^{-y}(1+y)).
\]
The first term dominates. Include each clean guard alarm in
both events. If its conditional probability is at most e,
use \(p=p_0+e\) and any \(q\ge v+e\) for the two bounds,
with \(q\le q_0=x^3/6\). The previous overload count tail
at \(q_0\) remains valid. This union needs no independence
between the hardware incident and the guard.

Consider the first overload on the first true prime. With a
valid seed, continuing to another attempt without overload
requires a non-overloaded incident-bearing attempt. Given any
eligible history let a be its overload probability and c
its incident-or-alarm probability. If F bounds the remaining
failure probability, the recurrence is bounded by
\(a+(c-a)F\le q+(p-q)F\) since \(0\le F\le1\).
The charge is thus at most \(318q\sum_{i=0}^7(p-q)^i\).
Merely subtracting an *upper* bound on a from c to bound
the continuation probability separately would be invalid.

The [256-bit interval check](gfn_wave_dispatch_risk.py)
compares that first term against the old one. Charge the
increase \(318k(p^8-p_0^8)\), the difference in the two
Robbins retry bounds at \(318k+J\) trials and both new
sub-pool tails in full by Bernstein using k and 81k originals.
The former total tail is compared against the actual archived
formula, including the downward constant for \(2\pi\).
Omitting its numerical floor only lowers the old allowance.
All 26 checkpoints pass. Minimum unused probability at the
two densities is attained at the final checkpoint.

| Clean alarm ceiling | Common overload cap | Nominal margin | .99 margin |
| --- | --- | --- | --- |
| \(2\cdot10^{-11}\) | \(4\cdot10^{-8}\) | \(5.2685392\cdot10^{-8}\) | \(5.2685390\cdot10^{-8}\) |
| \(q_0-v\) | \(q_0\) | \(2.5898864\cdot10^{-13}\) | \(2.4024206\cdot10^{-13}\) |

The latter alarm ceiling is \(1.8699203787435258\cdot10^{-10}\)
rounded down, over nine times the original allowance. It is the
limit for this particular common overload cap. An independent
192-bit replay agreed. The changed ceiling does not raise the
campaign score. Preparation faults outside the prior trusted
controller model still require the existing execution allowances.

## Repricing on the same valuations

Use the same 3.6 million inputs and the [3,129,803 measured
46-bit survivors](gfn_wave_transfer.md). Both scores retain
the conditional 79-bit hazard, subsequent screen, valuation
and delivery assumptions. Original and .99 density use
1,569,772 / 1,585,636 jobs and 3,127,114 / 3,158,640 retry
starts, with 1,009,842 / 1,018,656 slow places and 12,000
terminal retries. The same modeled probabilities of discovery
and proof are .5000882500666299497 and .5000884633236024510.
The main rates in milliseconds are 6.48008869930816857
mixed and 6.51993273160819188 plain.

For \(B=\sum(3+a)\) with \(0\le a\le6\), at most \(310C-8B\)
of the first \(316C\) intervals can contain mixed steps.
Every other full interval gets the cheaper plain check.
For mixed and plain check prices m and p in seconds the
combined slope in B is
\(2^{23}(r_p-r_m)-8(m-p)\), where r denotes seconds per
primary step. The three slopes are +291.906141, +295.935929
and +320.600462. Thus maximize at the **upper** valuation cap
already used for the step price. This yields 421,058,944 /
425,581,936 mixed and 74,989,008 / 75,479,040 pure checks.
For a shorter list, the count bound first applies to its
actual length and valuation. The coefficient of length is
positive, the total width-adjusted step charge is bounded by
the [vacancy argument](gfn_wave_shared.md), and its valuation
is bounded by the same cap. The calculation fills vacancies
before taking a discount.

There are at most \(8(4+a)+1\le81\) intervals per job that
are not full mixed spans, since the pure suffix has
\(8(4+a)2^{20}-1\) steps and rebalancing short tails preserves
the count of intervals. The archived 81k check therefore covers
the slow subset. For per-retry charges f and s with \(s\ge f\)
use \(Jf+S(s-f)\). This bound works even with zero actual fast
retries. Preserve every terminal charge. Keep the old rounding
slack on mixed retries and add two microseconds per job in
the initial transfer. The [weighted check](gfn_warp_checks.md)
also pays 112.190673603 seconds per job and 1,438,901.4842952765
extra seconds overall for its terminal correction, recovery
and replay. Both plain tails retain their original caps.

| Per-arm reduction in T4-years | Direct nominal | Retry nominal | Direct .99 | Retry .99 |
| --- | ---: | ---: | ---: | ---: |
| Original widths | 21.051079 | 3.013539 | 21.218918 | 3.045865 |
| Retuned geometric | 80.801797 | 3.286688 | 81.577747 | 3.321944 |
| Weighted | 141.425396 | 3.616433 | 142.840628 | 3.655227 |

The original widths need no new cadence or concurrency
assumption. The 24.064618 / 24.264783-year difference
tightens the accounting envelope under the existing prices
by .021347% / .021312%, or 1.000214× / 1.000213×.
The two alternative schedules depend on sustaining those
prices at longer sample spacings and, for the weighted
version, on the corrected terminal and extra wide storage.

## Conditional hard budgets in T4-years

Each row includes the full screen, retries, 41 recovery pairs,
164 independent powers, proof, audit and original extra days.
The serial column keeps all setup charges. The next three
columns include an additional 60 s on each of C+J starts.
The two timing assumptions are applied to the same schedules
using actual volumes. The separate 1.72% split-device pilot
and wider screen are excluded.

| Density and check | Serial | h = 0 | h = 1,800 | h = 3,600 |
| --- | ---: | ---: | ---: | ---: |
| Original published | 112,729.032848 | 112,737.962968 | 112,471.710687 | 112,205.458405 |
| Original exact counts | 112,704.968230 | 112,713.898350 | 112,447.646069 | 112,181.393787 |
| Retuned geometric | 112,644.944363 | 112,653.874484 | 112,387.622202 | 112,121.369920 |
| Weighted | 112,583.991018 | 112,592.921138 | 112,326.668857 | 112,060.416575 |
| .99 published | 113,852.375993 | 113,861.396215 | 113,592.440876 | 113,323.485537 |
| .99 exact counts | 113,828.111210 | 113,837.131432 | 113,568.176093 | 113,299.220754 |
| .99 retuned geometric | 113,767.476302 | 113,776.496524 | 113,507.541185 | 113,238.585847 |
| .99 weighted | 113,705.880138 | 113,714.900360 | 113,445.945022 | 113,176.989683 |

Against the corresponding serial ceiling, the schedule alone
breaks even at h = 60.372127 / 60.368387 s rounded up. If
nothing can overlap it costs 8.930120 / 9.020222 more T4-years.
At h = 1,800 it saves 257.322161 / 259.935117, .228266% /
.228309%, factors 1.002288 and 1.002289. The extra serialized
time beyond b that would erase this is 1,728.905 / 1,729.016 s
per start. At h = 3,600 the saving is 523.574443 / 528.890456.
Charging the 60 s per span instead of per start alone would
consume more than the entire scheduling benefit.

The weighted scenario at h = 1,800 saves 402.363991 /
406.430971 T4-years, .356930% / .356981%, or 1.003582×
at both densities. Across all billed steps about 24.12
additional microseconds apiece consumes the whole gain.
The h = 3,600 scenario saves 668.616273 / 675.386310 years,
.593118% / .593212%, or 1.005967× / 1.005968×.
The difference is hypothetical until setup decomposition,
contention, trusted staging and sustained prices are measured.

## Checks and resources

The finite controls exercise 81,228 cases and 250,456 dispatch
prefixes, including 58,110 denied reservations, 72,022 canceled
stages and 19,606 in-order early stops. They attain the serial
bound in 324 small complete schedules. The host replay extracted
the actual first 1,048,577 exponent bits on both archived grids
and reproduced the 3,197-bit headers. It ran two half spans per
job on two 30-bit moduli with the existing compiled transition,
two direct rows, a third diagnostic row and a separate power
oracle. It deliberately rejected three attempts, restarted both
jobs from their protected records, and completed rank one before
rank zero. Endpoints in rank order were (368494659, 347249438)
and (772597022, 592105479). A separate run stopped with a
prepared job pending. Six wrong checkpoint bindings were rejected.
One preparation thread ran alongside the scalar test. These
checks exercise scheduling and restart. They cannot measure h
on a T4 or validate a complete candidate.

The independent FIFO simulations covered 289,296 small histories
and 333,990 dispatch prefixes under shorter and longer stage
durations. A separate run against the implemented dispatcher
checked 63,132 prefixes across all three caps. Independent
decimal pricing from primitive operation counts agreed to
the displayed precision. The first transfer used the actual
upward-rounded repeat charge. The final transfer retains its
164 ns slack on every reduced retry, raising prices by about
\(1.2\cdot10^{-8}\) T4-years.

The two direct price replays took 4.43 M4 CPU / 4.90 wall
seconds combined, peak 86,654,976 bytes. The dispatcher checks
used 1.59 CPU / 2.02 elapsed seconds, peak 75,382,784 bytes.
The signed risk replay used 1.75 CPU / 1.78 elapsed seconds,
peak 77,938,688 bytes. Separate feasibility pilots, independent
controls and review are additional. No cloud use in this study.
The [online arithmetic trial](gfn_fold_reuse.md) retains its
frozen price comparisons. Preparation overlap requires its own
comparison with full-size jobs, setup and transfer timers,
adversarial retry positions and unmodified isolated controls.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_dispatch.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_dispatch_check.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_dispatch_risk.py
~~~

## Separate opportunity in the rounded input

The maximum 40-bit product at rank 3.6 million also bounds every
later survivor. In the [earlier moment calculation](gfn_grouped_draw.md)
this improves the deviation distance from 5,388.17 to over
5,830.29. At t = .016 the pilot passes 256 positions with four
independent words, and 512 with six. These would need 64 KiB
and 48 KiB of fresh input per table. The 1,024-position trial
with eight words fails this test. Compare the surviving
proposals with the existing 128 KiB and 96 KiB methods.
Recheck all coefficients against scalar evaluation, measure
fresh generation including expansion on a low-priority host
thread, and check virtual device traffic. Quantify the price
ceiling before any device decision.

### Input comparison protocol before compilation

Use four layouts at 128, 96, 64 and 48 KiB in all 24 orders.
Use fresh words, one output and the tiled host expander.
Include random-source reads and consume the output after
each timer. Check the two new 16-bit polynomial layouts by
independent Horner evaluation and a changed coefficient.
Require a lower total and peak and at least 18 paired wins
against the faster of the two existing grouped layouts to
advance a new one. The previous 10 ms device fee floor
already binds for both older grouped arms, so this experiment
can supply an input volume reduction and host timings only.
Use neither pilot for campaign credit.

### Additional arm before compilation

Independent review found a stronger bound using the tradeoff
between the absolute size of a normalized digit and its variance.
Test the 512-position cubic too. Require independent approval
of all bounds for the current list and for the full original
strip under the respective quotas. Use all 120 orders for
five implementations, with the 18/24 win threshold scaled to
90/120. Keep both original proposals in that comparison and
report every arm. Use the actual support of 512 distinct points
over the 65,536-element field. Include a repeated-byte control.

### Extra 24 KiB trial after the five-arm comparison

The 32 KiB cubic won 120 of 120 comparisons, taking 124.793709 ms
against 171.696619 ms for the faster older grouped expander.
It also passed the connected full-width controls. An independent
calculation proposed a separate bound on self groups, allowing
1,024 positions per six terms at the actual quota endpoint.
It uses the sixth moment of the sum of the *individual*
worst-case squared errors before forming pairs. Verify it
independently. If it passes, compare its 24 KiB input directly
against 32 KiB, using 40 pairs in alternating order, one
warmup pair, and the same buffer, field and timing controls.
Require lower total, median, peak and at least 30 paired
wins to prefer it in host expansion. Repeat the original
five-arm comparison separately for reproducibility. Check
maximum seed pressure on the full lists and report any
transfer limit.

### Short seed certificates

The [rational verifier](gfn_wave_seeds.py) checks the digest of
all 256 endpoints and the eight group maxima. The ordered
3.6 million inputs have \(D\le56{,}032{,}534{,}376\).
The base \(B=16D\le896{,}520{,}550{,}016\) also covers
both physical timing cases. In the notation of the [signed pair
argument](gfn_grouped_draw.md#a-bound-on-each-perturbed-pair),
the digit radix is \(C=B^4\). Adding
\(.495Q(B_{\max}^{-8}-C_1^{-2})\) to the old 5388.17
threshold gives 5830.294851 or more. Here \(C_1\) is the old
maximum digit radix. Keep every other allowance.

Group indices by residue modulo \(G=N/g\) for \(N=2^{21}\).
Choose d fresh independent uniform 16-bit coefficients for each
column after fixing the input, including on retries. Evaluate
the polynomial of degree at most \(d-1\) at the g distinct
elements represented by integers 0 through \(g-1\) in
\(\mathbb F_2[X]/(X^{16}+X^{12}+X^3+X+1)\).
The [long division control](gfn_wave_seeds.cpp) found all
65,535 nonzero residues among successive powers of X before
the first repeat. Thus every nonzero residue is invertible.
Byte indexing would repeat point zero at 256. Vandermonde
interpolation gives independence on any d distinct positions.

At tilt .016, the original grouped bound gives the following
results. The right column uses the older 3.8 million shift-one
list at distance 5544.70 or more.

| g | d | Fresh KiB | Exponent floor here | Span risk below | Earlier list exponent |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 256 | 4 | 64 | 56.713 | 1.031335 × 10⁻¹² | 52.144 |
| 512 | 6 | 48 | 56.558 | 1.204247 × 10⁻¹² | 51.989 |

Both earlier-list exponents fall short of the original
\(2\cdot10^{-11}\) target at this tilt. A first smoke check
used 52 as an upper bound for both. The corrected check
uses 53. The original bound gives a negative exponent for
\(g=1024,d=8\) even on the retained population.

#### A joint bound for size and variance

In a reflection orbit with c unordered off-diagonal pairs,
write \(S=\sum 2(X-\mathbb E X)\) using the worst perturbed
signed products from the pair argument. For each of its 2c
coordinates put \(r_i=\{x_i/C\}\), \(z_i=|r_i-1/2|\),
\(w=\sum_i z_i^2/(2c)\). Let \(M_i\) be the largest absolute
normalized residual over all allowed perturbations of that
floor, before the incoming carry. This depends only on its
own draw. Pad missing diagonal positions with zero variables
and \(z_i=0\).

Set \(\delta=2^{-19}+64002/C_0\),
\(\rho=1/65536+1/2130706433\), \(u=.250031\),
\(\gamma=.000015264\). We have
\[
 M_i\le .500004+z_i,\qquad
 \mathbb E M_i^2\le u-z_i^2,\qquad
 |\mathbb E X|\le\gamma .
\]
Indeed the two usual residual magnitudes are at most
\(1/2+z_i\). An extra floor is possible only within
\(\delta\) of an endpoint of the fractional interval and
increases this bound by at most \(2\delta\), including for
the negative unit. The ideal second moment is bounded by
\(r_i(1-r_i)+\rho\). Charge a further
\(\rho(1+\delta)^2\) for the ambiguous draw. The previous
pair calculation gives \(\rho+4\rho^2<\gamma\).

Use \(2M_iM_j\le M_i^2+M_j^2\) and Cauchy on the mean
of the z values. For variance use independence within
a pair and \((u-x)(u-y)\le u^2-u(x+y)/2\) for
\(x,y\in[0,u]\). Together with the original bounds this gives
\[
 |S|\le A=c\min\{2.00004,2[(.500004+\sqrt w)^2+\gamma]\},
 \qquad V\le c\min\{.250031,4u(u-w)\},
\]
where V bounds the sum of pair variances. Bin \(\sqrt w\)
in 64 intervals \([i/128,(i+1)/128]\), using the left
endpoint for V and the right for A.

Use the [moment majorant](gfn_grouped_draw.md#matching-a-finite-number-of-moments)
with V in place of the sum of uniform variance bounds and
\(b=2.00004\) for each term. For matched even order j use
\[
 H=\sum_{\ell=2}^{j-1}M_\ell(V,b)t^\ell/\ell!
    +M_j(V,b)t^j\phi_j(tA),\qquad
 \phi_j(x)=\sum_{\ell\ge0}x^\ell/(\ell+j)! .
\]
Only the final remainder uses the new absolute bound. H bounds
the excess of the moment generating function over one. Maximize
over bins, then use the increasing upper bound
\(\log(1+H)\le H-H^2/2+H^3/3\). A pair of distinct reflected
groups has g contributions independent through order d.
At most two groups reflect to themselves, each with at most
\(g/2\) contributions independent through order \(d/2\).
Use order two for the self groups. Charge \(G/2\) ordinary
orbits and two self groups, which have independent inputs.

#### Self groups with six coefficients

For \(g=1024,d=6,c=512\), six individual squared residual
maxima are independent even though only three pair products
are guaranteed independent. With \(l\) the left bin endpoint,
put \(a=1.000004\), \(m=2c(u-l^2)\), \(h=m+2c\gamma+c/2\).
Then \(S\le\sum_i M_i^2+2c\gamma\). The squares lie in
\([0,a]\), their mean sum is at most m and their summed
variance is at most am. For \(S>h\) the sum exceeds its
expectation by at least \(c/2\). The sixth centered moment
is at most
\(M_6(V,b)=Vb^4+25V^2b^2+15V^3\) with \(V=am,b=a\),
by the same majorant. Bound the order-two remainder below
the cutoff by monotonicity of \(\phi_2\), and above it by
\(e^{tA}\) times the sixth moment tail. Use the smaller of
the original H and
\[
 t^2 V_{\rm pairs}\phi_2(th)
     + e^{tA} M_6(am,a)/(c/2)^6 .
\]

| Fresh KiB | g, d | t | Worst bins, ordinary / self | H ordinary / self |
| ---: | --- | ---: | --- | --- |
| 32 | 512, 4 | .0162 | 3 / 54 | .01747088537 / .12157196761 |
| 24 | 1024, 6 | .0142 | 0 / 23 | .02641502010 / .43381832966 |

Subtract the summed log bounds from t times the distance,
round down to .001 and charge \(2N(2^{20}+683)\) slots.
The rational calculation bounds the exponential denominator
below by its nonnegative terms through order 150. Independent
224-bit interval calculations confirmed the bounds.

| Fresh KiB | Distance used | Exponent floor | Span risk below |
| ---: | ---: | ---: | ---: |
| 32 | 5830.29 | 58.749 | 1.346407 × 10⁻¹³ |
| 32 | 5544.70 | 54.123 | 1.374746 × 10⁻¹¹ |
| 32 | 5388.17 | 51.587 | 1.736174 × 10⁻¹⁰ |
| 24 | 5830.29 | 55.358 | 3.998239 × 10⁻¹² |

Both new arms meet the original alarm budget on the retained
inputs. The full-strip 32 KiB result needs the higher ceiling
derived above and its conditional incident assumptions. The
24 KiB result applies to the retained range and both timing
cases. These are probabilities of a clean guard alarm under
fresh uniform draws. Primality still requires the original
proof and independent verification.

### Host preparation and limits on time savings

The generated header reuses the [tiled expander](gfn_draw_expand.cuh)
with 16-bit field operations and separate group sizes and degrees.
The C++ verifier checked every one of 2,097,152 entries per layout
against scalar Horner evaluation by polynomial long division.
It included isolated coefficient bits, zero and all-one columns,
the exact change from flipping a linear coefficient and agreement
between tiled and individual expansion. Independent shift-XOR
evaluation checked the full 128, 32 and 24 KiB tables.

For 32 and 24 KiB, Clang with undefined behavior checks also ran
the signed carry and two consecutive full squares at each tested
boundary. Each arm passed four boundaries with positive wrap
controls at \(D=55{,}826{,}137{,}939\), shift four, and five
at \(D=425{,}666{,}959{,}249\), shift one, including the
independent reference and damage tests. These are arithmetic
checks on selected inputs.

M4 single-thread timings include fresh reads from /dev/urandom
and expansion. One 4 MiB output buffer was shared. All words
were consumed after each timer. Each run used all 120 orders
once after a warmup. Each cell gives total / median / peak ms.

| KiB | Run 1 | Run 2 | PTX instructions per table |
| ---: | ---: | ---: | ---: |
| 128 | 171.696619 / 1.428104 / 1.646583 | 181.493537 / 1.528334 / 1.567833 | 10,633,216 |
| 96 | 214.312916 / 1.795104 / 2.047416 | 226.541540 / 1.903145 / 1.931375 | 12,541,952 |
| 64 | 141.043786 / 1.174062 / 1.351667 | 149.996751 / 1.266188 / 1.372292 | 8,364,032 |
| 48 | 155.520124 / 1.285375 / 1.415792 | 161.192416 / 1.341646 / 1.361167 | 9,207,808 |
| 32 | 124.793709 / 1.032334 / 1.136333 | 129.858006 / 1.081313 / 1.109667 | 7,479,296 |
| 24 | Separate comparison below | Separate comparison below | 7,952,384 |

The 64, 48 and 32 KiB variants each won all 120 paired
comparisons against the faster old arm in each run. Their
respective reductions were 17.85%, 9.42%, 27.32% in run one
and 17.35%, 11.19%, 28.45% in run two. The corresponding
32 KiB speedups were 1.376× and 1.398×. Clang 22 PTX showed
the expected d loads and g stores per group without calls
or local storage. At 128 threads per block the 24 KiB arm
launches only 16 blocks compared with 32 for 32 KiB. Native
execution time needs a device measurement.

| KiB | 40 alternating pairs, ms | Independent 24 trials per arm, ms |
| ---: | ---: | ---: |
| 128 | Outside pair | 37.512375 / 1.498875 / 1.976458 |
| 32 | 43.290748 / 1.082354 / 1.093042 | 26.530621 / 1.060395 / 1.420959 |
| 24 | 39.006998 / .973125 / 1.028666 | 27.565041 / 1.112250 / 1.523083 |

The 24 KiB arm passed the paired criterion, winning 40/40
with 9.8953% less host time (1.110×). The independent warmed
comparison cycled through all six three-arm orders four times.
Both short inputs beat 128 KiB in 24/24 trials, saving 29.275%
(1.414×) for 32 KiB and 26.517% (1.361×) for 24 KiB.
The ranking **reversed**. The 32 KiB arm won 21/24 against
24 KiB and won both halves. The 24 KiB arm took 3.899% more
time overall. The smaller seed reliably cuts bytes. Its
additional timing advantage failed replication.

For the main jobs at the original cadence, let C be the paid
job cap and J the retry limit from the [32 subdivisions](gfn_wave_quantile.md#repriced-checkpoints).
A physical upper bound is \(683(318C+J)\), giving
343,080,878,630 / 346,547,976,504 table preparations for
nominal / .99 density. Moving from 96 to 24 KiB cuts fresh
bytes by 75%, from at most 33.726 / 34.067 to 8.432 / 8.517
decimal PB cumulatively. Expanded output still uses 4 MiB per
table. These traffic figures are cumulative over the budget.

The original fee sensitivity uses \(683(318C+1.05J)\) billed
equivalents. Each millisecond costs 10.874961 / 10.984861
T4-years. The entire 23.203218 ms allowance is 252.334091 /
254.884120 T4-years, about .224% of the modeled total. The
[previous grouped timing](gfn_grouped_draw.md) already
reached the 10 ms minimum for both older arms. Moving from
the original fee to this floor in isolation would save
143.584481 / 145.035512 T4-years. The new arms add zero
under that rule. Keep the full-search estimates as priced
above. Test preparation with checks and sustained arithmetic
together before applying any isolated saving.

| M4 measurement | CPU s | Wall s | Peak bytes |
| --- | ---: | ---: | ---: |
| First build, checks and comparison | 3.09 | 3.75 | 123,584,512 |
| Repeat including 24 KiB pairs | 4.07 | 4.64 | 127,483,904 |
| 32 KiB connected | 13.81 | 14.56 | 369,344,512 |
| 24 KiB connected | 14.26 | 15.05 | 369,360,896 |
| Separate three-arm control | 1.26 | 1.59 | 114,343,936 |

Pilot calculations, independent interval checks and review
are additional. To reproduce the main checks use the pinned
offline Python command above with these arguments in turn.
The current harness includes both host timing comparisons.
The original 32 KiB connected run preceded the numeric selector.

~~~text
gfn_wave_seeds.py
gfn_wave_seeds.py --connected 32
gfn_wave_seeds.py --connected 24
~~~
