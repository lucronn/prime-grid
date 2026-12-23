# Limiting the cost of a quiet period after retry grants

## Protocol · December 21, 2026

The [100,288-grant policy](gfn_wave_retry_trigger.md) avoids
the no-grant cost but can still spend more than 189 T4-years
on a midpoint suffix with no subsequent retries. Keep the
activation threshold. Switch back permanently when the
extra conservative charge for split work first reaches a
preset limit. Use physical job boundaries only and keep the
original caps, two density scenarios, full proof, replay,
audit and screening. The controller has to protect its mode
and counters. Test whether 45 T4-years suffices. Find the
smallest passing whole-year limit by this certificate as
a sensitivity. Keep the 45-year test separate.

* Require the low-incident protection through 100,287 grants,
  and the absolute saving of the original trigger at full
  allowances under its worst check mix. Use the conditional
  incident ceiling through the stop and at all later attempts.
  Bound the probability of spending that much after stopping
  by less than 10⁻²⁵, uniformly over the first crossing.
  Reuse the existing headroom at all 13 checkpoints only
  after checking it for both alarm rates and both densities.
* Charge ordinary scaled verification on every unsplit job,
  every unsplit retry and the terminal reserve. Compare both
  methods using the same hardware fees. Check the grant price
  floor and one-job overshoot. Include adverse count histories
  with no grants, early exhaustion, one grant per job followed
  by silence, and complete usage. Test the potential bound
  exhaustively on a reduced horizon. Reject any unconditional
  saving claim if a physically admissible history reverses it.
  No empirical rate assumptions beyond the previous ceilings.

## Result

The [audit](gfn_wave_grant_limit.py) limits the extra charge
relative to scaled unsplit work at identical job and retry counts
to **45.012014 T4-years** rounded up, under the existing recovery
events. On the quiet suffix below the prior permanent switch
would cost at least 187.87 extra years. The new rule costs
44.72–45.01. At zero grants both controllers use only the
ordinary scaled verifier. At high usage some histories still
lose money. The reduction against the full-budget control below
depends on the conditional incident model and its delivery
allowance. Expected hardware time remains unknown.

| Conditional serial price | Nominal | .99 density |
| --- | ---: | ---: |
| Jobs C | 1,562,424 | 1,578,221 |
| Grant cap J | 3,112,512 | 3,143,905 |
| Prior wider unsplit T4-years | 112623.480312 | 113741.961589 |
| Ordinary scale surcharge | 1.315559 | 1.328858 |
| Wider scaled unsplit | 112624.795871 | 113743.290447 |
| Bounded policy, conditional upper cost | 112535.807783 | 113653.136004 |
| Saved vs scaled unsplit at full budget | 88.988088 | 90.154443 |
| Percent saved | .079013% | .079261% |
| Speedup | 1.000791× | 1.000793× |
| Saved vs earlier unscaled wider budget | 87.672529 | 88.825585 |
| Original trigger guarantee vs that budget | 87.668879 | 88.821936 |

Shown prices are rounded. The full calculation uses the
[serial tariff](gfn_skip_slope_price.py), archived matched
screen prices, fixed audit, proof and replay, reserves and
[adverse receipt costs](gfn_skip_signal_scale.md#combined-sensitivity-with-protected-recovery-records).
Both scenarios keep the [wider lists and modeled delivery scores](gfn_wave_late_signs.md#results-at-the-same-modeled-odds).
Against the original matched schedules at 112,704.968230 /
113,828.111210 T4-years this gives 169.160447 / 174.975206
years saved, .150091% / .153719% or 1.001503× / 1.001540×.
The separate always-split full-budget calculation gives
112,524.879600 / 113,642.206628 years. It exposes the entire
list to extra checks when few retries occur. None of these
prices includes a speed credit for [direct arithmetic](gfn_skip_direct.md).

## Controller and paired charge

Use serial dispatch in the original order within the 13 protected
blocks. Keep the original grant, slow, terminal, quarantine and
delivery caps. Compute the switch on the trusted controller.
Persist the mode and cumulative counters across restarts.
Consume every claimed job including a loss or quarantine.
Consume every granted start, even if canceled or prepared
and subsequently lost. One in-flight job is allowed. The
schedule assumes the switch fits within the existing setup and
record charges. Charge any extra transition expense separately.

Finish the job that reaches 100,288 grants in ordinary mode.
At most \(U=100287+318\cdot7=102513\) grants precede split
work. At least 46 jobs precede it since 45 jobs allow only
100,170 grants. Keep the same mode throughout each job.
While split let t count charged split jobs and s their paid
retry grants. At each job close switch back permanently when

\[
 G(t,s)=At+fs-c(s-E)_+\ \ge B,\qquad
 B=45\cdot31557600,\quad E=155000.
\]

The [ordinary scaled verifier](gfn_skip_scale_checkpoint.py)
adds 25.161871207 seconds per job, .70745294235 per retry and
416.58435 once for the terminal reserve. The terminal increment
is common to both arms. Subtracting those first two fees from
the [split upper charges](gfn_wave_retry_trigger.py) leaves

\[
 A=4080.203595414,\quad f=168.47362427030,\quad
 c=(2^{20}-524801)\cdot .00648008869930816857 .
\]

Use the maximum check mix on every split job. The short
credit follows the [attempt proof](gfn_wave_bisect_price.md)
and reserves all E exceptions even if some arose earlier.
The debit can increase by at most \(A+2226f\) on any job,
including a final partial job. Dropping all new short credits
still gives that bound. A quiet path with one fast rejection
on each of the first 100,288 jobs and none thereafter reaches
the limit after 348,045 split jobs. The range from the minimum
and maximum check mixes is 44.720807–45.000078 years.
Zero through 100,287 grants cannot trigger any split work.
Five separate ordinary rejections per job until exhaustion
with a partial last job use every grant in the first block.
In that history the peak debit is 4.835593 years, and full-list
savings against the scaled control exceed 91.80 / 92.96 years.

## Full-budget bound

Let \(r=c-f\), let m be missing grants out of J, and let
\(S=-G(C-46,J-U)>0\). Before any permanent stop
\(s\ge J-m-U\). The upper debit is therefore at most

\[
 A(C-46)+fE-r(J-m-U-E)_+\le -S+rm.
\]

At each paid length, width, check and valuation vertex pad the
actual slow count with m additional fast grants. This stays
inside the full tariff. The maximum over the allowed slow
counts dominates this padded vertex by linearity. Each missing
grant therefore frees at least
\(D=4625+1.05\cdot2^{20}\cdot .00648008869930816857\)
seconds, over 11,759.60 and greater than r. This ignores
positive verification fees. The exact replay found
11,841.800148 s per missing grant, with additional relief
below the slow cap. It checked zero, one, half, both neighbors
of the slow cap, the slow cap itself and one below J in both
cases. Keep all fixed charges. Setup alone would be too small
for the stopping argument.

After deactivation the same absolute budget holds whenever

\[
 m\ge M=\left\lceil(B+A+2226f+S)/D\right\rceil.
\]

M is 359,598 / 362,728. The remaining case needs a future
surge of rejections. At a first crossing

\[
 t\ge t_0=\lceil(B-fE)/A\rceil=341645,\qquad
 s\le s_*(t)=(At+cE-B)/r .
\]

The second bound includes \(s\le E\) because \(s_*(t_0)\ge E\).
Given only the history through that job there are at most
\(N=318(C-t)+J\) future attempts, padding unused slots with
zeros. Work with the original per-attempt conditional incident
and alarm bound \(p=1-\exp(-.00622298)+e\) in either mode.
Outside the already charged overload event at most \(7\cdot41\)
future rejections need no incident or alarm. Thus a violation
requires at least

\[
 J-M+1-U-s_*(t)-287
\]

affected future attempts. Its excess g over Np increases with t
because \(318p>A/r\). The variance bound Np decreases. The
Bernstein bound \(\exp[-g^2/(2(Np+g/3))]\) is largest at
the earliest t. Apply it conditional on the actual stopping
history, then average once over that history. The argument
uses the deterministic implication outside the overload event.
Conditioning on future delivery success could change p.

At the larger alarm rate g exceeds 67,497 / 64,401. The
additional tail bounds are below \(1.67\cdot10^{-404}\) /
\(7.99\cdot10^{-364}\) at the proposed 45-year limit. The
first passing whole-year limits by this certificate are 41 /
42. At 40 nominal the bound is .013991 and at 41 it is below
\(1.76\cdot10^{-26}\). At 41 for .99 density the bound is
\(7.73\cdot10^{-18}\) rounded up, falling below
\(3.26\cdot10^{-62}\) at 42. Both alarm rates gave the
same whole-year crossings. A failed bound at a lower limit
leaves the actual risk there open.

These results bound a cost overrun with the original caps.
A controller enforcing a fixed lower budget can deny grants
above J−M after the permanent stop and debit the delivery
risk of the first such denial. The same rejection threshold
includes the denied request. The crossing itself has consumed
at most J−M by the positive future gap. Keep all other caps.

## Lost receipts and delivery

Allow 1,000 [lost tickets](gfn_wave_receipts.md) and one
in-flight charge at full price in the 130,000 exception reserve.
Even \(100000+16\cdot41+1001<130000\). Under the original
conditional loss rates \(d=1.5\cdot10^{-10}\) at the ordinary
alarm rate and \(7\cdot10^{-16}\) at the high rate, Bernstein
on 510 million slots at 1,001 losses gives less than
\(10^{-100}\). Include the separate first-prime debit \(320d\),
the dispatch tails \(1.1\cdot10^{-22}\) and \(10^{-25}\)
for lost-ticket excess plus the extra stopping tail. All 52
checkpoint, density and alarm combinations pass the [original
risk replay](gfn_wave_bisect_price.py). The smallest remaining
margins at the two alarm settings exceed \(4.68539\cdot10^{-9}\)
and \(2.56405\cdot10^{-14}\). The stopping tail is incremental
to those earlier charges. It is conditional on the incident,
loss and accounting assumptions. There is no unconditional
same-history improvement.

## Reproduction

Run gfn_wave_grant_limit.py and gfn_wave_bisect_price.py with
the [one-thread offline prefix](gfn_wave_bisect_price.md#reproduction).
The first script uses exact rational thresholds, decimal fees
and 256-bit Arb bounds. It enumerated every affordable prefix
through eight jobs in a reduced model. Of 54,071 prefixes,
53,591 ran split work and 22,923 stopped. An independent
review checked the first crossing, price slope and ordering
assumptions. Two M4 passes took 4.92 and 4.87 CPU seconds,
5.22 and 5.32 elapsed, peak RSS 95,354,880 bytes. The existing
312-prefix control and risk regression passed in .20 CPU
seconds, .38 elapsed, peak 46,317,568 bytes. No device work
was needed for the price replay.
