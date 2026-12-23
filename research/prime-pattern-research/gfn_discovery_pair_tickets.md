# Paired checks with one charge per fault and one repeat per flag

## Protocol set before the replay

Test one combined change to the [paired controller](gfn_discovery_pair_check.md).
Use the same 149 pairs, unpaired last 20 spans, three terminal decisions,
eight paid retries per span, protection of immutable records, and independent
adjudication. Count the tickets by actual faults outside marked regions.
Require a canonical residue comparison at the midpoint. Charge 32 tickets
for each marked unit including its immediate successor, 12 penultimate
overloads, and 12,000 paid terminal attempts. Charge each counterfactual
clean-trajectory guard crossing as an overload.
Check the entire attempted prefix through the first denied request.

Send every flag, including a quarantine, to one freshly initialized,
unpaired repeat. Promote a positive or inconclusive repeat for full
adjudication. A complete negative leaves the job unresolved. Price every
repeat at 2,400,000 seconds with at most 20 paid attempts total and eight
per span. Keep all 82 original generic powers for winner and disputes,
three additional independent pairs for earlier composites, 41 wide
paths, 100 audit years, and one day for each of pairing and screening.
Use the 5% inflated incident ceilings on every repeat, conditional even
on the first flag. Charge a single-repeat loss at the first exact target
and a tail for the fourth earlier composite promotion. Stop if the fourth
full adjudication fails. Require each fixed tail exponent to reach 22.

Compare against the [42-bit reference](gfn_discovery_prefix42.md)
at each of the three full-precision targets, extending only the last
capacity at its frozen rank. Use 160 overload slots, or 166 at .95
density with incident inflation 1.05. Charge the old six-tail allowance
even if fewer are needed. Check both adjacent scores and price the extra
jobs above the published paired work sums at the maximum phase rate times
332,824,911 steps. Verify the repeated-peak branch with a bound from
disjoint rank intervals. Cross-check the integration bill by independent
marginal arithmetic. Include the 25% late-screen, 5% slower primary,
5% higher incidents and slow ordinary-verifier sensitivities. Compare
also with the previous two-repeat policy. Require a positive saving at
matched delivery throughout.

Exercise the real paired controller on logical histories through eight
failures, including suffix invalidation, quarantine and denied requests.
Try a counterexample with an inconsistent representation of an equal
midpoint. Replay short flag lists and the full limits, and compare the
promotion and repeat bounds with finite binomial sums. Use archived
charges and argument-level checks on one low-priority CPU thread.
Keep the 43-bit screen and reserved panels sealed. Any gain remains
conditional on the device exposures, controller integrity and tariffs.

## Result

The [controller and tariff replay](gfn_discovery_pair_tickets.py)
puts the nominal ceiling at **95,667.890857 modeled T4-years**.
The 42-bit reference is 95,750.485438. The saving of 82.594581
years is .086260% or 1.00086335×. Of this, 22.626102 years
are incremental over the [two-repeat policy](gfn_discovery_pair_check.md#screening-later-flags).
The new schedule needs 37 more primaries and 30,422 fewer paid
attempts than that policy. Its conditional delivery bound is
.500089172032104. Keep the reference for planning pending a
production test of the rates, isolation and recovery assumptions.

## When one fault buys one ticket

Use the [two-row proof and controller](gfn_discovery_pair_check.md#controller-and-budgets).
Resolve individual verdicts before any repairs. A provisional B
survives only when both of its individual checks pass, it is
nonzero, and the final A checkpoint has the same protected,
canonical residue as B's seed. Each original pair is one unit,
each unpaired original is one unit, and every paid attempt
is checked individually. For the proof, mark an original unit
and its immediate successor in the same job when the sum of
its original dominating labels times severity exceeds two or
is infinite, or when a paid attempt on it has such a label
individually. This includes labels whose realized attempts
were harmless. Each such event covers at most four spans with eight tickets
apiece. Any surviving output beyond the marked region is
nonzero and saturated on every prime-power component. An intact
span starting there cannot require a retry. Quarantine ends
the job. These statements use the original nonzero tests and
[recovery argument](gfn_discovery.md#clean-recovery-after-a-contaminated-checkpoint).

Outside the marked region, assign tickets at the moment of
request, including the first one denied. A singleton needs a
fault to request its first ticket. For either type of unit,
each failed paid attempt needs at least one fault and can pay
for its own next request. The only possible competition for a
charge occurs when both A and B need a first paid attempt.

* A stopped early. B runs individually after A is repaired.
  Each original rejection needs its own fault.
* A staged B. Two original faults suffice to fund both first
  tickets. With zero faults both pass. With just one, suppose
  A needs repair. A single transition fault passing its intact
  local check also passes its weighted check. On each surviving
  unit component its sole error vanishes by the local equation.
  On any lost component the local right side contains a
  nonunit to a saturating power, and so does the weighted
  right side. Thus a one-fault staged A requiring repair has
  correct arithmetic with a damaged check. The isolated B
  verdict is intact, and a clean final A repair gives the
  identical midpoint. If that repair changes the midpoint,
  it has a fault available for B's first request. This last
  successful A attempt has no next A request to pay for.
  If A exhausts its tickets there is no subsequent B request.

The provisional seed must be compared by exact residue. A
one-fault diagnostic rejection followed by a clean repair
encoding 2 as 9 modulo 7 would falsely request two tickets if
the raw encodings were compared. The negative control triggers
this failure. A shared mutable checker capable of damaging both
diagnoses in a single fault would also invalidate the count.
Each failed joint session, including a provisional local failure,
has at least one original fault or lies in a marked region.
There is at most one such session per pair. A failed combined
check can trigger a diagnosis with zero paid requests. Keep
two independent counters for diagnostic sessions and paid
attempts. Stop before either would exceed R. At the first
denial the corresponding count including its pending request
would exceed R. Both counts separately fit the same bound of
unmarked faults plus 32 per marked event, so the same tail
controls either denial. Price both allowances in full.

### Funding through the first denied request

Use the [original conditional quantile coupling](gfn_discovery_pair_check.md#exposure-assumptions)
at severity \(d=1,2\) with incident means .00622298 and .000169825
respectively, multiplied by 1.00000002 and the incident factor.
Write the resulting mean as \(\lambda\). Pad each unused dispatch
label. Apply the [clean trajectory rule](gfn_pair_envelope.md)
with an independent fresh draw after each observed transition
input has been fixed. Only a guard crossing on the counterfactual
clean trajectory of that transition uses the extra alarm
allowance. A crossing induced by a damaging incident within the
transition is charged to that fault. The dominating law moves
\(7.462\cdot10^{-12}\) mass from Poisson zero to infinity.
One can draw an ordinary Poisson label first, then promote a
subset of the zero draws. The original finite independent draws
still dominate faults divided by d on every unmarked attempt.
Charge infinite labels via the marked reserve. Use all finite
draws before promotion in the sum, even those on marked units.
This avoids conditioning that sum on the marked pattern.

For N jobs, R paid attempts and S overload slots, require

\[
  R\ \ge\ 32S+\max_{d=1,2}d\,L((318N+R)\lambda_d),
  \qquad
  L(m)=\left\lfloor m+22/3+\sqrt{44m+(22/3)^2}\right\rfloor .
\]

At the resulting fixed point check the Poisson exponent
\(E(m,k)=k\log(k/m)-k+m\) at
\(k=1+\lfloor(R-32S)/d\rfloor\). Keep the old overload,
penultimate and terminal bounds at the revised N and R.
The worst exponents across both severities and all six plans
are 22.000420, 22.062018, 39.044719 and 36.926697, respectively.
The two severity laws are alternatives. The old debit of
\(6e^{-22}\) exceeds the four required tails under either law.
At nominal density the binding mean is 3,168,635.9127 and the
ticket exponent is 22.000493. Additional alarms, mutable
state or a different conditional incident law require repricing.

## One screen before adjudication

For each hit or quarantine start an ordinary unpaired search
from scratch. Require three matching copies of the complete
sign and side verdict. A disagreement retries the entire final
span with three fresh copies, using one of the eight paid
attempts on this span and one of the twenty for this repeat.
Escalate disagreement only upon exhaustion of either cap.
One damaged copy can disagree after a single incident, so
immediate escalation would invalidate the promotion bound.
A unanimous failed side condition gives a negative even when
the sign passes. A negative leaves the job unresolved without
a compositeness label. A positive, quarantine or exhausted
budget goes to a pair of independent full powers.
Preserve the [original 82 powers](gfn_prefix_recovery.md)
for a winner and other disputes and add six for three earlier
composites. The fourth adjudication can use the winner reserve.
Any failed fourth adjudication stops the search. Preserve the
original rigorous primality, proof and publication conditions.

Up to the first exact target, earlier composite flags need
an overload or an already charged quarantine. Book \(S+1\)
flags. Even after a flag, require fresh conditional exposure
ceilings at 1.05 times the nominal rates for each repeat.
For the incident and overload bounds u and q of one attempt,
the chance of a bad repeat is at most

\[
 b=\max_d\big[338q+318u^8+e^{-E(338u,21)}\big]
   = 0.000015718036511234\ldots .
\]

There are at most 318 originals and 20 retries. Without overload,
each new request needs an incident. The first denied retry
requires 21. Eight unsuccessful paid attempts on a span can
quarantine it. A repeatable systematic error after an earlier
flag would break the assumed bound. Under the conditional law
each composite promotion costs probability at most b. Pad the
predictable composite subsequence to \(S+1\) trials. At S of
160 and 166 the fourth-promotion exponents are 25.464897
and 25.318634, while the third-promotion exponents are
18.236259 and 18.126585. This selects three paid pairs under
the exponent-22 rule. A false dismissal of the first exact
target costs at most b.

Let G be the original fill-adjusted gross discovery bound at the
resized quota, and F the [paired primary risk](gfn_discovery_pair_price.py).
Conditioning on the intended list and the true labels, a list
with an exact target succeeds with probability at least
\(1-F-b-e^{-22}\). Multiply G by this factor and subtract the
existing fixed debits once. The coefficient is positive, so a
lower bound on gross delivery suffices. The fixed-witness debit
still covers a genuine prime failing the exact predicate. Use
the frozen last rank and inflate the shortage term by
\((50000/(50000-t))^3\) for t extra jobs over the reference.

| Density | Incident factor | S | Jobs | Tickets | One fewer | Reference target | Funded |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 160 | 1,591,187 | 3,185,570 | .500088953674060 | .500088989126348 | .500089172032104 |
| 1 | 1.05 | 160 | 1,591,204 | 3,345,375 | .500088788073574 | .500088989126348 | .500089006428256 |
| .99 | 1 | 160 | 1,607,259 | 3,217,634 | .500088796151744 | .500088975406221 | .500089012324111 |
| .99 | 1.05 | 160 | 1,607,277 | 3,379,054 | .500088809562851 | .500088975406221 | .500089025731805 |
| .95 | 1 | 160 | 1,675,694 | 3,354,161 | .500246675474166 | .500246837910491 | .500246882846374 |
| .95 | 1.05 | 166 | 1,675,713 | 3,522,640 | .500246736625528 | .500246837910491 | .500246943994438 |

## Price and controls

Reuse the [archived distinct primary sums](gfn_discovery_pair_recovery.py).
For each block ending at rank r with capacity c, the slice
\([r-c,r)\) is disjoint from the others, verified on each
schedule. Increasing only the final capacity adds one distinct
entry per extra job. Bound each by the [step extrema](gfn_discovery_parity_grid.md#proof-and-elapsed-time-threshold)
times the corresponding extremal phase rates, using the upper
price for the new policy and lower price for the earlier one.
The repeated-peak sum exceeds the distinct sum by at most
the maximum capacity times the price range. Indeed, each slice
contributes at most its capacity times its own range, and the
ranges are disjoint up to endpoints in sorted order. The
integration fee branch dominates even with this uplift to the
pilot, at both primary rates. The nominal paired work sums
reproduce all six archived direct-policy differences.

The nominal gross scan saving is 115.104080 years. Subtract
8.837582 for staging, 6.056677 for diagnostics, .005476 for
two deployment days, 12.244277 for all 161 repeats and
12.386588 for resizing. Credit 7.021101 for releasing 76
independent powers. Each released power costs exactly
2,915,382.95701029050 seconds in the original fixed charge,
verified by reconstructing it. The full repeat ceiling from
the slower rate and all paid and terminal charges is
2,184,628.760680 seconds, below the 2,400,000 booked.
The protected comparison must fit the modeled staging and
diagnosis allowances. With both incident and arithmetic
stresses at nominal density, 3.321399 more seconds per pair
would exhaust the remaining saving.

| Density | Incident factor | New ceiling, T4-years | Saved vs reference | Saved at 5% slower primary | Increment vs two repeats | Saved at slower ordinary verifier |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 95,667.890857 | 82.594581 | 82.105973 | 22.626102 | 114.076498 |
| 1 | 1.05 | 95,723.475462 | 27.009977 | 24.953368 | 23.717618 | 58.491894 |
| .99 | 1 | 96,618.334907 | 83.563924 | 83.074097 | 22.787078 | 115.045841 |
| .99 | 1.05 | 96,674.529698 | 27.369133 | 25.293105 | 23.828981 | 58.851050 |
| .95 | 1 | 100,666.224915 | 87.634454 | 87.136683 | 23.101537 | 119.116371 |
| .95 | 1.05 | 100,725.345899 | 28.513470 | 26.359528 | 24.644441 | 59.995387 |

Values are rounded for display. Additional 25% late-screen
costs cancel in every comparison. Charging 15,987,669.230270
seconds per ordinary verification increases every saving against
the reference by 31.481917 years, also at slower primary rates.
The marginal integration formula agreed with all modeled differences
to better than \(10^{-48}\) years at 60-digit precision.

The replay exercised 3,888 paired parameter schedules, including
536 quarantines. In the single weighted-rejection subset the
controller retained 72 suffixes and replaced 72. The schedule
count includes unused suffix parameters when the run stops
early. Another 2,004 short flag histories included potential
winners at each position. Five terminal disagreement checks
covered a subsequent unanimous negative after one and eight
disagreements, a ninth disagreement, and the last available
or first denied retry under the total cap. Checks covered both flag caps, third
and fourth promotions, final-slot targets, retry denial, per-span
quarantine and finite binomial tail sums. These are controller
and tariff checks. The arithmetic guarantee uses the prior
two-row proof. Production checkpoint handling and conditional
incident behavior still need a joint device test.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline \
  --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 \
  --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_pair_tickets.py
~~~

The post-review run took 1.11 CPU seconds, 1.30 wall seconds
and 79,921,152 bytes maximum resident memory on one low-priority
Mac thread. All three runs together used 3.12 CPU seconds.
No GPU or cloud allocation, new candidate evaluation or
sealed-screen access.
