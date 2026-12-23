# Can three adjacent spans share one final check?

## Before the arithmetic and cost comparison · December 22, 2026

Compare against the [revised pair schedule](gfn_discovery_pair_tickets.md)
on the same observed 42-bit list. Combine the first 297 guaranteed
full mixed intervals in 99 triples. Leave 21 ordinary intervals.
Use the original local checks on all three. Multiply the three
weighted accumulators and the two protected intermediate residues,
then check the last output with the single substituted right side.
Test this identity on independent powers including nonunits and
zero. Exercise at most two faults across a triple, counterexamples
and an extra carry in the joint witness correction. Retain every
individual decision and protected checkpoint for diagnosis.

* Stop staging on a local failure or zero. Diagnose staged spans
  in isolation before any repair. Execute the rest individually.
  Keep only independently passed suffixes still attached to
  the corrected canonical input. Use ordinary two-row retries.
  Mark each overloaded triple or singleton, or any unit with an
  overloaded paid attempt, and the following unit in the job.
  Reserve up to 48 tickets per such event. Count one ticket per
  fault plus a surcharge when the first span changes and both
  later provisional spans could need replacement. Attempt to
  falsify the charge on corrupted histories. Include both
  severity laws, guard alarms and the first denied request.
* Bound the overload probability using all original triples at
  three times the ordinary mean, the remaining singleton and
  paid attempts at the ordinary mean. Use exponent 22 per reserve.
  Reuse the corrected one-repeat policy for all flags, recomputing
  the number of earlier adjudications needed. Keep the independent
  winner, audit and dispute paths. Price 2 seconds and 32 products
  for staging per triple and 90 seconds per diagnostic session,
  with separate diagnosis and ticket limits. Reuse the current
  terminal and penultimate caps. Pay for setup and all residual
  risks. No change to the prime model or screening depth.
* Use the same scores as the paired comparison at 1, .99 and .95
  relative yield. Verify the adjacent quota, costs and incident
  ceilings, with another 5% on incident rates, another 5% on
  power time and 25% on late screening. Count only a positive
  improvement over the paired plan at all sensitivities as a
  reason for further validation. Check any need for increased
  slot limits. Report the failure if the extra repairs, alarms
  or confirmations erase the apparent saving. Work offline on
  a low-priority thread. No new prime outcomes or hardware credit.

## After the first price calculation

The conservative bookkeeping counted every triple with three
faults as an overload. It also budgeted a possible extra repair for
any two original faults, or any original incident together with a
fault on the first paid A attempt. This adds 4.5 times the squared
mean plus three times the squared incident probability at severity
one. The nominal price was 95,666.491513 T4-years. Under the
joint stress the comparison against the paired lower bound lost
up to 6.037597 years. Retain these controls.

Test two refinements on the same arithmetic. If each dispatch
has at most one fault in severity one, its local check alone
suffices on accepting paths even when all three originals suffer
an incident. Do not mark the distributed (1,1,1) case. Keep the
same two-fault guarantee for a concentrated double. Secondly,
for a payable third initial request that two original faults
cannot cover, check whether an A transition had to be wrong.
When there was only one original fault, require it to have
affected A's own attempt in order to charge a surcharge together
with a faulty first paid A. Require separate live state for each
local, each weighted record, joint scan and individual diagnosis.
Compare both refinements separately and jointly with the first
price and with the paired scheme. Keep all original stress and
payment criteria.

## Host timing protocol after the price comparison

The two refinements combined reduced the nominal upper price
to 95,650.160055 T4-years. The .95 sensitivity also cleared
the additional stress. Before attributing any elapsed savings
to the new scan, compare three paired scans with two triples
on the same six generated consecutive records per trial.
Use Python Random seed 20261222982 and the existing sampler
with direct GMP power endpoints, on \(12^{2048}+1\) and
\(12^{4096}+1\) as multiplication rings. Warm once per arm
at each size and alternate the arm order for eight measured
trials per size. Require exact agreement at each scheduled
endpoint and lower total process CPU time for triples at both
sizes and both orderings. Record all timings and any misses.
Only the final weighted comparisons are timed. A production
claim requires protected recovery and matched device timing.

## Results

On the 3,603,715 observed 42-bit survivors at the current
322,930,246,719-window depth, the revised comparison gives
**95,650.160055 conditional T4-years** at .500089094119364
modeled delivery. It saves 100.325383 years (.104778%, 1.001049×)
against the [published reference](gfn_discovery_prefix42.md),
including the updated flag and ticket policy. The additional
saving over [two spans with that policy](gfn_discovery_pair_tickets.md)
is at least 17.716070 years, with a minimum of 12.879534 across
the six sensitivity cases and both arithmetic rates. These
changes share work. The 100.325383 already includes the effects
of the new recovery and flag rules. It needs 200 extra primaries
and 44,104 more retry tickets than the reference.

The measured savings for the weighted scans alone were **33.33%
and 34.69%** relative to paired scans on the two small rings.
The production estimate uses the established T4 prices per generic
square and product. The new controller, isolation, diagnostics,
incident assumptions and production timings need joint validation.
Keep the previous 95,750.485438 T4-year budget in use.

## One weighted equation for three spans

Use the [existing weighted accumulator](gfn_discovery_pair_check.md#combining-two-scans)
\(J_i\), correction \(C_i\), \(Q=2^{1584}-2\) and
\(H=2^{2213}\). With \(M_0=X\), the three individual right sides
are \(M_i=J_i^Q M_{i-1}^H 3^{C_i}\) on a clean path. Substitute
the right side of span 2 for one factor of \(M_2\) and that of
span 1 for one factor of \(M_1\). Check
\[
 M_3=(J_1J_2J_3)^Q X^H (M_1M_2)^{H-1}3^{C_1+C_2+C_3}.
\]
These substitutions use only nonnegative powers. They apply in
the full candidate ring including nonunits. The three original
local comparisons and nonzero tests still run before staging
each subsequent span. Protect immutable residues and all dispatch
identities. Isolate mutable local, weighted, joint and diagnostic
work. A damaged individual accumulator can affect its own
diagnosis and the combined calculation. A fault in the joint
calculation cannot change any individual verdict.

**At most two original faults.** On any prime-power component
where the accepted endpoint is a unit, an intact joint equation
forces every observation to be a unit. If the joint equation is
damaged and one transition is faulty, all locals are intact and
give the same ancestry. If all transitions are clean, ancestry
follows directly. With two transition errors in the same span,
cancel the other exact equations on this component. The local
and weighted equations of the affected span hold. The [two-error
recurrence](gfn_discovery_pair_check.md#fault-guarantee) then
forces its endpoint. With errors split across spans each intact
local settles its own error. With one transition error and damage
to its local, the intact joint equation supplies the weighted
row. One row suffices for a single error. For a nonunit endpoint,
either the last transition or at least one of its two equations
is intact. Its positive powers of observed states are large
enough to force zero on that component. Every accepted result is
therefore saturated and is exact on the components it retains.

**One fault per original span.** The protected local is fixed
before advancing. In a span with a transition error that local
is intact. In a span with a checker error all transitions are
exact. Each passed span already gives the same ancestry and
saturation conclusions. They compose even if the final joint
check is damaged. If diagnosis is necessary, no retry replaces
an acceptance without passing ordinary checks on the committed
input. This argument permits one fault in each of three different
dispatches. It does not permit three faults concentrated on a
single span.

**Cost.** The [three-span scan](gfn_discovery_triple_scan.py)
forms the accumulator and midpoint products with three initial
multiplications. Runs of 51 and 65 ones cover Q and H−1.
The largest correction fits 2,247 bits, the same as for two
spans. A direct count gives 2,360 squares and 89 products, versus
three times 2,295 squares and 42 products. The difference of
4,525 squares and 37 products costs 31.563438 seconds at the
quoted rates. Each triple gets a further two seconds and 32
products for staging. Each diagnostic session gets 90 seconds,
covering three original scans even if staging stops on the first
local failure. Extra unstaged originals use their ordinary checks.

## Recovering staged work

The [controller](gfn_discovery_triple_recovery.py) stops staging
on local rejection or zero. On any fallback, resolve the staged
individual verdicts in isolation, then process A, B, C in order.
A passed suffix may be used only if its canonical input equals
the repaired predecessor. Start any unstaged originals on the
committed input. Each paid attempt uses both ordinary rows and
costs one ticket. Quarantine on eight failed paid attempts at
a span. Stop before either the diagnostic or the separate paid
counter would exceed R. Each counter includes its pending first
denied request in the proof.

Use the [dominating labels and counterfactual guard convention](gfn_discovery_pair_tickets.md#funding-through-the-first-denied-request).
Mark each overloaded original unit or unit with an overloaded
paid attempt and its immediate successor in the same job, even
if the actual work was clean. This covers up to six spans or
48 tickets per event. Beyond the marked region the inherited
input is nonzero and saturated or the job has already stopped.
An undamaged run cannot reject from this input. Each failed
diagnostic session trigger requires an original fault or belongs
to the marked region. The same cap thus covers diagnoses even
when no paid attempt follows.

For the paid counter, each failed paid attempt funds its own
next request. Consider only the first requests in the remaining
argument. In particular, a **successful** paid attempt can
supply a separate charge if a fault changes the output used by
the next span. Three initial faults already fund all three
possible first requests. If only two spans need repair, the
[pair argument](gfn_discovery_pair_tickets.md#when-one-fault-buys-one-ticket)
applies to that suffix or to two separate rejections. One
staged transition fault passing its local also passes its
intact weighted row, even if a component was lost. One damaged
weighted record leaves the arithmetic exact. Its clean repair
keeps the later seed. With only one original fault, a second
first request therefore needs a fault on a successful repair.

A third first request can defeat that count. For example two
transition errors in A can produce an incorrect provisional
midpoint passing the local. Restoring A can invalidate B and
then C even if both ran correctly. Allow one additional ticket
in an unmarked triple using the following sufficient events.

* Two original faults, one in A. If A was never staged,
  the rest runs individually. If A's original arithmetic and
  successful repair are both clean, B starts on the same input.
  A rejection consumes at least one of the two faults. One
  remaining fault cannot force both B and C to need first
  tickets without a further fault on a successful repair.
  Otherwise an erroneous original A requires a fault in A.
* An original A fault and a fault on its first paid attempt.
  With one original fault, A must have been staged to invalidate
  two later seeds. Requiring A repair then needs damage to A's
  own weighted record. Damage in an isolated later diagnosis
  requires a separate earlier trigger. A clean first paid A
  would succeed immediately and restore its exact original seed.
  If the first paid A fails, count this extra event even though
  a later successful A may be identical.

These conditions can be enlarged to any two original faults
or any original fault with a fault on the first paid A. This
was the first cost control. Noncanonical comparisons, a shared
mutable diagnostic and a repeat that promotes a single disagreement
would invalidate parts of the charge.

## Exposure and funding

Use the two original conditional Poisson ceilings for severity
\(d=1,2\), multiplied by the existing arithmetic inflation and
the incident stress. Denote the mean by \(\lambda\), the
counterfactual clean alarm allowance by \(\epsilon\), and put
\(r=1+\lfloor2/d\rfloor\), \(u=1-e^{-\lambda}+\epsilon\) and
\(q=\lambda^r/r!+\epsilon\). Exposures include diagnostics at
the last staged dispatch, with immutable earlier locals.
Preassign an independent dominating label to each original and
each possible paid attempt. In particular the first paid A
labels are available in every triple, including when unused.
The visited paid sequence before the cap uses predictable fresh
labels and is padded to length R. Its counts and the events
defined on the entire preassigned table may overlap. Union
bounds below need only the individual bounds.

At severity one let a,b,c be the three original Poisson counts.
Three or more incidents with a repeated location imply
\[
 {a+b+c\choose 3}-abc\ge1.
\]
The expectation is \((27/6-1)\lambda^3\) by factorial moments.
Thus a triple overload costs at most \(V=3.5\lambda^3+3\epsilon\).
The surcharge probability is at most
\(w=2.5\lambda^2+3\epsilon+u^2\), counting two in A or one in A
and one in B or C, then A with its first paid attempt. The coarse
control used \(4.5\lambda^3+3\epsilon\) and
\(4.5\lambda^2+3\epsilon+3u^2\). At severity two keep
\(V=(3\lambda)^2/2+3\epsilon\) and \(w=3u\) in every version.

For n initial jobs use the same exponential tail allowance L
from the [two-span calculation](gfn_discovery_pair_tickets.md#funding-through-the-first-denied-request).
Iterate the joint reserves until both inequalities hold for
both severities.
\[
 S\ge L(99nV+(21n+R)q),\quad
 R\ge48S+dL((318n+R)\lambda)+L(99nw).
\]
Charge all pre-promotion Poisson counts and use the marked
reserve for infinite labels. The six-tail debit covers total
faults, surcharges, overloads, the penultimate reserve of 12
and the terminal retry cap of 12,000. The worst first-denial
exponents under the combined refinements are respectively
22.000283, 22.008485, 22.315433, 38.963264 and 36.872608.
Before the target's first overload, an initial paid request in
a triple needs at least one incident in its three originals.
Every subsequent paid rejection at that span needs another.
The primary loss bound including quarantine is
\[
 99V+21q+(9\cdot99+21)u q/(1-u)+318n u^8+6e^{-22}.
\]
Use the worse severity and the [one-repeat rule](gfn_discovery_pair_tickets.md#one-screen-before-adjudication)
through the first exact target. All 24 schedules need three
earlier adjudication pairs plus the reserved winner. A terminal
disagreement retries the span and counts against both limits.
The bill includes all S+1 fresh repeats, 88 independent powers,
41 wide paths, the original audit and two deployment days.

## Experiments and prices

The arithmetic test compared 168 physical-width right sides
against separate modular powers, including 108 equivalent pair
computations. Both changed midpoint identities were rejected.
Of 281,125 reduced paths, 440 were normal accepts with 232
saturated nonunit components. Removing the nonzero guard admits
2,859 algebraic passes with a zero endpoint at a boundary.
Six failures of individual checks in isolation were exhibited.

The controller checked 84,680 histories including 50,112 with
one fault per original span, 219,248 paid attempts, 1,198
joint acceptances with at least one failed individual verdict,
and 15,221 lost unit components. Exactly 207 request prefixes
needed the extra ticket, 204 after a double A fault and three
after an original A fault and a faulty first paid A. Other
controls included a late diagnosis error, changing encodings,
a corrupted inherited seed, quarantine, 49 denial boundaries
and all 729 count triples with entries zero through eight.

**Connected test.** Directed MPFR rounding from either side
agreed on the first 3,145,729 bits of the d = 484 exponent
including the leading one. Compute the three spans directly on
the small rings below. In a second pass double the final
interior observation in A and force its endpoint to satisfy
the local check. Stage B and C from that wrong midpoint.
All four joint checks rejected the damaged run. With the
clean records available for paid replay, the controller returned
the same endpoint as an independent GMP power in each case.

| Modulus | Terminal | Paid spans after two injected faults |
| ---: | ---: | --- |
| 1,009 | 482 | A, B |
| 10,007 | 3,477 | A, B, C |
| 1,000,000,007 | 927,793,111 | A, B, C |
| 1,022,117 | 415,181 | A, B |

**Host comparisons.** Each column pair below gives process CPU
milliseconds for all six right sides, at the stated modulus size.
The first arm alternates, with pairs first on odd cases. All
individual powers, joint endpoints and 16 comparisons passed.

| Case | Pairs 7,343 bits | Triples | Pairs 14,685 bits | Triples |
| --- | ---: | ---: | ---: | ---: |
| 1 | 54.365 | 35.997 | 196.097 | 121.880 |
| 2 | 54.026 | 35.928 | 160.621 | 120.803 |
| 3 | 53.969 | 36.324 | 156.210 | 103.816 |
| 4 | 53.949 | 35.930 | 157.907 | 103.530 |
| 5 | 54.293 | 36.257 | 154.606 | 103.405 |
| 6 | 54.716 | 36.078 | 166.572 | 106.063 |
| 7 | 54.059 | 36.244 | 181.836 | 114.594 |
| 8 | 54.523 | 36.540 | 206.339 | 127.255 |
| Sum | 433.900 | 289.298 | 1,380.188 | 901.346 |

Speedups were 1.4962× and 1.5035× by ordering at the smaller
size and 1.5523× and 1.5108× at the larger size. These times
exclude the primary trajectory, staging and any repairs.

**Cost sensitivity.** The [price replay](gfn_discovery_triple_price.py)
uses the same target per yield and the original rank with the
smaller remaining buffer. It takes a conservative upper bound on
added primary work for triples and a lower bound for pairs.
The integration charges dominate the repeated-peak branch.
The price includes the full verification, retry and screen
budgets. An additional 25% timed late-screen charge cancels in
the matched differences. The nominal T4-year comparison across
the four exposure calculations is as follows.

| Exclude distributed triples from overload | Restrict surcharge to A | Nominal cost | Worst saving vs pairs across stresses |
| --- | --- | ---: | ---: |
| No | No | 95,666.491513 | −6.037597 |
| Yes | No | 95,658.700312 | 3.145815 |
| No | Yes | 95,657.950914 | 3.730103 |
| Yes | Yes | 95,650.160055 | 12.879534 |

| Yield | Incident multiplier | Jobs | Tickets | S | One fewer | Target | Funded |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 1,591,269 | 3,213,541 | 218 | .500088875777 | .500088989126 | .500089094119 |
| 1 | 1.05 | 1,591,300 | 3,376,943 | 245 | .500088929737 | .500088989126 | .500089148073 |
| .99 | 1 | 1,607,343 | 3,245,927 | 220 | .500088971361 | .500088975406 | .500089187517 |
| .99 | 1.05 | 1,607,374 | 3,410,964 | 247 | .500088957563 | .500088975406 | .500089173714 |
| .95 | 1 | 1,675,781 | 3,383,789 | 228 | .500246727951 | .500246837910 | .500246935308 |
| .95 | 1.05 | 1,675,813 | 3,555,837 | 256 | .500246646612 | .500246837910 | .500246853963 |

| Yield | Incident multiplier | T4-years | Saved vs reference | Saved with slower powers | Lower saving vs pairs | Lower saving vs pairs, slower |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 95,650.160055 | 100.325383 | 99.337711 | 17.716070 | 17.216270 |
| 1 | 1.05 | 95,710.000290 | 40.485148 | 37.855477 | 13.453671 | 12.879534 |
| .99 | 1 | 96,600.614490 | 101.284341 | 100.286705 | 17.706084 | 17.197557 |
| .99 | 1.05 | 96,661.014803 | 40.884028 | 38.228844 | 13.493395 | 12.913163 |
| .95 | 1 | 100,648.174582 | 105.684787 | 104.657984 | 18.035203 | 17.505414 |
| .95 | 1.05 | 100,711.111075 | 42.748295 | 39.994430 | 14.212130 | 13.611073 |

Nominally the scan saves 157.564774 years gross. Staging,
diagnostics, repeats and deployment take 37.570027, with
7.021101 released by the smaller independent reserve. The
resized initial jobs and tickets consume the rest of the
difference. A separate 65-digit calculation using a linear
quota search, binary reserve check and expanded prices reproduced
the two nominal-yield rows, including all four stress prices.
The smallest additional time per triple that erases the lower
advantage over pairs in these comparisons is about **2.56 s**.
This is an engineering threshold for a joint device trial.

## Reproduction

Run in the [pinned one-thread environment](gfn_discovery_prefix42.md#reproduction).

~~~sh
python -B gfn_discovery_triple_scan.py
python -B gfn_discovery_triple_recovery.py
python -B gfn_discovery_triple_price.py
python -B gfn_discovery_triple_transfer.py
~~~

The final M4 [scan](gfn_discovery_triple_scan.py) used 2.45 CPU
seconds, 2.48 wall seconds, peak 82,378,752 bytes. The final
[controller](gfn_discovery_triple_recovery.py) used .94 CPU
seconds and .97 wall seconds. The final price run took 1.07
CPU seconds and 1.10 wall seconds. The [timing trial](gfn_discovery_triple_transfer.py)
took 12.75 CPU seconds and 12.92 wall seconds. Earlier arithmetic,
controller and price runs and the separate cost check used
6.40 CPU seconds in total. Peak across runs was 83,836,928
bytes. Zero Colab, GPU or candidate search. The 43-bit screen
and tags 7–15 remained sealed.
