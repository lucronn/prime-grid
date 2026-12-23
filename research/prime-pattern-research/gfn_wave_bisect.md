# Repairing a failed power span with a saved midpoint

## Protocol before the local replay · December 21, 2026

During a full \(2^{20}\)-step span, replace the first
geometric equation by two disjoint copies at a midpoint.
Keep a single second equation across the whole span and
save its accumulator just before consuming the midpoint.
Two short attempts with separate incident draws would
increase the number of exposed attempts. Use one attempt
and the same incident law even with the added work. This
requires physical validation.

A preliminary hand price at the existing cadences suggests
101–104 T4-years of net savings on the [late-sign plans](gfn_wave_late_signs.md#results-at-the-same-modeled-odds).
Charge all clean spans the extra equation. Retain the
primary and retry setup, screen, checkpoint, quarantine,
proof and replay charges. Budget another 160 seconds per
retry. Discount only half of eligible main work, with
155,000 exceptions getting no discount. Require at least
90 years saved under each of the four projections. Treat
other spacings as sensitivities. A separate researcher
will evaluate the prices and risk tails.

* Keep the [trusted inputs and two-fault model](gfn_discovery.md#what-is-protected).
  Check the k=0 equation on the left and require a nonzero
  midpoint before running the right. If either fails,
  restart the original span. A failed right k=0 check
  restarts just the right. If both k=0 equations pass and
  the global k=1 fails or the final output is zero, test
  the saved k=1 prefix on a granted ticket. A passing
  prefix restarts just the right. Otherwise restart the
  left and reuse the old nonzero right output only when
  its saved midpoint matches the newly accepted one.
  A changed midpoint or an old zero requires computing
  the right in the same repair attempt. Use fresh local
  k=0,1 pairs on every repaired half and a protected
  nonzero check at each endpoint. The delayed diagnosis
  shares its original k=1 row's fault budget.
* Prove correctness on unit components, propagation
  of nonzero saturated states, the old retry bound on
  contaminated inputs and the exception criterion for
  needing both halves. Test wrong transitions and
  arbitrary check overrides including a shared k=1 row
  able to return any pair of bits. Check every seed for
  moduli 7, 8, 25 and 10, plus representative seeds
  modulo 35. Use two chunks per half in both plain and
  mixed modes. Require a genuine two-transition case
  needing both halves, a zero case and a false splice
  if the prefix diagnosis gets a separate unchecked
  failure. Test long actual chunk widths on small moduli
  against a separate direct exponent calculation.
* Cover retries by the invariants of any accepted half
  from any decoded seed and by exhausting short sequences
  of branch changes. Check that no paid retry is counted
  twice and that a missing or denied ticket needs no
  diagnostic. Keep the seven retries per span and protect
  all saved state. Compare independent arithmetic prices
  at the inherited widths. Use one priority-19 M4 thread,
  tiny rings and no target powers or accelerator. Aim
  for less than five CPU seconds of local verification.

## Trusted state and recovery decisions

Call the two halves L and R and the midpoint M. In
each of the first 316 full spans use widths
\(a,B,\ldots,B\) as in the [geometric check](gfn_discovery.md#two-intact-equations-or-one-good-equation).
Both halves have at least two transitions. The first
width of R is B. Use the existing last two tail checks
and all terminal proof and independent verification
steps. Keep the original admission order.

For a segment of T transitions with observations \(X_i\)
and fixed chunks \(c_i\), write the right-hand side as
\[
 D_k=\left(\prod_{i=1}^{T-1}X_i^{2^{k(T-1-i)}}\right)^{2^B-2^k}
 X_0^{2^{a+k(T-1)}}3^{\sum_{i=1}^T c_i2^{k(T-i)}}\pmod N.
\]
The row compares \(X_T=D_k\). Values of k are zero
and one. In original mode collect row zero independently
on L and R and row one over the whole span. Snapshot
the row-one accumulator for L before inserting M as
an interior point of the global row. Record its correction
at the split. The deferred prefix equation uses that
snapshot. This requires no saved stream of interiors.

A normal attempt has at most two faulty transitions
and damaged rows **combined**. One damage to the
global row may arbitrarily affect both its global and
saved-prefix decisions. The deferred check belongs to
the original attempt even when its time is billed to
the next ticket. The two zero-index rows have isolated
mutable state. Common samples, schedule, checkpoint
bindings, valid decoding, control flow, equality checks,
nonzero tests and immutable saves are trusted. A bad
sample changing two adjacent transition equations
consumes two transition faults. Use independent fresh
draws at protected inputs. As in the [signed guard](gfn_pair_envelope.md#range-and-probability-result),
charge any counterfactual clean trajectory crossing the
guard as an overload in the analysis. An incident inside
a transition may itself cause a guard failure. Contain
that failure within the same faulty transition, supplying
a valid decoded residue at its boundary, for example zero.
All decisions then use the usual checks. Counting every
detected excursion against the much smaller clean-alarm
probability would be invalid.

Each rejection needs a ticket before any diagnostic or
retry work. Keep a single eight-attempt limit for the
span through all mode changes, with the existing denial
and quarantine rules. At a failure of the left check
or zero M in original mode stop before computing R.
Restart in original mode on an available ticket. If the
right zero-index equation fails, lock M and enter R-only
mode. Otherwise accept on a global pass and a nonzero
endpoint. In all remaining cases use the delayed row-one
equation for L. A pass locks M and enters R-only mode.
A failure freezes the old M and old right endpoint
as a pair and enters L-repair mode.

* R-only attempts check both local equations afresh
  from the locked M. Require a nonzero endpoint. On
  rejection keep the same R-only mode.
* L-repair attempts check both local equations afresh
  from the span seed. A rejection or zero repeats this
  mode. After a pass at \(M'\ne0\), splice the saved
  endpoint only when \(M'=M\) and that endpoint is
  nonzero. Otherwise run R with two new local checks
  from \(M'\) inside the **same** attempt. A rejection
  there locks \(M'\) and enters R-only mode.
* Each fresh local pair has isolated mutable state.
  No diagnostic accumulator can contribute to either
  local pair. The first failed test at the eighth
  attempt ends the span without an extra diagnostic.

## Why the retained pieces suffice

For each prime power \(p^e\Vert N\), call a segment
safe when its endpoint is zero on that component or is
the exact result from its observed unit seed there.
Safety composes because a unit endpoint requires a unit
input to the second piece. A safe globally nonzero
result has a unit component and stays nonzero in clean
arithmetic. Every actual first width here is at least
29 and \(e\le333192839<2^{29}-2\).

The [usual two-row argument](gfn_discovery.md#clean-recovery-after-a-contaminated-checkpoint)
makes any passing fresh pair safe with up to two faults.
For these widths every factor in either direct equation
has exponent at least e, apart from the unit power of
three. An intact equality therefore forces zero or
unit status even for an arbitrary input. A unit endpoint
forces every interior and the seed to be units. In that
case write transition discrepancies \(x_i\) additively
in the unit group. The discrepancy tested by row k is
\(A_k=\sum_i (2^{T-i})^k x_i\). The actual endpoint
discrepancy is \(A_B\). With one faulty transition
either intact equation suffices by multiplication by
the missing power of \(2^{T-i}\). With two faulty
transitions the two intact equations give \(A_0=A_1=0\)
and the recurrence \(A_{j+2}=(u+v)A_{j+1}-uvA_j\)
for the two weights u and v gives \(A_B=0\).
Zero faults in the transitions give the correct result
directly even if both checks are damaged. In particular
a single passing row zero suffices with at most one
combined fault.

For a complete original pass with an intact global row
one, a unit output again forces all inputs to be units.
With two faulty transitions both local zero-index rows
are intact. Their discrepancies sum to the global
\(A_0\), since every weight at k=0 is one. Use the
same recurrence with the intact global \(A_1\). With
one faulty transition the global row suffices by itself.
With a damaged global row and one faulty transition
both local zero-index checks are intact. Apply the
one-fault conclusion on each half and compose. This
also handles arbitrary nonunit inputs.

A failed right zero-index check consumes at least one
fault in R, so the passed left zero-index check certifies
a safe M. A passing delayed prefix gives both equations
on L within two faults. A **failed** delayed prefix
consumes at least one fault outside the right transitions
and right zero-index row, since that prefix depends only
on L and its own row state. Thus the saved right with a
passing row zero is safe from the old M. The protected
midpoint comparison makes that implication applicable
on a splice. Every other new piece passes a fresh pair.
These are local implications with a separate incident
budget on each attempted repair. They also cover a
failed right after a promoted left repair. Under the
normal bound, a prime cannot lose a component and
produce a nonzero erroneous result. At a composite
a complete sign pass forces a unit and hence the exact
history. The [full order proof](gfn_symmetric_carry.md#full-order-certificate)
and independent replay are still required.

### When one repair needs both halves

One transition fault under a passing intact left row
zero also satisfies the left row one equation. On a
unit component this follows from \(A_0=x_i=0\).
On a zero component of the midpoint the zero-index
product has a nonunit factor, so row one has the same
zero. Both use the same seed and interiors and all
the relevant exponents saturate every component.

With at most one fault in the original attempt, a failed
left diagnosis after both zero-index passes must therefore
come from row damage. A damaged left zero-index row alone
also leaves a correct trajectory and a correct diagnostic.
Thus the actual failure in this case is in the shared
row one. The stored midpoint and right endpoint are
exact. A nonzero midpoint on this clean trajectory
has a unit component, so the right endpoint is nonzero.
A clean L repair matches and splices. Consequently a
promotion to both halves requires at least two original
faults, an incident in the repair or a contaminated state.
On the law allowing two faults per incident, the original
two faults can come from one incident. The [price calculation](gfn_wave_bisect_price.md)
charges these cases separately for the two laws.

### Contamination and clean rejections

A globally nonzero residue with a unit component suffices
for clean progress. A seed with **no** unit component
can force a clean rejection. It cannot result in an
accepted nonzero safe segment. Track the provenance
of the seed at each retry.

* An overloaded acceptance can poison the seed of
  the next span. Normal fresh work from that seed can
  only reject if no component is a unit. Clean failures
  from that seed can consume at most seven tickets.
* An overloaded rejection locking a bad M can lead
  to clean R-only failures in the current span. That
  mode never switches back. Without another overload,
  a locked M with no unit component cannot yield a
  nonzero accepted right half. A locked M with a unit
  component gives clean progress and any normal fresh
  right acceptance restores saturation.
* An overloaded original entering L-repair can leave
  a polluted old right endpoint. From a good span seed
  a clean L repair always finishes, either splicing a
  **nonzero** old result or taking a fresh right. Only
  the splice can carry that old contamination into
  the next span. Any clean rejection from an already
  polluted span seed belongs to its earlier source.
  A failed fresh L repair keeps the same old pair.
  A promoted repair that locks its own bad M is
  covered by the preceding case.

Hence a single overload can force clean rejections
in at most one span. Charge seven tickets per overload
as before. One can reserve all attempts of both a
damaged span and its successor in the separate allowance
for **time** exceptions. This leaves the clean-retry
count used by the incident proof intact. The argument
relies on protected valid encodings even after an
overload. Persistent damage to common inputs lies
outside the assumed law.

## Falsification and independent replay

Here are three explicit traces in the order seed,
interior, midpoint, interior, endpoint. All chunks
are zero, all widths three and the exact result one.

* Modulo 7, \((1,3,3,2,4)\) has two faulty left
  transitions. Local rows zero pass and the global
  and prefix rows one fail. The clean midpoint differs.
  Two half payments are required on the repair.
* Modulo 25, \((1,1,5,0,0)\) has a faulty transition
  and a masked left zero-index failure. The global
  equality can pass with final zero. The prefix fails.
  A zero guard and a full repair are necessary.
* Modulo 7, \((1,1,1,3,3)\) has two faulty right
  transitions. Both zero-index checks pass and the
  global check fails. The true left diagnosis passes.
  An extra uncharged false prefix failure would splice
  the wrong 3 after a clean left repair. Likewise a
  shared damage able to mask a bad left check and
  force a right rejection could lock a bad midpoint
  after only one transition error.

The [finite checker](gfn_wave_bisect.py) tested the
specified rings with widths \((3,3,3,3)\) on zeros
and \((2,3,3,3)\) on chunks \((1,3,7,4)\). It checks
every fresh two-transition pair at every seed, then
enumerates the nontrivial original decisions with up to
two faults. There were 47,036 left traces that forced
a stop before R. In the expanded override counts there
were 195,594 restarts, 1,580 immediate commits, 51,660
right retries after the first equation and 4,908 after
diagnosis. Of 4,546 left diagnoses, clean repairs
required 4,428 promotions and 118 splices. These counts
include hypothetical right traces and unused decision
bits. They serve as correctness controls, with no
frequency interpretation.

An independent prime-researcher enumerated all seeds
modulo 5, 7, 8, 10 and 20 with widths \((1,3,3,3)\),
chunks \((1,2,3,4)\) and arbitrary changes to the two
row-one decisions charged together. Among 15,991
cases with apparent left pass and nonzero M, all unit
ancestry, saturation and single-fault repair assertions
passed, including 1,156 final zeros. This used .18
M4 CPU / .20 elapsed seconds, peak 17,399,808 bytes.

For the physical chunk lengths the [cached scan](gfn_joint_rows.py)
agreed on 72 row equations with direct powering of
the original chunks at moduli 1009, 25 and 35. The
retry accounting replay traversed 204 possible ticket
prefixes including promotions and stopping. A separate
price automaton counts 312 histories including final
outcomes. Each saved half is assigned either to the
incoming repair or to an early original rejection
creating its outgoing ticket. A failed L repair must
retry in that mode. Restarting the whole original after
it could cost \(2+1+2\) halves over three attempts,
exceeding the limit of four without a promotion.

### Incident-rate sensitivity before recalculation

The clean check is slower in both phases. Test sensitivity
to a higher incident rate on **every** attempt, including
all repairs. Raise both conditional means by 5%, 8% or
10%. Keep the higher clean-alarm allowance. Add 165,000,
260,000 or 325,000 tickets respectively, at most 12,500
seconds each before half credits. Use 65 recovery pairs
and charge .5 T4-year per added slot including four
independent powers. Retain the 12,000 terminal tickets,
the prior slow cap and all 155,000 time exceptions. Use
a fresh uniform union bound on the first-prime risk,
quarantine, overloads, tickets and all exception tails.
Deduct the entire new risk from each quoted score even
though the old scores already paid for recovery.
Require at least 50% from this lower value and a positive
saving after all new costs. A hand estimate suggests 5%
and 8% pass but 10% loses its price advantage. No added
physical observations. A change in discovery score must
be stated even when both plans exceed the target.

## Independent costs and higher incident rates

The separate scan-position count in the checker gives
91.164631132 and 85.356966615 seconds per clean full
span, matching the [row and copy charges](gfn_wave_bisect_price.md#operation-charges)
to the nanosecond. Charge the rounded 91.165 / 85.357,
all earlier checks on the tails, 160 extra seconds on
every retry, the existing setup, screen, independent
powers, recovery, audit, proof and verification. The
[base comparison](gfn_wave_bisect_price.md#matched-costs)
and the independent subtraction agree to nine decimals
in T4-years. Wider nominal drops from 112,623.480312 to
**112,521.576692** at score .500088362461610258, saving
101.903620 years or .09048168% at 1.00090564×. The
original depth drops to **112,578.506778**. The wider
advantage of 56.930086 / 61.859997 T4-years at nominal /
.99 density would disappear at another 2.230923 /
2.424112 seconds per [64-window batch](gfn_wave_extend.md#matched-discovery-and-proof-budgets).

In the rate stress use t=65 reserved slots and \(7t=455\)
possible clean retries. The [recovery tariff](gfn_symmetric_budget.md#recovery-and-screen-costs)
allows one extra wide path, three terminal copies and
four independent powers per extra slot within .5 T4-year,
since \(3045904+3\cdot33+4\cdot2911280<31557600/2\).
The extra ticket charge covers 4,625 setup seconds, 160
supplement and a 5% premium on the slower full span,
80 verification seconds and three 33-second terminal
copies. Apply the 3,394.108458-second half credit at
the faster rate with all 155,000 exceptions retained.

For higher means x and y, with alarm allowance e, take
\(p=1-\exp(-x)+e,\ q=x^3/6+e\) bounding both laws.
The union bound includes
\(318q\sum_{j=0}^7p^j+318Cp^8\), where C is job count,
then the Bernstein upper tail for more than 65 overloads
on \(318C+J'\) attempts at q. For each original population
and cap \((m,c)\) among
\((318C,J'),(81C,J_s),(C,12000),(2C,25000)\), pay the
tail at \(c-455+1\) on \(m+c\) slots at p. Finally charge
the [three promotion events](gfn_wave_bisect_price.md#extra-tail-allowances)
using the new \(318C+J'\) total and \(J'\) retry count
and inflated means. Eligibility by type remains fixed
before each draw. The old score is a lower bound even
if all earlier incident losses are set to zero, since
removing those losses can only increase delivery. Taking
the entire new risk off the old score and a further
\(10^{-18}\) for display precision is conservative.

| Both means raised | Added tickets | Largest risk charged | Lowest new score | Original saved years 1 / .99 | Wider saved years 1 / .99 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 5% | 165,000 | .000014945 | .500073418 | 42.8205 / 44.0124 | 42.2932 / 43.4808 |
| 8% | 260,000 | .000016261 | .500072101 | 15.4084 / 16.6004 | 14.8811 / 16.0687 |
| 10% | 325,000 | .000017193 | .500071178 | −3.3472 / −2.1553 | −3.8746 / −2.6870 |

At 8% the wider nominal stress gives 112,608.599248
T4-years, saving .01321311% or 1.00013215× relative to
the late-sign control at the shared 50% requirement.
At 10% this particular reserve loses the time advantage.
The figures are sensitivity projections. The base plan
keeps the achieved scores exactly under the [earlier
incident ceilings](gfn_wave_bisect_price.md#checking-the-old-probability-charges).

### Storage and timing that still need testing

Each packed 333,192,839-bit value occupies 41,649,105
bytes. Three additional mathematical values for M, the
row-one snapshot and the old endpoint would occupy
124,947,315 bytes in this encoding. A resident layout
could reserve three separate [96 MiB wide images](gfn_rectangular_buffers.md#whole-image-aliases)
plus two [88 MiB primary images](gfn_ring_stream.md)
for midpoint and endpoint, or 464 MiB before metadata,
witness records, redundant protection, transfer staging
and restart storage. The snapshot can be released after
diagnosis. Retain the parent seed throughout. A successful
production implementation needs to bind the old suffix
to the exact input, rank, span, attempt, split position
and observed midpoint, with exact residue comparison
before splicing. A stale result or shared corruption can
invalidate the two-fault argument.

The price includes six product-equivalent copy slots
and one extra second of administration on each original,
plus over 90.69 seconds of remaining retry supplement.
Sustained protected save, comparison, restoration and
persistence within these charges are unmeasured. Another
6.513398 seconds per full original consumes the wider
nominal gain at current widths. A next low-cost test
would simulate interrupted writes, old-generation reuse,
changed midpoint and stale parent bindings in a small
restart implementation. Require exact recovery against an
independent original, including a forced promotion and
the quarantine limit, before spending on device timing.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_wave_bisect.py
~~~

Initial check 1.09 M4 CPU / 1.26 elapsed seconds.
Independent price script replay .12 CPU / .24 elapsed.
Final check including the incident-rate stress 1.21 CPU /
1.39 elapsed. Peak 80,478,208 bytes across those passes.
The [price researcher's runs](gfn_wave_bisect_price.md#reproduction)
used another .31 CPU seconds. The two checks use different
price derivations and the same tariffs. No GPU or cloud
allocation or new physical candidate test.
