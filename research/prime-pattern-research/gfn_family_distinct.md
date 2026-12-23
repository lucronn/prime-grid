# One primary per candidate at both recovery tariffs

## Protocol before the inventory replay · December 23, 2026

The [last estimate](gfn_family_column_middle.md) protects the larger
of two totals. One takes the most expensive job at each deadline
repeatedly under the pilot tariff. The other uses distinct jobs
under the integration tariff. The [original decision](gfn_discovery_parity_rates.md#receipt-and-device-decision)
uses the repeated ceiling as a qualification gate. Preserve that
gate and both archived hardware results. Ask what costs the actual
search can incur when every primary consumes a different rank,
including in the pilot stress scenario. Keep the identical premium
on every retry grant. First check whether the new pilot ceiling
is covered by integration at every tariff used.

A preliminary independent bound using the twelve group capacities
and the old exact distinct total predicts 93,512.230339 to
93,512.597889 conditional T4-years at the existing quota. Test the
nominal bill against this interval before making any change. Require
a reduction in **both** lower-yield scenarios at fixed quota too.
Compare with a separate reverse-order price calculation to less than
one 10^−12 ms tick per job. Recheck the 14 existing nominal policies,
the original repeated ceilings, all screening and verification
fees, and the score at each quota. Use the same sampled ranks as
before. Bound the effect of losing the latest measured speedup at
d = 512 alone, where the earlier pilot was maximized. Use only the
public 42-bit inventory. One low-priority host thread. No GPU runs.

Keep reserve reductions distinct from work saved on the same list.
Make no change in the estimated cost of a step, discovery odds or
proof strategy on the strength of a schedule bound.

## Replay and interpretation

Use **93,512.259829 conditional T4-years** for a single campaign of
distinct primaries at .500089126765061 modeled discovery and proof.
The repeated qualification benchmark remains 93,537.531109 years.
Removing its excess provision from the campaign estimate releases
25.271280 years, 0.027017% or a budget ratio of 1.000270×. The time
saved executing an identical test list is zero. The modeled hardware
saving for the new middle transform under the same distinct policy
is 93,913.879762 − 93,512.259829 = **401.619933 years**. Do not add
that to the earlier comparison of the two qualification benchmarks.

Every one of the 5,801,814 canonical bases has one owner before
the first screen. The [42-bit inventory](gfn_discovery_prefix42.md)
counts 3,603,715 of those owners. A primary uses its rank once.
A restart belongs to the separate retry budget even when it returns
to the same rank. Thus both base tariffs face exactly the same
family of feasible primary lists. For any list, the integration
tariff has at least the same charge per publication and redraw,
plus the per-plan and exit premiums. All other charges agree.
Consequently its maximum covers both stresses. If a future policy
uses repeated primary slots outside the retry pool, this argument
will require revision.

Preserve the [historical repetition test](gfn_discovery_parity_rates.md#receipt-and-device-decision)
for hardware qualification. Neither a faster step nor additional
admissions follow from repricing the charge. There are still
1,582,313 primaries, 3,152,037 retry grants with 1.05 times a
full original-rate span per grant, 442,688,211,600 screen windows,
both screening reserves, and all proof, independent replay and
audit fees. Long-run throughput, prime density, independence,
deep survival and the incident model remain conditional.

| Relative yield | Jobs | Repeated pilot | Distinct pilot | Distinct integration | Reserve freed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,582,313 | 93,537.531109 | 93,467.492679 | 93,512.259829 | 25.271280 |
| .99 | 1,598,296 | 94,464.812800 | 94,393.844285 | 94,439.063616 | 25.749184 |
| .95 | 1,665,597 | 98,368.544907 | 98,295.249783 | 98,342.373155 | 26.171752 |

The 82.6875-bit option still wins across the 14 nominal policies.
The second-best at 82.625 bits costs 93,512.967194 T4-years, a gap
of .707365. Its 1,197 extra jobs alter both its retry fee and the
marginal price of the last available distinct rank. The original
calibration target for this menu is .500088989126348. The winning
quota and modeled score match the incumbent exactly.

## Two independent checks

Let \(M=1,047,024\) denote eligible steps per mixed span and
\(Y=31,557,600,000\) ms. Sorting the twelve [full class counts](gfn_family_column_coverage.md#complete-intervals)
by mixed spans per job \(b-2s\), even without rank limits, forces
any full nominal sum into [490,650,619, 497,397,431]. Recover the
number of mixed spans in the old distinct maximum directly from
its published centered price numerator U. In units of
\(1/(10^{15}D)\) ms with \(D=12,102,613,775\), the common price
origin already includes 298 mixed spans per job. Modulo D all
decimal terms vanish. Thus with n jobs and E total mixed spans,

\[
 U \equiv 5,386,190,571,241,010 \cdot 11,894,915,517
          \cdot M(E-298n)\pmod D.
\]

The coefficient and D have gcd five. The period D/5 exceeds the
capacity interval, which leaves exactly E = 491,100,024. Applying
the new rate to this feasible previous maximizer gives a lower
bound. Applying it to the minimum possible span count and old
maximum charge gives an upper bound. Both include the new setup
charge. This gives [93,512.230339, 93,512.597889] before reading
the individual keys. The exact new maximum has 491,037,070 spans.
Holding the old maximizer fixed would undercharge the bound.

The [replay](gfn_family_distinct.py) uses independently reconstructed
log lengths and exact rational prices. At each ascending deadline take
the most expensive unused positions. A missing position can replace
a cheaper one or exchange with a later choice because all later rank
limits include this prefix. This attains the maximum by induction.
The [extension argument](gfn_discovery_height_blocks.md#charging-distinct-work)
covers partially filled lists. For efficiency round prices upwards
to integer ticks of \(10^{-12}\) ms. The twelve class offsets have
different residues modulo a full original mixed step in these ticks.
Rounding therefore introduces no cross-class tie. Restore the
fractional part once per class after the selection. The independent
backward calculation with rounded keys and decimal fees agreed within
one tick per job across all 16 policies. The old exact distinct
numerator and all three original unadjusted sums were also replicated.

## d = 512 exposure

Of 37,446 such positions only 37,368 are inside the last nominal
deadline. The new maximizing list uses all 18,669 below the
317-span transition and 18,699 above it. Returning just these jobs
from B to the prior staged method at the same fees adds at most

\[
 (18,669\cdot298 + 18,699\cdot299)M
 (5.293755794779\ldots-5.269105334318\ldots)/Y
 =9.122681\text{ T4-years}.
\]

Reoptimizing with this price attained the limit at 93,521.382510
T4-years. This bounds exposure to losing only the latest gain on
those jobs. A broader loss of transfer could cost much more. The
two physical controls remain available. Their impact on the funding
estimate alone gives little reason to spend another GPU allocation.

Run `python -B gfn_family_distinct.py` with the [pinned single-thread
environment](gfn_discovery_prefix42.md#reproduction). The first
development run used the quota record in place of the complete
depth plan for the historical check and stopped before pricing.
The corrected replay took 11.40 user seconds, 12.47 elapsed and
509,755,392 peak bytes on the M4. No Colab or new labels.
