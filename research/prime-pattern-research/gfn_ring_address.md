# Testing additive shared addresses on the original ring

## Decision before compilation and allocation · December 21, 2026

The [row-local carry pilot](gfn_ring_rows.md) missed its
timing and stability targets. Keep **the original carry**
and change the column and middle shared transposes
together using the [new address functions](gfn_ring_alternative.md).
Folding the orientation into the physical permutation
allows many offsets to become constants. The ordinary
virtual work proxy drops 5.707223%. Every internal
cooperative square exercises both column passes and a
separate middle pass. If latency and traffic hide the
instruction savings the complete square may gain nothing.

Use the [row pilot protocol](gfn_ring_rows.md#pilot-decision)
and identical numerical gates, amounts, controls and
shift-four data, substituting the new addresses for R.
Keep both old and new transforms in one binary and share
the exact same roots, global memory order, ordinary carry,
draws and multiplier schedule. Route the two original
controls to the same compiled kernels. The independently
replayed ordinary reference uses original addressing.
Gate all 15 native kernels on zero stack and spills and
all four cooperative ones on the previous device limits.
Check both sets of separate forward, inverse and middle
kernels for zero local bytes, at least two, two and three
resident blocks respectively and exactly 32, 32 and
16 KiB in the control or 32, 32 and 17 KiB in the new
implementation. Require identical ordinary boundary
images under both multipliers, all prefix damage checks
and all connected endpoint comparisons.

To allow more warmup during the ongoing temperature
rise seen previously, run the entire fixed 16-round chain
twice. Restore the original seed, tables and cursors
for the second tour. Verify the first tour in full, then
score only rounds 10–15 of the second tour. Record all
clock and temperature samples. The same 72 scored
slices, two halves and 24 bracketed observations apply.
These are repeated workloads. Retain the 2% stability
limit and 0.841% pooled, bracketed and phase hurdles.
No reruns selected by timing or sensor values. A pass
would warrant larger two-input validation. Compute
exposure and price stay at their prior values here.

Pin the complete sorted source manifest. Require a
verified release from the previous experiment before
launch and the same supervised idle zero-balance T4 path
with a 375 s work window. Keep separate receipts and verify
the worker outputs, usage and release.


## Preflight

The [driver](gfn_ring_address_t4.py) packages 18 inputs,
SHA256 of the sorted JSON hash map
`4b5c4c324e0d12585b7d6bdf8f95e853421cb2e61b78b59744e9800b564ac5ac`.
The standalone sm_75 virtual counts matched those in the
[address study](gfn_ring_alternative.md#static-result-and-limits)
for both layouts. All four ring bodies retained seven block
and one warp barrier including the placeholder grid barrier.
The two tours execute the same fixed schedule and reinitialize
every buffer. Verify 384 slice records, 64 sensors, both
prefixes and end tags, 470 lines overall. Sum all 1,152
arm times against trial wall time. Report saving per step,
including the standalone middle and endpoints. Dividing by
the number of internal launches gives an equivalent only.

The generated header has one root type and both middle
allocations. The two cooperative headers coincide after
renaming the namespace and the column dispatch. Independent
checks covered all 8,192 column addresses in each direction
and 4,096 middle words, plus every dispatch site. Clang 22
host and sm_75 syntax passed. Low-priority M4 preflight
used 4.32 CPU / 4.82 wall seconds, peak 213,975,040 bytes.


## Device result

Attempt `1e0ccc8cd9aa4024aad94e1997cac6d7`.
Report SHA256
`b7d2a9873969b123b106a17f8c60b5fdd09f831d00a9b38b67dbb518546d064b`.
The [offline replay](gfn_ring_address_replay.py) takes the
attempt ID in the [probe environment](gfn_ring_probe.md#resources-and-reproduction).
It reproduced the compiler, schedule, timing and meter
checks. An independent implementation agreed on both tours,
1,152 times, 64 sensors, 470 lines and the decision.
The times sum to 170,346.516586 ms across both tours.
The preheat tour was excluded from the scores as planned.

All 15 kernels had zero stack and spills. Forward, inverse
and middle registers changed from 63/63/80 to 64/61/79.
The middle used 17 KiB and three blocks per SM. The two
column and four cooperative kernels each used 32 KiB with
two blocks per SM. All four cooperative kernels used 64
registers. Empty barrier 1.802047 µs. Both multipliers,
damage checks, ordinary transitions, signed wraps and
complete word comparisons passed.

| Work | R wins vs F | Saved vs F | Saved vs mean | µs saved / step vs F | µs saved / step vs mean |
| --- | ---: | ---: | ---: | ---: | ---: |
| All | 25/72 | −0.753921% | −0.112421% | −35.698 | −5.357 |
| Bracketed | 5/24 | −0.821714% | −0.034828% | −38.813 | −1.658 |
| Mixed | 14/36 | −0.597611% | 0.018974% | −28.297 | 0.904 |
| Plain | 11/36 | −0.915118% | −0.247859% | −43.331 | −11.814 |

On the scored 2,340 connected steps C/R/D totaled
11,155.715317 / 11,163.531128 / 11,146.274811 ms.
F totaled 11,079.996719 ms. R took 4.770740 ms per step
against F at 4.735041 and mean control at 4.765383.
The pilot required a 39.822 µs saving per step versus F.
R lost against C and D separately, both phase halves
against F and both earlier-order comparisons. Neither
null won. The largest duplicate gap was 0.427971%.
Scored temperatures spanned 76–77 °C and SM samples
435–450 MHz. The original controls stayed within
1.720132% drift. R drifted 2.447813% on mixed and
2.526595% on plain. **Reject for timing and stability.**
The local instruction gain received zero price credit.

## Cost and checks

The previous release preceded this assignment by 10.066 s.
Build 14.484 s, trial 186.909 s, received at 210.941 s
and released at 211.461 s. All 46 readings satisfied
the free allowance, peak 1.32 CU/hour, 0.077536 elapsed
equivalent, zero metered. The account subsequently read
zero balance, zero assignments and zero rate.

The M4 controller used 29.73 CPU / 214.38 wall seconds,
peak 121,536,512 bytes. Final offline replay used 1.12 /
1.29, peak 72,089,600 bytes. The independent check took
0.08 / 0.16, peak 23,379,968 bytes. Availability checks
took 1.72 and 1.30 CPU seconds. Synthetic checks rejected
all 470 singly damaged lines and three resource or duration
errors. The initial mock supplied three surplus symbols
and was correctly rejected. Mock runs 1.29 and 1.33 CPU
seconds, peak 71,794,688 bytes.

## Sensitivity chosen after both results

The faster of two controls favors them on noisy slices.
As a deliberately favorable sensitivity for each challenger,
take the slower of the controls per slice. Could any
counterfactual time between the two recorded times achieve
0.841% in all required groups? Also extrapolate the two
control observations linearly to the challenger's position,
allowing a separate time trend on each slice. Calculate
the minimum uniform bound on absolute second differences
in µs per step that would allow a hidden 0.841% gain over
that trend, overall, by phase and when bracketed. Include
all 72 scored slices for each pilot and check the group
bounds with exact arithmetic. These diagnostics cannot
reverse the pilot decisions.


## Can time drift hide a large enough saving?

An [exact replay](gfn_ring_order_bounds.py) gives a negative
answer if each unobserved control time is restricted to
the interval spanned by the two observations on the same
slice. An arbitrary time process can leave that interval.
The calculation is a sensitivity to specified assumptions.

For each slice write \(r,c,d\) for the positions of R, C
and D in the order, numbered 0 through 2. Let \(B_i\)
be the time the original control would have taken at slot
\(i\). Take \(B_c=C\) and \(B_d=D\). The largest value
of \(B_r\) in the interval model is \(\max(C,D)\).
Summing those maxima gives the most favorable denominator
for the challenger on every group at once.

For a separate drift model with no interval restriction,
let \(L=C+(r-c)(D-C)/(d-c)\), the affine prediction. For
any three values their interpolating quadratic gives

\[
 B_r=L+\frac{(r-c)(r-d)}{2}(B_0-2B_1+B_2).
\]

The coefficient is 1 for an outside slot and −1/2 for
the middle. Suppose the magnitude of the second difference
is bounded by \(K n\) on an \(n\)-step slice. The most
favorable time is \(L+K n w\), with \(w\) the absolute
coefficient. The threshold condition for each group is

\[
 K \ge \max\left(0,\frac{\sum R/0.99159-\sum L}{\sum nw}\right).
\]

The largest of the four bounds is sharp for those four
saving requirements. The same per-slice signs maximize
every group simultaneously. This gives drift complete
freedom to favor R's position. Strict slot, stability,
direct control and null checks remain separate.

| Pilot | Group | Savings at max C,D | Savings at L | Required K, µs/step |
| --- | --- | ---: | ---: | ---: |
| Row | All | 0.599926% | −0.347395% | 64.543 |
| Row | Mixed | 0.637226% | −0.183753% | 55.749 |
| Row | Plain | 0.561429% | −0.516726% | 73.613 |
| Row | Bracketed | 1.202233% | 0.452472% | 35.368 |
| Addresses | All | 0.520962% | −0.964225% | 103.228 |
| Addresses | Mixed | 0.628047% | −0.880986% | 98.398 |
| Addresses | Plain | 0.410634% | −1.049941% | 108.210 |
| Addresses | Bracketed | 0.739872% | −0.034828% | 84.095 |

The pooled control totals would need at least 25.775
and 36.219 ms *more* than the sum of the slower times,
respectively. Plain sets both simultaneous curvature
thresholds. Control pairs alone cannot identify the
unobserved second difference. The exact tests retire both
implementations from further sustained testing here.

Use the same environment as the pilot and run
`gfn_ring_order_bounds.py` with no arguments. The replay
verified all six orders on 21 curvature values, reconstructed
each maximizing triple, and checked the binding equality
with rational arithmetic. An independent integer-tick
calculation reproduced the results and failed at a cap
\(10^{-12}\) µs/step below each optimum. M4 replay
1.28 CPU / 1.68 wall seconds, peak 72,843,264 bytes,
independent 0.08 / 0.16, peak 21,954,560.

The [sustained benchmark](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
still gives 113,261.547 T4-years at nominal modeled joint
odds .500088250031. The earlier historical reference is
112,353.623. The [joint schedule](gfn_joint_exposure.md)
requires 1,570,382 initial jobs with 3,128,327 retry starts,
proof costs, independent replay and recovery. The measured
3,271,642 survivors cover 44-bit screening. Deeper inventory
and prime density remain assumptions. The trials exercise
short segments without a full candidate test. Next examine
whether the [one-word predecessor](gfn_scale_projection_ring.md)
can reduce time on the original column layout, after
checking decoded residue equivalence across its different
permitted carry choices.
