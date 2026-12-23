# How much does the compiled square vary across the active grid?

## Protocol before the population compile · December 21, 2026

Two d values supplied the measured R timings. The 484 example
has since failed the shallow screen. The 538 example still
survives. A compiler can specialize the arithmetic for an
immediate coefficient, shift, sign or zero. If the benchmarks
produced atypically short kernels, the [campaign estimate](gfn_discovery_cadence.md#conditional-costs)
could be optimistic. At the existing rates a 2.253% increase
in mixed step time alone would reduce the modeled saving to
10%. Time and virtual instruction count are different quantities.

* Reproduce the pinned 41-bit mask of 3,692,511 unique bases.
  For every d select its smallest and largest surviving C.
  Sort the five variable field indices in increasing order to
  match the hardware trials. Keep the two original timing inputs
  as separate controls even if the same input occurs twice.
  Do not inspect the 42-bit outcomes.
* For all 122 extrema rerun the integer projection, guard-edge
  and short-ring controls with seed 20261221973, both scalar
  factors and the real field scales. Require equality to the
  exact integers and all stated word bounds. Independently
  check the extrema against a full scan of the live row values.
* Generate the actual seven arithmetic kernels for each plan.
  Confirm that the plan coefficients and prime table are
  the only input changes in the square source bundle. Compile
  sequentially for sm_75 with the existing Clang PTX checker.
  Compare to both controls by role, preserving opcode counts,
  operand widths, predicates, branch destinations, barriers,
  byte operations, warp exchange and memory traffic. Reject
  calls, local memory, missing roles, control or memory changes.
  Report all distinct instruction counts and the distribution
  of changes. Test whether any role exceeds the larger control
  site count by 2% or more. If so prioritize a native build
  of that case. Retain every smaller discrepancy for review.
* A matching result screens for variation in virtual code only.
  Quantify no campaign gain from these checks. A change in
  the remaining time estimate requires sustained device evidence
  with matched controls or a validated mathematical improvement.
  Use a single low-priority thread, temporary files and no GPU.

## Endpoint results · December 21, 2026

The [offline sweep](gfn_discovery_parity_extremes.py) reproduced
the [41-bit survivor mask](gfn_discovery_parity_siblings.md#direct-check).
A second enumeration of every surviving C using a recomputed row
key agreed on all 122 distinct endpoints. Both scalar factors
passed the guard and short-ring checks at every endpoint. The
1,464 squares covered 515,328 inverse words. Including the initial
guard tests gives 54,656 positions with 27,058 parity corrections.
Nearest-only reconstruction missed the correct lift 3,946 times.

The table counts Clang sm_75 virtual instructions. An instruction
sequence here records opcodes and predicate sense. The two controls
each used 912 forward, 936 inverse and 1,945 middle sites.

| Role | Sites across endpoints | Frequency in ascending site order | Sequences |
| --- | --- | --- | ---: |
| Forward | 912 | 122 | 1 |
| Inverse | 936 | 122 | 1 |
| Middle | 1,945 | 122 | 1 |
| Exit ×1 | 536–537 | 58, 64 | 3 |
| Exit ×3 | 536–537 | 61, 61 | 3 |
| Pipeline ×1 | 2,605–2,610 | 5, 32, 39, 38, 7, 1 | 56 |
| Pipeline ×3 | 2,605–2,610 | 6, 36, 36, 37, 6, 1 | 56 |

The d = 484 and 538 pipelines used 2,606 and 2,608 sites
respectively. The largest excess above the larger control was
2/2,608 = 0.07669%. Every role passed the 2% size criterion.
The population comparison checked normalized control transfers,
barriers, warp-exchange opcodes and counts of typed memory
instructions. This measures static variation. Radix extremes
can miss interior cases with exceptional compiler output.

### Independent check

A separate calculation reconstructed the d = 458 minimum from
field indices (0, 1, 6, 28, 33) and the d = 638 maximum from
(3, 10, 19, 24, 56). It generated 38,305 progression primes and
checked the selected rows by direct powers. The two endpoint
radices were

~~~text
458 482742994048327419011378018950024166548413874634
638 502321740933598795441194322666682214404153410174
~~~

A second parser compared those two plans and the d = 538 control
across 21 kernels. Control flow, predicates, shuffle and barrier
operands and per-block memory traces agreed. For each scalar
all 80 enumerated pipeline paths and 12 exit paths were equal
or shorter than the control. The maximum bound on |h| was
10,800,635, the lift bound .995023775 and the projection error
bound .289254633/65536. These stronger checks covered three
plans. Throughput across the wider pool still needs device data.

### Correction to the motivating sensitivity

The 2.253% figure in the protocol used the [older joint rate
sensitivity](gfn_discovery_parity_siblings.md#budget-sanity-check).
With the [updated redraw charge](gfn_discovery_continuous.md#conditional-50-budget),
a uniform fractional increase x in the two calibrated step times
gives 99,215.691838 + 92,593.060448 x T4-years. The modeled saving
falls to 10% at x = .02221042 and to zero at x = .14373647.
If only the mixed phase slows, the corresponding rates are
5.573220 and 6.239857 ms, increases of 2.2350% and 14.4637%.
The preregistered 2% static screen has a different unit and
stands as run. No change to the campaign price follows from PTX.

### Reproduction

Run `gfn_discovery_parity_extremes.py` with the [low-priority
Python prefix](gfn_discovery_survival.md#reproduction-and-resources).
The SHA-256 digests cover the ordered d and C lines, then
the combined plan and kernel signatures, respectively.

~~~text
a2f656dc56f9fdbcc74bf08a76b2138f714418de3096370a5bbb07d3f849a4c2
56f25ba2663fb9b4d087fcb3d7f6ccb90d791f802a25e2ab5f041ee7d8f5b556
~~~

The main run used 108.54 CPU / 110.87 elapsed seconds on one
low-priority M4 thread, peak 265,191,424 bytes. The control
preflight took 3.99 CPU / 4.45 elapsed seconds. The independent
audit took 3.41 CPU / 3.60 elapsed seconds, peak 178,421,760
bytes. The 42-bit band stays reserved.

### Sanity check protocol

Check both benchmark inputs once more by direct modular powers
for all 524,287 values of k from 1 through 2¹⁹−1 in q = 1 + 2²²k,
including composite q. Require the published first divisor for
d = 484 and no hit for d = 538. Independently recompute the
latter digit count, exponent length and prefix fraction. Read the
archived equal-marker report, verify its digest and reconstruct
the timed totals and phase counts. Reject a mismatch in any
quoted figure at printed precision. Use one low-priority thread
offline and no new screening band.

### Sanity check results

For each base C, direct GMP modular powers checked
`powmod(C, 1 << 21, q) == q-1` for every k above. At d = 484
only [q = 49,614,422,017](gfn_discovery_parity_inventory.md#measured-inventory)
hit. At d = 538 there were no hits. Since C is even and its
order at any prime divisor must be 2²², this covers every
possible prime divisor below 2⁴¹. The second input remains
unresolved.

Using 65-digit decimal logarithms, with N = 2²¹, the floor
of N log₁₀ C plus one gives 100,157,849 digits. The floor of
N log₂ C − log₂(2(C/538)² 269⁵) gives 332,716,829 steps.
The [longest checked prefix](gfn_discovery_continuous.md#connected-t4-result)
covers 4,780 steps, or .001436657%. Timing branches revisit
earlier work.

The [equal-marker report](gfn_discovery_cadence.md#receipt-and-reproduction)
matched its recorded SHA-256. Summing the 36 unique TIMED lines
independently gave 18,726 steps per arm. GPU totals were
81,551.627355, 66,536.720215 and 65,934.989747 ms for V, S and F.
Standard parity saved 18.411536% against V. F beat S in 12 of
12 groups, with a .904358% pooled gain below the 1% criterion.
The two screens, logarithms and receipt replay took .32 CPU /
.35 elapsed seconds, peak 44,974,080 bytes.

### Joint sensitivity protocol

Keep the existing three funded quotas, retry allowances and
charges, and keep historical V fixed. Raise both calibrated
step times by 5% together, using the slower tested independent
verifier in all three cases. Report the cost, percentage saving
and increase in both step times at cost parity. Cross-check the
linear calculation with the original price functions including
the distinct-list price. Flag a discrepancy over .000002 T4-year
or loss of the modeled advantage. The .95 density case requires
the [higher conditional supply assumption](gfn_discovery_ordinary.md#yield-and-checkpoint-sensitivity-results).
This is a stress test of an assumption, with zero timing credit.

### Joint sensitivity results

**The saving falls to 2.92% in the combined adverse case.**
This scenario assumes 5% lower prime density, a 5% increase
in both calibrated step times and the slower measured
independent verifier. It also assumes enough additional
survivors to fund 1,685,000 primary tests at comparable odds.
At the original 1,600,004 tests and that lower density the
modeled delivery probability is only 48.240547%.

| Relative density | Primaries J | Retry grants A | T4-years at +5% step time | Saving vs fixed V | Speedup | Extra step time at tie |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,600,004 | 3,187,193 | 103,910.856399 | 7.655062% | 1.082896× | 14.302895% |
| .99 | 1,616,168 | 3,219,315 | 104,924.947033 | 6.753846% | 1.072430× | 13.125595% |
| .95 | 1,685,000 | 3,356,100 | 109,243.301182 | 2.916151% | 1.030037× | 8.365123% |

Use B = the [adopted S budget](gfn_discovery_cadence.md#conditional-costs)
at the corresponding density, m = 5.451383687508 and
p = 5.423939039535 ms. For a fractional increase x in both
step times the sensitivity is

~~~text
Q = ((330727760 J + 1.05 × 1048576 A) m + 2097151 J p) / 31557600000
T(x) = B + 65.511538857672 + x Q
x at tie = (112524.691365 − T(0)) / Q
~~~

The constant increment charges all 164 independent replays at
the slower verifier rate. The arithmetic term Q includes the
charged retry spans. Its values are 92,593.060448, 93,528.464946
and 97,511.746123 T4-years. The maximum primary bill still
binds at d = 538 for proportional rate changes. For each row
the [full calculation](gfn_discovery_cadence_cost.py) evaluated
both the pilot and the most expensive distinct list using
the scaled rates, their separate fees and the S checkpoint
peaks at x = 0, .05 and the cost tie. The pilot bound was
larger in all nine cases. The largest difference from the
formula with printed B was .000000368 T4-year. The table
uses the full calculation. This replay used 9.91 CPU /
9.97 elapsed seconds and 178,585,600 bytes peak.

The table fixes the earlier generalized Fermat control at
112,524.691365 T4-years. It tests relative degradation of the
new method only. Actual deep supply, prime frequency and
sustained device performance remain unverified. None of these
sensitivities supplies a discovery date.
