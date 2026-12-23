# Screening thresholds for the variable octet fields

## Protocol after the five-depth study · December 21, 2026

The [price study](gfn_aligned_octet_price.md) fixed five
depths. A pilot interpolating the product of jobs and depth
suggested the best screening multiplier against earlier paired
arithmetic is about .756 on the alternating forward version.
Replace the interpolation by a search over every relevant
integer quota and a continuous sieve endpoint in the original
interval. Confirm feasible witnesses with the full prefix
calculation and whole screening windows. Compare to the five
measured sign endpoints. Reject an unresolved gap of .0001 or
more in the screening multiplier. A comparison of virtual
instructions supplies no device speed credit.

* For plain and worst mixed carry use the common control
  720/721, forward 641/643 and local 650/652. Shift the common
  transform total by \((c-770)8257\cdot256\) for each carry
  count c. Use 8,838,021,632 for the ordinary transform and
  8,033,501,696 for the alternating one. Test the observed
  hoisted version with zero extra static instructions and
  the earlier 10,092,544 instruction surcharge on the new
  alternating step. Charge the more expensive adjusted phase
  on retries. Keep all other [tariffs](gfn_aligned_octet_price.md#matched-cost-thresholds).
* Compare each paired control and V against its own historical
  total. Also compare V against the earliest paired total.
  Test both density assumptions and report a concrete threshold
  for an all-in host screen comparison. Use no prime labels,
  device work or cloud compute.
* Within each interval carry the deeper endpoint's conservative
  [conditional sign bound](gfn_aligned_octet_supply.md#conditional-deep-supply)
  back to its shallower edge. Check it covers the entire assumed
  mean curve. Keep the unverified conditional prime floor and
  dependence assumptions explicit. No new harmonic measurements.

## From instruction counts to rates

Use each [transform control](gfn_aligned_octet_transform.md#compiler-comparison)
with both the old and new [carry](gfn_aligned_octet_carry.md).
For each phase multiply the earlier measured ms per step
by the new-to-control ratio of total virtual instructions.
The alternating version with hoisted parameters still
replaces 207,618,048 shifts by signed high multiplies
in a generic full batch. Splitting the field batches
reduces that number but changes launch and occupancy costs.
The resulting arithmetic reductions below are assumptions
for pricing. Native timings remain open.

| Transform | Carry | Mixed reduction | Plain reduction |
| --- | --- | ---: | ---: |
| Ordinary | Forward | 1.887650% | 1.912314% |
| Ordinary | Local | 1.669844% | 1.694455% |
| Alternating, hoisted | Forward | 2.079159% | 2.106377% |
| Alternating, hoisted | Local | 1.839256% | 1.866410% |
| Alternating, extra reads | Forward | 1.951888% | 1.979071% |
| Alternating, extra reads | Local | 1.711984% | 1.739104% |

## Bounding the search over fractional depths

Let \(b\in[79,83]+\log_2(5/4)\) be the actual bit depth.
At each of the four open intervals, the deeper endpoint
has a conditional sign-model mean fraction bound above
\(.90\cdot32/b\) evaluated at the shallower endpoint.
This follows by substituting 9,566, 9,692, 9,834 and 9,949
into the [mass formula](gfn_aligned_octet_supply.md#conditional-deep-supply).
The survivor count decreases with depth on every realization.
Thus the same five simultaneous bounds cover the mean curve
between measurements under the same higher-lift model. The
actual prime density, history dependence and hardware failure
model remain conditional across the whole interval.

Let m be the integer primary quota. With each of the two
density multipliers d use \(p=1.781072417990198\,db/333192839\),
\(G_i=1-(1-p)^{m-g_i}\) at each original gap \(g_i\) starting
at zero, and F the shortage-adjusted fill factor. For each
gap the chord \(FG_i\) dominates the suffix bound because
the shortest-candidate probability is at least p and
\(F\le1\). Subtracting the two expressions gives two
nonnegative terms, one from the unfilled fraction and one
from replacing the shortest-candidate probability by p.
With \(G_{s+1}=0\) and the [pressure](gfn_prefix_recovery.md#incident-and-retry-bounds)
at each gap denoted by \(r_i\), summation by parts gives
the exact pre-debit score

\[
 F\left[G_0-\sum_{i=0}^s r_i(G_i-G_{i+1})\right].
\]

Search all 110,001 quotas from 1,560,000 through 1,670,000
per density. Fewer fail even at the largest p, unit fill and
zero incident pressure after the fixed debit. More cost
strictly more than the already feasible shallowest plan.
The retry budget is increasing. In the original Bernstein
bound write \(\rho=1-\exp(-.00622298)\), \(c=7\cdot39-1\),
\(z=-\log(.0005)\), and \(v=z(\rho+1/3)\). The critical
excess and the retry count before rounding are

\[
 \delta=v+\sqrt{v^2+2z\rho(318m+c)},\qquad
 R=(\delta+318m\rho+c)/(1-\rho).
\]

Take the ceiling, subtract 1,186 and add 5,000. Every root
was more than \(10^{-8}\) from an integer. Check the exact
historical retry procedure at all five original depths and
each selected witness.

For each m solve \(G_0=\) target plus fixed debit for
the initial necessary depth. At that depth F is an upper
bound on feasible fill. Each difference \(G_i-G_{i+1}\)
is a sum of terms \(p(1-p)^h\) with \(h<m\), increasing
throughout the search since \(mp<1\). Its value at the
initial depth gives a lower bound on the loss. Lower-bound
each pressure by keeping the first-prime and quarantine
terms, and the first eight overflow masses in the
single-fault branch. For the initial binomial mass with
T trials, threshold \(k=42\) and overload probability q,
replace the falling factorial by \((T-k+1)^k\) and
\((1-q)^{T-k}\) by \(\exp(-(T-k)q/(1-q))\). Propagate
that lower bound by the exact mass ratios. Discard the
remaining pressure terms for this relaxation alone.
Substituting the upper fill and lower loss into the
display gives a stronger necessary depth by inverting
\(G_0\) a second time.

For each control maximize the remaining budget divided
by the screening charge at this relaxed depth. A positive
ratio decreases with depth at fixed quota, so this bounds
the best feasible multiplier from above. For its maximizing
m, use the full 60-digit Decimal score, increase the depth
as needed, and round up to complete windows of \(2^{22}\)
positions. There are \(2^{b-44}\) such windows before
rounding, including \(2^{26}\) early windows. Recheck
the full target, starts and cost. The forward relaxation
uses binary64 with \(10^{-9}\) padding on depth and ratio.
It is a numerical enclosure subject to rounding. Across
all 56 cases the largest gap from the accepted Decimal
witness to the numerical upper estimate was below
\(1.4\cdot10^{-7}\). The prespecified tolerance was .0001.

## Maximum screening multiplier

Each entry gives the nominal and .99-density results
respectively. The factor multiplies the full transferred
screening bill, including the early 58.675 years. Lower is
better for a measured screen. These are break-even prices
before extra setup. Equal odds include terminal proofs,
retry capacity, audits and independent verification.

| Transform and carry | Earlier paired | Slower paired | V vs V | V vs earlier |
| --- | ---: | ---: | ---: | ---: |
| Ordinary forward | .680303 / .681548 | .724082 / .726442 | .766385 / .768253 | .484691 / .485533 |
| Ordinary local | .603254 / .604337 | .641690 / .643764 | .679906 / .681541 | .429205 / .429938 |
| Hoisted forward | .756028 / .757434 | .805111 / .807755 | .851328 / .853429 | .539333 / .540285 |
| Hoisted local | .662440 / .663647 | .704976 / .707269 | .746350 / .748163 | .471822 / .472639 |
| Extra reads forward | .704871 / .706167 | .750365 / .752817 | .793956 / .795899 | .502411 / .503289 |
| Extra reads local | .617507 / .618619 | .656928 / .659054 | .695916 / .697593 | .439465 / .440219 |

For the hoisted forward model with earlier paired rates,
the best nominal witness uses 81.7627306 bits, 1,600,206
primaries and 3,187,595 retry starts for .5000882500353.
At .99 density it uses 81.7735698 bits, 1,616,157 primaries
and 3,219,293 starts for .5000884075862. Restricting the
choice to the original five depths gives .712282 / .714197
as the maximum full screen multiplier. In the nominal
ordinary forward case the exact feasible V versus earlier
ratio is .48469073, slightly below the rounded .485
[host gate](gfn_aligned_octet_screen.md).

### High-band comparison

For a benchmark of the high bands alone, keep the early
58.675 years fixed and repeat the optimization on the
hoisted forward version. The primary historical charge
per late window is \(1.25\cdot.278581776\) seconds.
The final column gives the remaining nominal budget per
primary job at the suggested ratio and the stated witness.

| Control | Nominal bound | .99 bound | Nominal b | Suggested ratio | Seconds left per job |
| --- | ---: | ---: | ---: | ---: | ---: |
| Earlier paired | .750483 | .751964 | 81.773002 | .75 | 24.66 |
| Slower paired | .800894 | .803622 | 81.842566 | .80 | 47.99 |
| V vs V | .847555 | .849737 | 81.611926 | .84 | 344.59 |
| V vs earlier | .531846 | .532872 | 82.261362 | .53 | 133.12 |

For the earlier paired comparison, target **at most .75**
of the original shift-four elapsed time in each matched
host panel. Include marking, Euler filtering, powers,
assembly, tags, all probes, direct confirmation and results.
At the nominal witness a .75 ratio would leave only
1.250 T4-years of margin on 112,353.623 years, about
.00111% or 1.000011×. The 345/351 rounded-issue ratio
against the alternate anchor is a different comparison.
The screen needs an actual matched timing and the
corresponding device arithmetic to earn time credit.

## Reproduction and cost

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_frontier.py
~~~

The [driver](gfn_aligned_octet_frontier.py) used 2.93 M4
CPU / 4.37 wall seconds, peak RSS 97,927,168 bytes.
Including the first run with an overly strict gross-only
lower quota check, corrected to include the fixed debit,
and the full-fee pilot, total 6.77 CPU / 9.14 wall seconds.
No target powers, accelerator or cloud allocation.
