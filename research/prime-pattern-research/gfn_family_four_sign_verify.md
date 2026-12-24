# Reuse the point that proves the last order check

## Protocol · December 23, 2026

The [eight-sign study](gfn_family_four_sign_octants.md)
checked an abscissa twice on each curve. For $F=s^m$
it computed $[F]Q$ and $[F/s]Q$ from Q. Compute
$T=[F/s]Q$ once and check $[s]T$ instead. Measure
the net effect including the restart at T. Compare
to the two calls in the literal study verifier, using
the same arithmetic, curves and input checks.

Take the first 128 two-curve certificates in census
order in each panel. Accept all 512 valid abscissas
and reject both a zero abscissa and the point $[s]Q$
for each. Run one warm-up and six alternating matched
pairs per m. Report the paired and pooled CPU and
elapsed costs, the ladder bit counts and the least
favorable comparison. Require at least a 10% reduction
in pooled CPU on each panel and a win in every CPU
pair to retain the change. Count only verification of
the two submitted abscissas. Exclude point extraction,
data preparation and control faults from these timers.
Use one low-priority thread and the already studied
coordinates. Give no discovery-time credit.

## Measurement

The [short restart](gfn_family_four_sign_verify.py) saved
**40.11% and 45.38% of CPU verification time** over
the two calls in the [study code](gfn_family_four_sign_octants.py).
All 12 timed CPU comparisons and 12 elapsed comparisons
favored reuse. Each row sums six runs on 256 abscissas.

| m | CPU old (s) | CPU shared (s) | CPU speedup | Worst pair | Wall old (s) | Wall shared (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | .212401 | .127198 | 1.670× | 1.643× | .212485 | .127351 |
| 8 | .854786 | .466907 | 1.831× | 1.827× | .854812 | .466936 |

Both implementations accepted all 512 correct abscissas
and rejected 1,024 invalid ones apiece. Per pass the
number of doubling and differential addition pairs fell
from 24,034 to 13,614 at m = 4 and from 50,558 to
26,844 at m = 8. The saving follows directly from the
length of the replaced scalar. For one point the old
count is $\lfloor\log_2 F\rfloor+\lfloor\log_2(F/s)\rfloor$.
The new count replaces the first term by
$\lfloor\log_2 s\rfloor$ and pays for checking, inverting
and normalizing one projective coordinate.

## Why the restart is valid

Use the [abscissa certificate](gfn_family_four_sign_octants.md#why-the-labels-are-rigorous)
for an odd inert prime s. Check the initial difference
and nonsingularity as before. Compute
$(r:z)=x([F/s]Q)$. Require rz to be a unit before
using $r/z$ as the new fixed difference. If the order
is correct, T has exact odd order s at every prime
divisor, excluding infinity and the point $(0,0)$.
Both unit checks therefore pass on a valid witness.
The restarted ladder now requires $[s]T$ to have zero
denominator and unit numerator. This implies exact
order F in every reduction and preserves the
two-curve sufficiency proof.

The measured gain concerns point-order checks on
small certificates. This reuse works for properly
checked points with known prime-power order and is
also available to an optimized ordinary point verifier.
The search must still evaluate each candidate's
screen, generate the witnesses for a positive result
and provide independent verification. The timing
supplies no multiplier for those costs.

## Replay

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_sign_verify.py
~~~

Including generation and negative checks the run
took 5.47 CPU / 5.51 wall seconds on one low-priority
M4 thread, peak RSS 220,889,088 bytes.

## Publication replay

All abscissa verdicts, damage checks and bit counts
repeated. Six new paired comparisons at each size
used .206703 versus .123819 CPU seconds at m = 4
and .861362 versus .470587 at m = 8. Reuse won every
pair, saving 40.10% and 45.37%. The least favorable
CPU ratios were 1.655× and 1.818×. The repeat took
5.32 CPU / 5.34 wall seconds including preparation.
