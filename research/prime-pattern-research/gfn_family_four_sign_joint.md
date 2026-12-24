# Does sharing the factors speed up a complete shallow screen?

## Protocol before the native screen · December 24, 2026

The [minimum-cut selection](gfn_family_four_sign_closure.md)
reduced time for constructing the two power lists in Python.
Include forming each key, matching both signs and updating
every survivor in a compiled comparison. The selected population
uses public counts through 38 bits. This is an arithmetic and
elapsed-time test on that fixed set.

* Freeze the 62,071 directions, 14,979 scales and 22,404
  scale tags of the first sufficient cut at 369/64. Include
  every admissible raw geometry on the selected endpoints,
  including all early removals. Compare individual powers on
  both axes to the shared prefix graph with norm reuse. Give
  both implementations the same scale-tag order and contiguous
  interval scan. Require equality of every two-bit strike
  record before applying any prior exclusions. Compare the
  full cumulative survivor array to the earlier NumPy census.
* Use the first four and last four primes for the undefined
  behavior checks. Compare each raw signed hit count with the
  [independent Python replay](gfn_family_four_sign_generators.py).
  On success run all 628 progression primes through 38 bits
  twice with opposite execution orders. Require equal per-prime
  counts and final masks in the two orders. Require lower
  total CPU and wall time with either implementation leading
  in both passes. Report times of the full screen and the
  part used to build the lists separately. Price the additional
  graph selection and input generation apart from per-prime work.
* One low-priority M4 thread. Preserve all deeper observations,
  use no GPU or cloud run. A decision about deeper screening
  needs multiword arithmetic and a suitable join for rare hits.

## Selected screen through 38 bits

The [native replay](gfn_family_four_sign_joint.cpp) took **5.162130
seconds per pass with direct powers and 1.969263 seconds using the
graph**, a 61.852% elapsed reduction on one M4 thread. The graph
won on both clocks for every progression prime in both passes.
These times include **all** matches and survivor updates on a
fixed inventory. They exclude one-time selection, setup of the
input files, finding primes and eighth roots, and checking outputs.

Both arms began with 5,188,092 sign positions on 2,594,046 raw
geometries. Each pass recorded 1,997,559 signed hits across
628 primes, including repeated removals. Exactly 1,678,739
distinct positions failed. All **3,509,353 survivors** agree
bit for bit with the [original census](gfn_family_four_sign_recount.py).
The [driver](gfn_family_four_sign_joint.py) got the same SHA-256
of the packed final mask in both orders.

~~~text
e8d0dc6f73b51ef0ff5265bbe25d28a6135c70eeaebaf0f205342defa00155db
~~~

The small undefined-behavior run gave 818,046 signed hits and
4,405,280 survivors. Its eight distinct hit counts also agreed
with the [Python checks on quadratic norms](gfn_family_four_sign_closure.md).
The two native arms use separate workspaces and a common join.
Before advancing to the next prime, compare the full raw hit
array including previously removed signs and the cumulative live
array. The driver checks the per-prime counts between orders.

### Measured seconds

Each lead group has 314 primes. Pass two reverses which arm
starts at every prime. The list time includes per-prime field
constants, both powered axes, batch inversion and keys. Total
adds the dense join over the selected raw edges and both mask
writes. It includes the list time.

| Pass | Leads | Direct lists | Shared lists | Direct total | Shared total |
| --- | --- | ---: | ---: | ---: | ---: |
| 1 | Direct | 1.684747 | .151040 | 2.619312 | .999647 |
| 1 | Shared | 1.699305 | .150644 | 2.639500 | 1.006462 |
| 2 | Direct | 1.613508 | .145707 | 2.523602 | .967113 |
| 2 | Shared | 1.632223 | .144706 | 2.541846 | .965303 |
| Total elapsed | Both | 6.629783 | .592096 | 10.324260 | 3.938526 |
| Total CPU | Both | 6.606084 | .590785 | 10.287823 | 3.923917 |

The powered lists alone improved 11.20×. Matching and writing the
arrays now consume **84.97%** of elapsed time. The two paths use
the same comparison loop. Its time can still vary with cache
state, preceding work and clock frequency. CPU and elapsed
speedups including the join were 2.622× and 2.621×.

The selected tag order groups by the stripped factor first and
then scale. In that order each direction must occupy one interval.
The driver verifies every tag rank in that interval against the
full edge list. The direct arm uses the original direction and a
common key per scale. The shared arm uses the stripped core, the
corresponding scale tag and the norm product discount. Each arm
gets one batch inversion. Both use the [same modular product](../eff-prime-search/quartet_pairs.h)
at small moduli.

### Setup and scope

Rebuilding the selection and native input from the verified
38-bit array took **4.416863 elapsed seconds**, including
compiling and testing the cut solver and solving ten cuts.
Both paths need the selected endpoints for this comparison.
If charged entirely to the shared path, that amount exceeds
the 3.192867 seconds saved on one pass. At the observed costs
two equivalent batches sharing a single setup would repay it.
Repeated timing passes on known data do not discover new
survivors. Computing the original array separately cost
26.22 elapsed seconds. The shallow screen already determined
the outcomes used to design this inventory.

The timing establishes arithmetic reuse on one-word moduli.
Actual late screening would need wider arithmetic, different
hit frequencies, a cost for choosing positions, and separately
tested retention and prime yield. The [window check](gfn_family_four_sign_cutwindow.md)
asks how a selection made two bits earlier survived the next
two known windows. The [larger starts](gfn_family_four_sign_heads.md)
price a different ladder schedule.

## Reproduction

Use the [one-thread environment](gfn_family_four_flags.md#reproduction)
and the adjacent eff-prime-search directory. The default regenerates
the original inventory. For the optional verified array, see
[preparation](gfn_family_four_sign_generators.md#reproduction).
The timed process with a cached inventory took 20.81 CPU / 21.43
wall seconds including both builds and validation, with a peak
of 507,101,184 resident bytes. Check both printed timing decisions
separately from the arithmetic assertions.

~~~sh
probe gfn_family_four_sign_joint.py
~~~

### Publication replay

Running the default command from the public project copy
rebuilt the entire input. Both orders passed both timing
criteria and reproduced the exact raw counts and final digest.
The per-pass elapsed times were 5.166756 seconds for direct
powers and 1.934564 seconds for shared powers, down 62.56%.
Selection and input construction including regenerating the
census took 29.393074 seconds. The entire comparison with
both builds, the controls and both passes of both methods
used 45.63 CPU / 46.11 wall seconds, peak resident 514,310,144
bytes. This is a repeat on the same machine with the same
code. The separate NumPy and direct norm checks supply the
independent arithmetic comparisons.
