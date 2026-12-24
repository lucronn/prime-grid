# Sustained field arithmetic and a seven-plane restart

## Protocol · December 23, 2026

The [two-step comparison](gfn_family_four_sign_resident.md)
used a fixed midpoint table and a dense known fraction.
The [matched scalar comparison](gfn_family_four_sign_match.md)
put the two families close enough that their order changed.
Keep its three signed inputs and the same three scalar
controls. Test longer runs including a forced in-memory
restart at the midpoint. Rebuild each step's rounding table
from its index. The range proof permits table reuse. This
run charges for refreshing the table.

* Start from $1/1000003$. Take the leading bits of
  0xb163e498f02d57ac from the left. Run 64 steps at
  64 words, 32 at 32,768 words and 12 at 2,097,152 words.
  Test all six inputs, two balanced trials at intermediate
  length and one per input at full length. Confirm with
  reversed visits. Use fixed inputs and bits in every run.
  Charge entry and exit, fresh draws, all squares, one
  snapshot and one cold state restore into fresh arrays.
  Report plan setup separately. Exclude input construction
  and comparison work. Use one low-priority M4 thread.
* Compare the packed integer path and a field path using
  one projection. Use plain transforms for weight zero.
  Specialize the scalar field path as before. Compare their
  final values by an exact ideal identity at every length.
  Require each saved state to decode exactly. Reject single
  damaged words in all seven planes on short tests. Check
  deliberately damaged final states. Verify 64-step results
  separately with integer powers, in optimized and undefined
  behavior sanitizer builds.
* Require a lower total CPU and elapsed time for the field
  implementation on every full-length input in both orders
  and on each pooled intermediate family. To count a family
  benefit separately, require both CPU and wall weighted
  field price ratios below $1540626/1522712$ at both timed
  lengths in both orders with the previous quotas. Include
  restart in this comparison and show the core sensitivity.
  A short CPU comparison supplies no change to the GPU price.

## Endpoint identity for arbitrary chain lengths

For $n$ coefficients put $j=n/4$, $J^n=-1$,
$W=J^j-J^{3j}$ and $S=\pm W$. Use the
[quadratic relation](gfn_family_four_sign_rotate.md#rotation-and-inverse)
$\Delta=A+BS=(x+yS)^8$ or the scalar $\Delta=4z^4$.
Let U and V be the products of the first five and last
six field primes. The packed code stores a representative
P of $\eta^k z_t$, where $\eta=1+S$ and $z_t$ is the
current value. The field path stores eleven images and
the parity of a representative Z of $UJ^{-1}\eta^k z_t$.
For a bit b both update the true value by
$z_{t+1}=3^b z_t^2$. A dense fraction makes both the
numerator and denominator grow exponentially in t.
Comparison can avoid generating them.

Form $E=JZ-UP$. It is enough to exhibit an integral w with

$$
(\Delta-J)w=E .
$$

This tests equality in the quotient because J, U and
the weight are units there. Put $R=A+2B$, $D=A^2-2B^2$
and $L=R/D$. Check both digit arrays against $R+2$.
If a witness exists, the error after the leading inverse
term is bounded by

$$
\|w-\Delta^{-1}E\|_\infty
\le (1+U)(R+2)\frac{L^2}{1-L}
=\frac{(1+U)(R+2)R^2}{D(D-R)}.
$$

For the quadratic grid write $r=x+y\sqrt2$ and
$v=|x-y\sqrt2|$. Then
$2R=(1+\sqrt2)r^8+(1-\sqrt2)v^8$.
Thus $R<(5/4)1087000^8$ and $D\ge833544587590^8$.
Substitution gives an error below **.374586**. The
[implementation](gfn_family_four_sign_restart.h) checks
the sharper strict half-unit inequality on each actual
radix, including the scalar controls. It rounds
$(A-BS)E/D$ to the nearest integer using GMP floor
division. Acceptance requires exact coefficientwise
equality after multiplying back. Only four current and
four previous witness coefficients are needed. A wrap
from the last column supplies the negacyclic predecessor.

At 64 words the [Python replay](gfn_family_four_sign_restart.py)
also computes $3^e 1000003^{-2^{64}}$ at the full 64-bit
word e modulo the ordinary norm. For a field endpoint
it multiplies the polynomial by J and the target by U.
It evaluates the digits by integer Horner steps at
$\Delta$ and cancels the weight. For the signed inputs
it checks both coordinates against the
[original quadratic generator](gfn_family_four_paired_power.py).
For scalar inputs it reduces directly modulo $\Delta^n+1$.
This separately checks the intended bit order. The
full-length comparison has shared transform code and
tests equivalence between the two walks.

## Saving just seven planes

Take the six fixed canonical images and the first
variable image as a check. A payload of 28 bytes per
coordinate is **56 MiB** at target length. All eleven
live images and one byte of parity would take 90 MiB.
The packed comparison also uses 28 bytes per digit,
with a 192-bit sign-magnitude record and the XOR of
its six 32-bit words. Both snapshots are in memory.
Their plans, candidate identities and step indices are
trusted.

For fixed prime q let $V_q=V/q$. From each stored
coordinate x compute $u_q=x/V_q\bmod q$ in $[0,q)$.
Define

$$
l=\left\lfloor 2^{-34}\sum_q u_q
\left\lfloor 2^{34}/q+1/2\right\rfloor +1/2\right\rfloor,
\qquad x'=\sum_q u_q V_q-lV .
$$

The rounding error in the sum is below
$\sum q/2^{35}<.191636$. A valid input has
$|x|/V<1/1024$, so the nearest integer recovers x
exactly. Compute the missing images by six-term
dot products modulo their primes. Since every cofactor
and V are odd, the low bit is the XOR of the low bits
of l and the six terms. This avoids constructing any
large integer in the field restore loop.

A change to the check word alone must fail. Reject
noncanonical fixed words. Even with a changed fixed
word at q, the decoded value has $|x'|<.7V$. If the
check passed, $x'-x$ would be divisible by $p_0V/q$,
where $p_0$ is the check prime. The driver verifies
$p_0/q>.7+1/1024$ for all six q. That forces equality,
contradicting a changed canonical word. This proves
single-word detection assuming a valid original snapshot.
Multiple damaged words, stale metadata, malformed input
before saving and faults in the decoder itself need other
checks. A second changed word can invalidate the guarantee.

Both paths restore into fresh arrays and commit only
after passing their checks. The harness compares every
restored digit or every field and parity bit with the
original before resuming from the restored copy. Each
new table uses a reproducible generator seeded by the
trial and step indices. These timings exercise table
refresh. The [limited-independence calculation](gfn_family_four_sign_refresh.md)
requires its own sampling law to claim its risk bound.

## Timing convention

The [C++ driver](gfn_family_four_sign_restart.cpp) times
the full packed path, including conversion at each step,
against the resident path including one field entry and
one exit in rotated form. Both pay to fill each new table,
save a snapshot and load it into new arrays at half length.
The totals omit plan preparation, initial fraction setup,
external verification, freeing old buffers and storage I/O.
The data are immediately available in process memory.

Within a group of four visits the field paths occupy
the middle two slots. Reversing visits swaps which
family comes first as well as the path order per input.
The field paths remain adjacent, so cache position
can still affect the comparison. Timings within a
length use sums over all visits to each case.

Use the [one-thread host environment](gfn_family_four_sign_host.md#reproduction).

~~~sh
probe gfn_family_four_sign_restart.py
probe gfn_family_four_sign_restart.py --reverse
~~~

## First run

Both builds passed 768 short steps, 12 independent
integer endpoint checks and 2,730 damaged snapshot
trials each. These include 2,688 altered saved field
words and 42 altered packed words. The optimized
run completed all 18 timed pairs. Every restored
state matched, every final identity passed and every
deliberate final error failed.

Each target cell below charges 12 mixed steps,
12 table generations, one midpoint restart and any
field entry and exit. Times are CPU seconds.

| Matched k | Signed packed | Signed field | Scalar packed | Scalar field |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 10.402983 | 4.492827 | 8.839247 | 4.448854 |
| 1 | 10.310989 | 4.446326 | 8.815208 | 4.416524 |
| 2 | 10.275399 | 4.470667 | 8.883182 | 4.489254 |

For all six target walks, the new method used 26.764452
CPU seconds versus 57.527008. Elapsed times were
26.778141 versus 57.561883. The savings were 53.475%
and 53.479%. Plan creation was outside these totals.
In the first build the small field recovery table was
initialized separately, outside both the timed work and
the reported plan time. Its construction was moved into
the plan timer for confirmation.

| Part of 72 target steps | Packed CPU s | Field CPU s |
| --- | ---: | ---: |
| Core | 57.040093 | 25.007475 |
| Field entry and exit | 0 | 1.349087 |
| New draws | .208742 | .209692 |
| Capture | .115669 | .014886 |
| Restore | .162504 | .183312 |

The field snapshot was cheaper to save and dearer to
restore. For the six field walks the combined cost of
capture and restore was .198198 CPU seconds, .741% of
their total. Retiring all draws would save at most
.784% of this same time. A real recovery interval
would usually span many more than six steps.

Use the previous [weight quotas](gfn_family_four_sign_match.md#step-prices)
to average the three individual signed / scalar field
ratios. Work multiplies that ratio by 1,522,712 / 1,540,626,
using hypothetical later retention and yield. Each row
pools the indicated length only.

| Words | Clock | Signed saving vs packed | Scalar saving vs packed | Family ratio | Core family ratio | Work |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 32,768 | CPU | 59.317% | 52.432% | 1.001545 | 1.001559 | .989899 |
| 32,768 | Elapsed | 59.319% | 52.689% | 1.001539 | 1.001561 | .989893 |
| 2,097,152 | CPU | 56.728% | 49.677% | 1.006634 | 1.007162 | .994929 |
| 2,097,152 | Elapsed | 56.763% | 49.642% | 1.006308 | 1.006854 | .994607 |

The initial run took 108.15 CPU / 108.83 elapsed
seconds including builds and checks. Peak RSS was
839,221,248 bytes.

## Confirmation in reverse order

The reversed run repeated the short checks in both
builds and completed all 18 timed pairs. The earlier
packed, resident and matched drivers separately repeated
their sanitizer checks with the updated common engine.

| Matched k | Signed packed | Signed field | Scalar packed | Scalar field |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 10.310378 | 4.478715 | 8.806856 | 4.440212 |
| 1 | 10.334898 | 4.466824 | 8.823721 | 4.425255 |
| 2 | 10.196303 | 4.481726 | 8.910517 | 4.442082 |

The target times above are CPU seconds. Field capture
and restore now totaled .015628 and .188069 seconds
respectively. Initial field plan construction including
the recovery constants took .107143 CPU seconds over
six walks versus .054861 for packed plans.

| Words | Clock | Signed saving vs packed | Scalar saving vs packed | Family ratio | Core family ratio | Work |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 32,768 | CPU | 59.172% | 50.088% | .967204 | .967700 | .955957 |
| 32,768 | Elapsed | 59.173% | 50.001% | .962794 | .963305 | .951599 |
| 2,097,152 | CPU | 56.464% | 49.861% | 1.009066 | 1.008632 | .997332 |
| 2,097,152 | Elapsed | 56.491% | 49.879% | 1.009081 | 1.008651 | .997348 |

The field method was faster on both clocks on all
twelve individual full-length comparisons and on each
pooled intermediate comparison. Across 144 target steps
per method, CPU time fell from 114.909681 to 53.499266
seconds (**53.442% saved, 2.148×**). Wall time fell from
114.976969 to 53.514612 seconds (**53.456% saved**).
One trial per case per order limits the precision.

The family price passed the preset allowance on both
clocks and both lengths. The slowest target premium,
.90808%, leaves only .26837% of an old job for added
costs. Even if all other charges were equal, the
[discrete yield test](gfn_family_four_sign_match.md#step-prices)
requires at least .997348 of the assumed deeper yield.
The earlier two-step benchmark failed at intermediate
length. This longer result supports testing continued
use of the signed family under the model. No throughput
or yield change has been measured on the
[GPU campaign](gfn_family_intervals.md).

The [two-change check](gfn_family_four_sign_integrity.md)
gives a counterexample to double-damage detection in
seven residue planes and a separate bounded alternative.
The campaign would also need the verified sample rows,
protected schedule and failure handling of the
[discovery protocol](gfn_discovery.md). All tested
inputs are arithmetic examples with unresolved primality.

The confirmation took 107.93 CPU / 108.68 wall seconds
and 839,286,784 bytes peak RSS including builds and checks.
