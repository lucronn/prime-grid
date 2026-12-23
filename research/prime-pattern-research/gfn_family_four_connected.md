# Can the shared fourth-power search use the staged square and a cold restart?

## Protocol before running the new radices · December 23, 2026

Use the [40-bit census](gfn_family_four_even_census.md) for
P = C^N + 1 with C = 4z⁴ and N = 2²¹. The [shared graph](gfn_family_four_mark.md)
would need 31,635 fewer primary tests at the stressed width price.
The arithmetic premium there is a proxy from a different fourth
power. A measured improvement requires an actual execution path
through carry, restoration and independent comparison. A failed
arithmetic check blocks any price credit.

* Take the first, middle and last z of each v₂(z) = 0 through 6
  in the public 40-bit list. Regenerate the scaled tables, the
  unscaled reference, the proof components and the exact binary
  schedule prefix. Verify a full 2²⁰-bit span after the leading
  bit by integer bounds and directed MPFR, including the total
  length and exact number of trailing plain steps. Include every
  odd prime side in the [proof](gfn_family_four_twist.md#proof-and-pricing).
  Keep the distinct five and six fields, the field-product and
  radix guards, the sign of the wrap and the parity plane.
* Also construct an eligible known composite for a future timing
  control. In lexicographic order of the [two axes](gfn_family_four_even.py)
  take the first odd z = xy in range with primitive odd part
  struck by q = 167,772,161 on the already public 32-bit cut.
  Require q to disprove the full Euler sign and to be outside
  the transform fields. Verify its status independently and
  reproduce a binary proof schedule from this actual z.
* Exercise the emitted host checkpoint with the smallest z per
  valuation and both global ends, plus the known composite.
  Check every allowed draw on both transitions at the nearest
  digit and its two neighbors, plus six edge digits. A draw is
  8j+4, so the exact ties must occur precisely at v₂(C) ≥ 14.
  Require all malformed checkpoints, state words, parity bytes
  and draws in the existing harness to be rejected.
* Run two full connected squares on the largest z, the first
  z with v₂(z) = 6 and the public composite. Use the actual
  [signed staged transform](gfn_fourth_port.py), independent
  ordinary long division of 1/65521, 3/65521² and 9/65521⁴
  with the S/C relation, new draws, cold recovery before both
  squares and after the last. Check a changed independent digit
  and a last parity corruption. Require every compact digit,
  parity and wide word to pass its corresponding full check.
  Check the device checkpoint compilation and the CUDA host
  launch sequence for the same three cases. Use each radix's
  own proof prefix for the launch recording. Separately verify
  two mixed intervals and a plain interval on the 32-digit
  ordinary arithmetic against GMP for the timing control.
* Use a single low-priority host thread. Leave the later reserved
  data sealed and skip device allocation in this test. This
  verifies a host replay and schedule, with no runtime or yield
  credit. A future hardware comparison must match the incumbent
  and account for screening, main arithmetic, restarts and proof.

### Follow-up before searching for a balanced timing control

The [older comparison](LEDGER.md#2026-12-22--paired-timing-audit-and-matched-screening-allowances)
had 49 fewer triplings in the scored mixed interval than the
d = 484 control. This can make the challenger look faster.
Search only the already-excluded pairs for q = 167,772,161 in
the public 32-bit pass. Take the first in increasing x then y,
allowing all valuations, that first wraps on step 28 and has
exactly the incumbent's number of triplings **and** final
multiplier in both consecutive 1,584-step intervals. This
matches resident calls and standalone exits separately.
Stop after 100,000 distinct eligible strikes if unsuccessful.
Check the control with directed arithmetic, its full 2²⁰-bit
span and a separate full-length host replay as above. Inspect
the first composite's counts too. Selection uses no timing
information. A schedule with identical counts still has different
positions and requires a common-script comparison for timing.

## Connected result

Four full-size CPU replays of the [staged transform](gfn_fourth_port.py)
passed both consecutive squares and all three cold restorations.
They exercised **184,549,376 output field words** across eight
squares, with the five rotated and six ordinary transform fields
at the actual 2,097,152 digits per plane. This checks the
mathematical states and the standalone carry. GPU execution of
the cooperative kernel and its elapsed time remain open.

| Input z | Role | Decimal digits of P | v₂(C) | First redraw parity changes | Second redraw |
| ---: | --- | ---: | ---: | ---: | ---: |
| 589,504,501,903 | First odd composite control | 100,000,614 | 2 | 1,048,310 | 697,998 |
| 589,459,640,000 | First live at maximum valuation | 100,000,337 | 26 | 1,049,410 | 697,038 |
| 640,079,089,663 | Largest live z | 100,300,478 | 2 | 1,047,839 | 698,276 |
| 596,303,557,241 | Matched composite control | 100,042,392 | 2 | 1,047,575 | 697,385 |

For a compact image Y and independent ordinary image X the
check is CY = SX modulo P. S is the product of the five variable
primes. All eleven transform primes exceed both axes, so none
can divide C. Also v₂(q−1) ranges from 19 to 21 over the eleven
primes. If q divided P then C would have order 2²², impossible.
This proves the required invertibility throughout these axes.
The bound 2(2S+1) < C holds even at the geometric lower endpoint.
The [comparison](gfn_discovery_rotated_compare.h) recovers
the integer carry at each digit and checks the negative wrap.

Each replay formed the scaled initial image of 1/t by long
division, t = 65,521. After squaring with multipliers 3 and 1
the independent ordinary targets were 3/t² and 9/t⁴. The check
recomputed their digits directly using a separate small
remainder for long division. Every cold restore followed a
wipe of both destination arrays. All 25,165,824 restored parity
values agreed with the original, as did the compact residues
modulo their field primes. A last parity flip was detected
on each of the twelve restores. Adding one at digit 1 across
all twelve ordinary fields failed each of eight independent
comparisons. These are test states at the real transform size.
The two live z cases have no new primality evidence.

### Rounding at all seven valuations

The earlier test fixture required C divisible by 65,536.
For a draw u = 8j+4 and edge e in {0, 65536}, the transition
is at C(e−u)/65536. Since v₂(e−u) = 2, it is integral precisely
when v₂(C) ≥ 14. The [checkpoint test](gfn_discovery_rotated_checkpoint.cpp)
now checks the floor and its two neighbors for both signs,
including negative nonintegral thresholds. It verifies that
the carry increases by one across each bracket.

For each of the seven valuation minima, the largest z and both
composites, 49,152 bracket digits and six edge digits passed.
Across these ten inputs, **491,580 digits passed and 2,950
fault checks rejected the altered data**. The test also compiles
the four checkpoint kernels for sm_75 for each dense input and
checks field, parity and alarm operations. The four PTX instruction
counts were 431, 459, 665 and 726. Those are static counts.

## A balanced control for the next timing

The first new composite control (805,003 × 732,301) has 778
and 783 triplings in the first two 1,584-step blocks after 28
warm-up steps. Its second exit also has the wrong scalar for
a matched comparison. A second pair, **805,003 × 740,747**,
matches both incumbent counts, 800 and 812, and both exits
are ordinary squarings. The first wrap occurs at step 28.
All counts use the actual exponent required by the order proof.

Both controls are known composite because q = 167,772,161
divides P. In both cases 3^((P−1)/2) modulo q is 165,175,535,
different from q−1. Direct powers modulo q and the decomposed
form reproduce the strike. The matched input is the 173rd
distinct eligible strike in increasing axis order. A second
check used direct powers for the earlier pairs, factored z
individually, tested the gcd of the odd factor multiplicities
and enclosed the first 3,197 bits using 3,600-bit Arb logarithms.
It reached the same match. The matching counts leave 790 and
818 individual multiplier positions different in these blocks.

The matched control's odd factors are 7, 29, 41, 43, 89, 97
and 193. Write C = 2^s w⁴, with w odd. For each odd prime r
of w let W contain its least power at least 2³⁷. Use every
such factor. The proof exponent then has the decomposition

    C^N/(2W) = (w^(4N)/W) × 2^(sN−1).

The parenthesized integer is odd. The exact length after
the leading bit is 332,333,359, including 4,194,303 trailing
plain squarings. SHA-256 of the first 1,048,577 ASCII bits is
`6d2a3dddff779ed294fc8f2f1af095058a48ddafa7d69bfed9468c6a2d7bb7e1`.

### Independent schedules and launches

For all 21 live fixtures and both controls, integer bounds
on w^(4N) and directed MPFR powers of C agree on the total
length and the leading bit plus the next 1,048,576 bits. The
integer route rounds outward on each of 23 squarings while
tracking discarded binary shifts. Both routes include W.
The first modulus crossing varies between steps 27 and 28.
Use each input's actual prefix for initialization.

For both composites the independent twelve-field ordinary
calculation ran 4,733 transitions at length 32 per case. It
included two actual mixed intervals and a separate 1,537-step
plain fork. All four comparisons per case agreed with direct
GMP powers. All 8,192 extreme coefficients per case passed.

The four linked host launch traces each recorded 662 calls
and 2,098,476 launches, using that input's own first complete
span. The recorder checked the scalar order, buffer owners,
dispatch and malformed final multiplier. This used SDK stubs.
The eight actual full-size CPU squares above are separate from
the 8,393,904 recorded launch requests.

## Cost and next decision

The [independent price crossing](gfn_family_four_step_margin.md)
allows at most 0.9667783% extra time on every charged arithmetic
step to save 1% at nominal yield and the width screen ratio.
At 0.90% overhead, a 0.063738% loss in prime yield would already
spend the remaining margin. A matched device trial needs the
current B kernel, the balanced fourth-power control, both
phases and clocks, separate verified endpoints for the two
moduli and a common-script comparison. The 82-seed shared
screen also needs actual device throughput. Keep the current
93,490.705158 conditional T4-year reference.

Run the [driver](gfn_family_four_connected.py) in the
[offline environment](prime_thirteen_survival.md#reproduction)
with the [pinned 40-bit live file](gfn_family_four_even_census.md#replay).
The default covers the original protocol. The balanced follow-up
has its own invocation.

~~~sh
run13 gfn_family_four_connected.py "$live"
run13 gfn_family_four_connected.py "$live" --stage balanced
~~~

On one low-priority Apple M4 thread the separate prefix, control,
endpoints, boundaries and balanced invocations took 2.17, 14.86,
27.76, 10.57 and 15.53 CPU seconds. Peak resident size was
325,287,936 bytes. Regression checks on the prior d = 484
exchange, the original trial's ordinary chain and 23,068,672
dense field coefficients used 8.04 CPU seconds. Arithmetic
diagnostics and the extra control check used about three more.
No GPU, Colab, reserved outcomes or full primality runs.
