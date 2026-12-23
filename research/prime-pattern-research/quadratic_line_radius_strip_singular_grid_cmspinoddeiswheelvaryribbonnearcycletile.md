# Testing a common denominator for many coordinate classes

## Protocol · 2026-12-19

Verify the prime-researcher's [rotation proposal](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclerotate.md)
against the [eight-coefficient method](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclecompact.md).
Check the proposed 256-element tile of the odd
residues modulo 512. Independently enumerate the
orientations provided by products of the first
11 and the first 12 primes \(p=1\bmod3\), which
are in the physical wheel. Test complete coverage
of dyadic quotients and the height condition
\(d_0^2 L<2^{4b-1}\) at 130.25 spare bits.
Report the largest low quotient completely
covered by each menu, the failures on the next
quotient, the setup cost and the effect on
the phase width. Keep the ordering and first
representative deterministic when fibers overlap.

For a finite end-to-end control use the norm
\(4x^2+3y^2\), positive odd \(x\), signed
\(y=1\bmod4\). Transform both coordinates
through an odd denominator composed of split
wheel primes. Allow a negative transformed first
coordinate. Test integral recovery of the selected
orientation **without** scanning that menu at
each root. Include a repeated prime, imprimitive
points and multiple preimages. Compare exact
records and ordinary and primitive parities
before and after tiling, with the same physical
labels and true rounded shifts. Challenge ignoring
the scale in the constant, choosing a wrong sign
or neglecting canonical ownership. Reject any
missed point, extra point or surviving duplicate.
Use bounded deterministic panels and no production
primality jobs.

## Follow-up control

The first pass covered 256, 16,384 and 65,536 low
keys. For each menu, construct a table of first owners
indexed by the low odd key. Decode each index in its
mixed radix and multiply the corresponding numerators
in reverse order. Test that every retained product
sends its assigned input back to the signed source,
including the \(y\) residue. Use only low residues
for this check. Compare all these menus and the union
of all smaller denominators to lowering the supplied
precision by \(\lfloor\log_2 d_0\rfloor\). Use equal
or smaller guaranteed real interval width as the control.

## Disjoint assignment and measured coverage

For \(b=103811592,\ q=4b\) write \(s=130.25\).
The guarantee \(L\le2^{q-s}\) permits every positive
denominator with \(d_0^8<2^{517}\). Compute each
inverse image of the single signed source \(x_0=1\)
on a small dyadic quotient. Each rotation is a
permutation of the chart, so finding every odd
input at least once is sufficient. Store the first
orientation per input in mixed-radix enumeration
order, with the first factor least significant.
Keep precisely those inverses when checking an
actual root. No search over orientations per root
is necessary. The table fixes ownership before
any anchor or mask is chosen.

The [exact enumeration](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycletile.py) gave the
following results. The binary menu uses the eight
switches in the [rotation calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclerotate.md).
The other two use exponent \(-1,0,1\) independently
on each of the first 11 or 12 split primes beginning
at seven and ending at 97 or 103.

| Menu | \(d_0\) | Choices | Maximum fully covered bits | Odd classes | Missing at next bit |
| --- | ---: | ---: | ---: | ---: | ---: |
| Binary | 2,734,747,826,335,838,131 | 256 | 9 | 256 | 256 |
| Eleven | 194,963,444,966,161,417 | 177,147 | 15 | 16,384 | 20 |
| Twelve | 20,081,234,831,514,625,951 | 531,441 | 17 | 65,536 | 650 |

Failure at the next bit precludes full coverage
at every higher precision. In a second pass all
82,176 first owners returned to the original
signed point. The check recomposed the integral
numerators in reverse order, independently of
the stepwise modular divisions in the inverse
enumeration. The 12-prime denominator exceeds
\(2^{64}\) but satisfies the exact eighth-power
test. The forward table for this case needs
65,536 entries of 20 bits or 160 KiB if packed.
Setup can stream the orientations. The replay
instead used arrays of low coordinates to check
coverage and record multiplicities.

Restricting sources to \(1\bmod2^h\), with \(h\)
the fully covered bit count, gives \(2^{b-h}\)
sources. Before sign folding, the 12-prime result
therefore needs \(2^{103811575}\) reductions.
Every physical point has exactly one owner by
the low table and one high source by applying
its assigned rotation. As in the rotation proof,
scale the phase by \(d_0^2\) before truncating.
The same guarded 2,325 coefficients, 50,331,321
short additions and 16,777,216 tests per source
apply. Every surviving quartic and the exact
division and validation of all returned roots
are additional work.

## Comparing the same guaranteed interval

The spare after scaling is \(s'=s-2\log_2 d_0\).
The test can admit an arc of fraction \(2^{1-s'}\)
of the circle before rounding, with endpoint
discretization of at most one phase tick at
precision \(q\). These are geometric widths,
without a distribution assumption on the masks.

| Menu | Spare bits | Arc fraction | Log₂ sources | Log₂ direct sources at no larger width |
| --- | ---: | ---: | ---: | ---: |
| Binary | 7.75777 | .00924076 | 103,811,583 | 103,811,530 |
| Eleven | 15.37804 | .000046966 | 103,811,577 | 103,811,534 |
| Twelve | 2.00504 | .49825755 | 103,811,575 | 103,811,527 |

In the [rank-eight formula](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclecompact.md), lowering
\(b\) by \(j\) decreases the guaranteed spare by
\(2j\). Taking \(j=\lfloor\log_2 d_0\rfloor\)
therefore gives a direct test with at most the
same guaranteed width, and fewer sources in every
row. To retain the original spare instead requires
raising \(b\) by 62, 58 and 65 bits, respectively,
against gains of 8, 14 and 16 bits. Actual heights
and the distribution of exact survivors could
differ, so the table gives no timing ratio.

## A bound even for unions of menus

A prime-researcher derived the following stronger
comparison after the first enumeration. Let \(R(D)\)
count **all** distinct chart rotations with reduced
denominator at most the positive integer \(D\).
Then
\[
                  R(D)\le D/2\qquad(D\ge2).                 \tag{1}
\]
To see this, take the reduced numerator in the
Eisenstein integers. Its norm is the square of
the denominator. No inert or ramified factor
can remain in the denominator, since it would
divide the numerator as a rational integer.
At each split prime the numerator contains
the full even exponent on one side only.
Take the half exponents and choose the generator
\(\pi=x+y\sqrt{-3}\) of norm the denominator,
normalized to one modulo two in the maximal
order and to \(x>0\). This makes \(x,y\) integers
of opposite parity, \(3\nmid x\). The rotation
is \(\pm\pi/\bar\pi\), the sign fixed by the
chart. Thus each pair represents at most one
rotation. The identity uses \(x=1,y=0\).

There are at most \((2\sqrt D+2)/3\) choices of
\(x\), and for each, at most \(\sqrt{D/3}+1\)
integers \(y\) of the specified parity. Their
product is less than \(D/2\) for \(D\ge100\)
by dividing through by \(D\) and checking 100.
Below 100 the possible nonunit denominators
are \(7,13,19,31,37,43,49,61,67,73,79,91,97\).
Each adds two rotations except 91, which adds
four. Including the identity verifies (1) in
the remaining cases.

A source with any number of menus and denominator
cap \(D\) therefore reaches fewer than
\(2^j\) keys for \(j=\lfloor\log_2D\rfloor\)
and \(D\ge2\). A direct coarser source reaches
exactly \(2^j\) fine keys at guaranteed width
multiplier \(4^j\le D^2\). For \(D=1\) there is
equality. The comparison uses the worst allowed
width per source, even if the source also runs
narrower tests.

This extends to a heterogeneous full cover.
A source at \(b_i\) with cap \(D_i\) covers at
most the fraction \(R(D_i)2^{1-b_i}\) of odd
coordinates. Replace each fraction by its direct
capacity \(2^{1-b_i+\lfloor\log_2D_i\rfloor}\).
Their sum is at least one if the original scan
was complete. Sort largest first and allocate
disjoint low-bit residue classes greedily. At
each step the unfilled fraction is a multiple
of the next capacity, so a subset fills the
whole space. This works as long as the resulting
coarse precisions are admissible, as they are
here. Permitting reflection doubles the capacities
on both sides. One may choose representatives
\(x=1\bmod4\) for \(\{x,-x\}\), accept either real
sign and undo the reflection after inversion.
This argument compares full scans. It does not
predict performance on a restricted set of keys
selected using additional information.

## Reproduction and controls

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycletile.py
~~~

For labels \(7\bmod24\) below 20,000 with the
required low residue and coprimality, the three
small menus used denominators \(7,91,637\).
Across these panels all 254 positive records
were recovered exactly once. There were 114
negative transformed first coordinates, 15
imprimitive records and 51 label and menu pairs
with several records. Ignoring ownership would
have admitted 297 duplicate visits.

For \(k=384,512,\ d=k-4,\ b=\lfloor(2d-1)/3\rfloor\)
use wheel 273, split multiplier \(7^2\cdot13\),
mask primes 67 and 71, unit numerators, divisor
64 and seed \(106k+273\). Four scaled probes
matched sixteen ordinary probes on all records
and both parity words. Sixteen scaled mask
visits reached two quartics. The two planted
records included one gcd rejection. Both a
missing scale and a wrong sign changed the
required equation on each hit. The smallest
measured remaining slacks were nine and 22 bits.

The initial and expanded replays took .59 and
.63 M4 CPU seconds, .75 and .77 wall seconds,
with peaks of 99,778,560 and 102,449,152 bytes.
No large labels were materialized. The tests
establish exact assignment and small-instance
recovery. The counts and interval comparison
give no projected reduction in discovery time.
