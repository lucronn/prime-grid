# Larger wheels inside the dyadic circle

## Protocol · 2026-12-19

Fix a 23-shift [dyadic circle](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md)
with the odd part of each primorial through
\(2^{19},2^{20}\), respectively. Use the smallest
odd \(\ell\ge w+457\) where \(w\) is its bit length,
\(d=k-\ell,\ K=2^{k+\ell-w-8}\). Check the size of
the primorial and the wheel ratio with directed
rounding. Compare the two endpoints with a second
sieve formula, and reproduce the old 1129 values.
No construction of the full physical label.

Evaluate the [seven-term floor](prime_cube_trim.md)
for the full 23-bit grid and for a fixed seven-eighths
mask. Use actual dimension-23 circuit caps. Test the
48-bit and [46-bit](quadratic_line_radius_strip_singular_cancel_projection.md)
answers on the same draw. Use only one proof and one
independent replay. For the 46-bit case give priority
to singletons and bound every pair whose sum has norm
one. Use a single differing coordinate with Parseval
and the small density of the two prime indicators.
Debit false marks, rounding, capped sampling, distance
and .002002 execution as before. Require .5 at zero
prior exclusions. Seek the smallest wheel on a prime
prefix, first with all tags, then with seven eighths
if applicable below the larger endpoint. Price the
prefix tradeoff with certified probability bounds,
including a block cut at multiples of \(2^{15}\).
Check any apparent crossing against adjacent estimates.
Do not infer global optimality from a finite grid.

For the code exercise every one- and two-slot toy
combination at three and five bits, including the
cubic triples and the missing last circle tag. Test
boundary cases at 23 bits with the physical modulus.
Use direct and reconstructed norms on small circles
with a nontrivial wheel in the base, checking the
rounded remainders and clipping, both mark versions
and at least one wrong residue control. Count precise
proof work and input lengths. Require an actual
acquisition price before treating a threshold as a
working search. No production tests.

### Extra controls after the first run

Check both 48-bit crossover choices separately from
the compressed one. Test an independent signed
trace-three recurrence on exactly the same labels
as the primary, keeping the optional unit residue
two modulo five. Use \(S_i=-(-1)^i V_i\) for trace
three and initialize at \(3,-7\). Require the
opposite residue at the terminal index in every
case, including composites. In the small panel
\(c<3D\) use the single sufficient distance cutoff
four throughout. Correct the mixed path price by
removing the two conversion operations counted
inadvertently on the trace-three primary in the
first replay. Check the signed path against the
trace-four verdict and direct trial division.

## Full and reduced grids

The same 23 independent rounded shifts now cover
8,388,608 distinct candidates. The [wheel argument](prime_cube_wheel.md)
adjusts the dyadic step to keep \(mK/X\) between
\(1/256\) and \(1/128\). It gives separate
degree-five lower bounds of .5116 and .5218 for
the full grid at the two larger cutoffs. The
[proof and interval audit](prime_cube_certificate.md)
includes setup operations, storage, proof
distance and the optional change at five.

For a tighter bound use the [seven-coordinate
estimate](prime_cube_seven.md) and [joint sieve](prime_cube_joint.md).
The sieve proof uses only primes outside the
wheel. Enlarge the excluded prefix and use the
new \(m/\varphi(m)\) in its main term. Every
remaining prime exceeds 1129, the logarithm ratio
and error exponents still hold, and within-group
differences are still \(<24Y\). Use the same
[circuit calculation](prime_cube_trim.md) in
dimension 23. In particular this charges the
dependent exceptional terms anew.

For the rate, start at \(2^{80}\) and multiply by
\(q/(q-1)\) successively, rounding down each time.
The ratio is underestimated by a relative amount
at most \(j/2^{80}\) after \(j\) primes, since
each step loses less than one unit on a scale
at least \(2^{80}\). Use the lower ratio divided by
\(H\cdot.69314718055994530942\) for \(p_-\) and
multiply it by \(1+10^{-12}\) for \(p_+\). This
also covers the logarithm rounding through all
82,025 primes. A second implementation bounds
the reciprocal in blocks of 512 primes and
verifies overlap and the upper inequality. The
bit length of the odd product is exact from the
two directed 80-bit mantissas at every prefix.

At last retained prime \(q\), charge
\[
 n\left(\frac{p_+ H}{q(H-258)}+2^{-127}\right)
\]
for ordinary extra marks. This deliberately uses
all integers above \(q\) for the reciprocal-square
tail. The 46-bit group of order \(Q=2^{23}+1\)
has \(Q/3\) disjoint cubic triples, each yielding
three ambiguous pairs. Removing one tag loses two
such pairs. Prefer a singleton and charge all
\(Q-2\) remaining pairs, even when one of the two
tags lies outside the final mask. On a differing
coordinate use the frozen-shift comparison in
the wheel argument. The two-coordinate uniform
box gives \((1+2^{-25})p_+^2\) and both marginal
mean squares are \(\le(1+2^{-25})p_+\) on the
intervals of lengths \(K,K+Y\). Thus the total
charge is at most
\[
   (Q-2)(1+2^{-25})(p_+^2+2p_+2^{-42}).
\]
A common coupling for denominator distinctness
suffices before evaluating either loss. The 48-bit
alternative has no ambiguity charge. A successful
one- or two-mark support requires one proof and
one independent replay. At larger support, a
failed field inversion, invalid position or failed
proof gives no credit. Check the Artin–Schreier
image before accepting any decoded answer.

### Numerical lower bounds

All figures here use the full moment and loss
calculation, with zero prior exclusions. Subtract
\(nw_0/K\) when excluding \(w_0\) known values.

| Sieve through | Odd bits | Mean \(2^{23}p_-\) | Primitive 48 | Ordinary 48 | Ordinary 46 | Seven eighths ordinary 46 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1,129 | 1,590 | .45892067 | .35456676 | .35416027 | .35416025 | .32035328 |
| 524,288 | 755,489 | .85465149 | .51677926 | .51677763 | .51677754 | .48429658 |
| 1,048,576 | 1,510,927 | .89957151 | .52819029 | .52818943 | .52818934 | .49713028 |

For fixed \(n=2^{23}\) or \(7\cdot2^{20}\),
the floor increases as the wheel grows. Set
\(x=np_-\). The [rational check](prime_cube_compact.py)
writes the derivative as positive coefficients
minus cost coefficients. For the ten intervals
from zero through .905, of width at most .1,
use the left endpoint in the positive terms and
the right endpoint in all costs, pricing the
ordinary tail with \(q=1129\). Each difference
exceeds .1. Increasing \(q\) reduces that charge
at fixed \(x\). Smaller wheels than 1129 already
fail the marginal test. The adjacent certified
crossings of this bound on the full grid are

| Marker and bits | Previous prime | Previous floor | First passing prime | Passing floor |
| --- | ---: | ---: | ---: | ---: |
| Primitive 48 | 213,173 | .499999658587 | 213,181 | .500000805194 |
| Ordinary 48 | 213,203 | .499999363244 | 213,209 | .500000509776 |
| Ordinary 46 | 213,203 | .499999287653 | 213,209 | .500000434184 |

At 213,209 the odd wheel has **306,913 bits**.
The shift integer \(u_e/S\) fits in 309,288 bits
instead of the 1,513,302-bit upper budget at the
larger endpoint. This costs more precision than
the original 4,068-bit budget. Among fixed tag
prefixes in blocks of 32,768, the first passing
ordinary 46-bit widths at the two larger wheels
are 7,831,552 and **7,438,336**. Their floors
exceed .5004766722 and .5003951170. The preceding
blocks yield .4994512372 and .4993151814. The
replay checks the grid of blocks, skipping only
\(np_+\le.5\) where the first moment with the
execution loss precludes passing. The last cut
retains the first 227 of 256 high bytes. The
seven-eighths mask falls short even at the
larger wheel, including with primitive marks.

### A lower linear-operation count for verification

Use the fixed residue \(N=2\bmod5\) and ones on
the remaining odd primes. The [two-discriminant
plan](prime_cube_certificate.md) uses trace three and
a separate trace-four verification. An alternate
pair of implementations can both use trace three.
Put \(V_0=2,V_1=3,V_{i+1}=3V_i-V_{i-1}\) and
\(S_i=-(-1)^iV_i\). The signed replay starts at
\((3,-7)\) and uses
\[
 S_{2i}=2-S_i^2,\qquad S_{2i+1}=(S_i+S_{i+1})^2+2.
\]
This follows from
\(V_{2i+1}=(V_{i+1}-V_i)^2+2\). At every prefix
bit update the odd neighbor and one even neighbor.
The terminal doublings use \(2-s^2\). Their
output is the negative of the primary for all
inputs. Each path uses \(2b+z\) squares and
\(3b+z\) linear operations at \(b=H-d-1,z=d-2\).
This removes the inverse-of-five initialization
and the prefix multiplication by five from the
[scaled replay](quadratic_line_radius_strip_singular_grid_cmspinordinaryproof.md).
The proof must still be reproduced independently
on the original integer.

At the \(2^{20}\) wheel, both paths together cost
999,601,186 squares and 1,334,816,762 linear
operations. At the historical rates that is
1,857.570–2,228.354 modeled T4-hours rounded
outwards. With 75 days reserve and two setup hours
on a 365-day year the read has **17,026,728–
18,361,545 seconds**, including all generation,
memory, validation and retries. The 48- and
46-bit masks share the same proof price. The
mixed-discriminant alternative leaves at least
16,859,121 seconds, the two trace-four paths
16,691,513. The 23-bit accepted description is
166,101,339 bits at both larger endpoints. The
smallest passing ordinary wheel with a signed
and an unsigned trace-three path leaves at least
17,047,654 seconds. No timing of the required
physical coefficient has been obtained.

### Replay

~~~sh
uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_cube_compact.py
~~~

The two toy circles gave 28 and 496 tested
pairs with seven and 31 ambiguities, respectively.
The 55 physical boundary pairs included seven
ambiguities. In each panel one pair summed to
the omitted tag. The wheel and triangular checks
covered 864 visits and 216 words. Reversing
the offset sign changed 104 ordinary words.
The stricter toy distance cut gives 1,086 changed
class labels with 223 primes. Both trace-three
paths and the direct trace-four path matched
trial division there. In the original class all
246 tested primes failed trace three. The initial
wider distance panel had 1,088 changed labels,
224 primes and 249 original-class prime failures.
These panels test identities and proof eligibility.
The probability calculations use the physical
progression estimates.
