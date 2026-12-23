# What the shorter field period costs at a nearby height

## Protocol · 2026-12-19

Test whether the alternate odd length \(n=332981293\)
from the [cubic weight calculation](quadratic_line_radius_strip_singular_grid_cmcubic.md)
can use the same 26 questions and proof as the
[TF39 population](quadratic_line_radius_strip_singular_grid_cmdeep.md).
Verify size, supply, selection at five, local root
geometry, the finite omission charges, both false-count
conventions and 5% prime-moment tolerance. Carry the
same .002 total error. Compare the original conservative
pair envelope with a separate version normalized to
the new minimum digit size. Reproduce the original
floors first. Require both alternate floors above one half.
Price deterministic proof and independent replay with
a fixed square cost, a linear size correction and a
doubling stress case. Include the physical sieve and
75 reserve days. Separate the cost of weight preparation
from the full answer and test the much larger support
bound at this length. No large powers, sieve or GPU.

### Pricing the cyclic address

Include the preparation of the log-coordinate bits
used by the new state. The low zero prefix of \(w-1\)
should make the group coordinate linear in its sparse
multiplier, using a universal constant \((\log(5)/4)^{-1}\)
to at most \(W+8\) bits. Try a product tree for the
odd-denominator series at \(2/3\). Verify the constant
at small precisions by direct doubling, compare sparse
shifts including negative ones, and record a single
setup and 26 independent conversions at the full
multiplier width. Keep the large zero padding implicit
and use no full candidate or group array.

## Supply and signed sieve geometry

At the alternate length use
\[
 K=166490646,\quad H=2K+3=332981295,\quad
 W=1180672,\quad d=K-W=165309974.
\]
For a uniform \(0\le v<2^{1180597}\) take
\[
 b=27+90v,\qquad x_j=1+2^{d-1}(b+j2^{W-a}),\qquad
 N_j=2^H-x_j^2 .
\]
These are the same **formulas** at the new height.
Both lengths are 13 modulo 24. In particular
\(w=x_0=0\bmod5,\ 2^H=3\bmod5\), and the stride
has the same residue at five. Retain \(x_j=0,\pm1\bmod5\)
as before. For \(a=22,21,20\) the interval
\(|j|\le\lfloor 2^{a+1}\sqrt8\rfloor\) gives
28,471,879, 14,235,939 and 7,117,969 admitted slots.
The [same endpoint bounds](quadratic_line_radius_strip_singular_grid_cmfinite.md)
apply since \(w<2^{K-60}\). The labels have between
**100,237,351 and 100,237,358 decimal digits** from
\(2^{H-25}<N_j<2^H\). Disjoint starts at each lag
follow from their range being smaller than the stride
and the sign normalization \(x_j=1\bmod4\).

At a gap of \(g\) between lag and split count, divide
the difference of the two local forbidden roots by
the bin stride \(2^{K-g-1}\). Its square is
\(4\cdot2^H/2^{2K-2g-2}=2^{2g+7}\). Thus every
translation-averaged local collision and the admitted
bin shapes are identical. The slope in \(v\) is
invertible at every active prime and the start length
is the same. The finite endpoint errors in the
[distinguished-position proof](quadratic_line_radius_strip_singular_grid_cmdeep.md)
have the same bounds. Keep the first group unsieved,
the second at TF36, and the final four at TF39,
using the same capacity and priorities. Use the
upper omission debits \(0,.000000073,.008604727,
.004302362,.002151178,.002151178\). Only the one
reached terminal bin incurs a physical sieve.
The distance criterion has \(d>2W+7\). The fixed
trace-three proof and independent replay apply
because the retained labels are nonresidues at five.

## Conditional success

Use fresh independent starts for the lags
\(22,22,22,21,20,20\). Write \(T\) for the slot count
and \(Z\) for the genuine prime count. Assume
\[
 \mathbb E Z\ge .95\,T\,3.6999/(H\log2),\qquad
 \mathbb E Z(Z-1)\le
 1.05 A_+^2(T^2+3T/.0665848^2)(1+3\cdot10^{-12}).
\]
The conservative version keeps \(A_+=3.7003/(99999999\log10)\).
The size-adjusted version uses \(A_+=3.7003/((H-25)\log2)\)
and is a stronger pair hypothesis. Charge composite ordinary
marks at most .04 per group or .04 times \(T/21090281\)
in expectation. Use the [parity-flip debit](quadratic_line_radius_strip_singular_grid_cmdebris.md)
and .002 once for all acquisition errors. The following
floors are rounded down.

| Length and pair model | Fixed | Scaled |
| --- | ---: | ---: |
| 332192845, original | .54716915 | .55609595 |
| 332981293, conservative | .54498604 | .55397395 |
| 332981293, size-adjusted | .54687869 | .55580436 |

The two alternate rows require the moment and false-mark
hypotheses on these new populations. The change in period
was selected using only the integer lengths. No production
labels were used to select it or estimate the frequency.

## Preparing the group exponent at full multiplier width

For every root and child use the appropriate
\(b_j=b+j2^{W-a}\). Let \(2^e\) be the group order.
At \(e=K+2\) the residue on the signed root has
stride \(2^{K+3}\), already longer than the full
interval. Thus every needed address can be supplied
through \(e\le K+2\). In the two-adic logarithm,
\(\log x_j=b_j2^{d-1}\bmod 2^{2d-3}\) by the
higher terms in the series. Since \(e\le2d-4\),
\[
 r=2\log_5(x_j)=2^{d-2} b_j C\bmod 2^e,\qquad
               C=(\log(5)/4)^{-1}.
\]
Only \(e-d+2\le W+4\) bits of the product are used.
The [GMP calculation](quadratic_line_radius_strip_singular_grid_cmcoordinate.c)
keeps \(P=W+8=1180680\) bits. It uses
\[
    \frac{\log5}{4}
       =\frac13\sum_{j=0}^{P/2-1}\frac{(4/9)^j}{2j+1}
                                                  \pmod{2^P}
\]
by expanding the log of \((1+2/3)/(1-2/3)\).
All denominators are odd. For a segment \([a,b)\)
keep the odd product, the power \(9^{b-a}\) and
the numerator over \(9^{b-a-1}\) times that odd
product, starting the ratio powers at zero. Joining
segments with the right one weighted by the ratio
to the length of the left gives a balanced product tree.

At \(m=4,8,\ldots,512\) successive doubling checks
use \((5^{2^m}-1)/2^{m+2}=\log(5)/4\bmod2^m\)
by the exponential series. All eight agreed.
The low 32 bits of \(C\) are hexadecimal 762c525f.
A separate direct rational sum and 140 small signed
shifts agreed with the squared group labels. Omitting
the square failed all 140. The full-width setup took
.394117 M4 CPU seconds. Twenty-six products on seeded
start multipliers took .072057 more. The exact modular
fraction check passed on all 26. These timings exclude
the checks and generating the operands. Budget one
second for this arithmetic in the following projections,
drawing fresh starts in a real search.

## Price and remaining work

Use .789130 serialized M4 days for the sieve, one
additional second above, and 75 reserve days. Each of
the two proof paths uses at most \(H+7W+13\) square
equivalents and \(H+19W+38\) linear operations.
Start from 6.6899224 ms and 0–1 ms respectively.
Apply the same timing multiplier to both operations.

| Duration multiplier | Proof pair in T4-days | Available T4-days per answer |
| --- | ---: | ---: |
| 1 | 52.8451–61.0723 | 8.77456–9.09099 |
| \(332981295/332192847\) | 52.9706–61.2173 | 8.76898–9.08617 |
| 2 | 105.6902–122.1446 | 6.42562–7.05849 |

These are price sensitivities. The new length has no
measured full-size proof throughput. At lag 22 the
[cubic cache](quadratic_line_radius_strip_singular_grid_cmcubic.md)
requires 14,026,837,094 bytes before work buffers.
At 320 GB/s, 1,181,043 six-array passes cost
.010668 T4-days. Allow four more packed-array reads
to enter the suffix. Reading four full outputs per
band adds 1.002573 days, for **1.013241 T4-days**
combined at peak bandwidth. With the slower linear
scaling price this would leave about **7.7557 T4-days**
for all other work per answer. The traffic calculation
excludes extra transactions, kernel overhead, memory
competition and computing the inner spectral data.

In fact both tallies in the [scalar support proof](quadratic_line_radius_strip_singular_grid_cmstride.md)
apply at the alternate height. The new \(n=1\bmod6\),
\(2n+1=665962587\) is still odd and below \(2^{30}\),
and \(h+1-(d-1)\) still exceeds the free width by
at least 52 bits. For the sharper exceptional fraction
one must check the new character count against the
binomial bound. A direct substitution still gives
less than \((63/64)2^{-4040}\) for that charge.
Thus for each expansion the same \(2^{139263}\)
threshold and \(2^{-4039}\) exceptional bound hold.
The cache handles the outer weights of a different
grouping. Constructing and summing its weighted inner
coefficients at this price is open.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 cc -std=c11 -O2 -Wall -Wextra -I/opt/homebrew/opt/gmp/include quadratic_line_radius_strip_singular_grid_cmcoordinate.c -L/opt/homebrew/opt/gmp/lib -lgmp -o /tmp/prime_cmcoordinate_20261219
rtk proxy /usr/bin/time -l nice -n 19 /tmp/prime_cmcoordinate_20261219
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmlength.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmlength.py)
uses 40-decimal arithmetic and integer endpoint checks.
The build used .10 M4 CPU seconds, execution .65
including checks, and the first two probability runs
.07 and .04. No full candidate powers, production
sieve, GPU, cloud or model fitting.

A final check of the updated character bound used
.05 CPU seconds. A separate forward probability
calculation reproduced all four new floors and the
price ranges. An independent log series gave inverse
low 64 bits 91850f13762c525f in hexadecimal and 225
further signed-square checks passed across three
widths. Cost of that review 1.04 CPU seconds. Including
compilation and checks, total **1.95 M4 CPU seconds**,
2.13 summed wall, peak RSS 49,463,296 bytes.
