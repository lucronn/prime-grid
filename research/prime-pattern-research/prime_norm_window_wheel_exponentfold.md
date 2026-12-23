# Shorter squares by changing the exponent

## Protocol · December 20, 2026

The [single-exponent census](prime_norm_window_wheel_narrowfold.md)
lacks enough eligible multipliers at 8M under its worst-case
cap. Keep \(N=2^{2r}+u2^r+1,\ u=3+6i\) but vary
\(166096404\le r<166096404+2^{22}\). Try 6.375M words
with \(n=51\cdot2^{16}\), and a narrower control at
6.3125M with \(n=101\cdot2^{15}\), where \(2n\) is the
full length. The 6.375M packed surface at 128 bits per
position is slightly smaller than the 9M historical
Mersenne reference at 92 bits. This is a size comparison.
Test whether enough real slots exist before any timing
work on these kernels.

1. Keep two split primes below \(2^{64}\) for each
   multiplier. Generate 24 certified primes per length,
   also supporting the 8.25M and 10M controls. Require
   exact root orders, the corrected parity cap with
   \(g\) dropped for monotonicity, the two carry bounds
   and the direct deterministic proof at both bases.
   Search \(u=3\bmod6\) through 315 and certify whether
   larger multipliers can fit this cap. Include exceptional
   repeated phases only via the common sufficient bound.
   Reject using an interval if the common controls
   cannot use the same pair of fields.
2. Count all eligible positions, algebraic skips and
   TF14 survivors at each geometry. Test the
   prime-researcher agent's \(u=123,\ 5\mid r\) factor
   and challenge the irreducibility argument at other
   multipliers. Use the actual periods of powers of two
   modulo the wheel primes, including opposite roots,
   repeated roots, and non-generators. Verify period
   counts, direct residues and individual sieve outcomes
   on a subsample. Compare the observed TF14 count
   against treating every strike as a uniform residue.
   No new primality labels.
3. Separately remove all small-order strikes with
   \(\gcd(N,2^d-1)>1\) through \(d=128\) and then
   129 to 192 as an extension. Use only tiny integers
   depending on \(r\bmod d\) and reciprocity. Check
   direct modular evaluations including collisions
   with previously struck rows. Record unique extra
   removals and which multipliers they affect. Compare
   before and after without treating each contact as
   independent. Keep losses to guaranteed composites
   distinct from field availability.
4. Use increasing exponent priority in fixed 4,096-wide
   intervals. Give all surviving positions in an interval
   the least favorable size and model conditional prime
   probability \(14e^\gamma/(2r+1)\) at that size.
   Show the opposite endpoint sensitivity and charge
   .002002 execution loss. Report .50 where supported,
   including one independent replay at the largest tested
   exponent, proof, setup, generation, sieve, readback,
   75 reserve days and transfer. Compare sizes on the
   same ranks, include a rate sensitivity of half and
   twice the reference, and require the previous direct
   overlapping calendar to be beaten before crediting
   a practical improvement. Never transfer the long-origin
   supply estimate to a short line. No target powers,
   GPU, training or cloud. Prefer a few CPU seconds on
   one M4 thread. Bound every search before running.

## Result

The 6.375M panel has **13,292,674** untested survivors
after all screens. This supplies the 9,337,769 positions
in the upper-price .50 model. At the stated prices it
would take about 651,548 years. The reduction is 22.73%
or 1.2941× against the same positions at 8.25M. The
6.3125M control lacks enough survivors at that assumed
rate. A period of 66 exposes 23,673 additional composites
in the larger panel after the ordinary TF14 sieve.

### Exact price eligibility

For each half-width \(n\) take 24 descending primes
\(p=jP-1<2^{64}\) with a norm-one order \(P\)
certificate, where \(P=2^{33}\operatorname{lcm}
(\operatorname{oddpart}(n),33,5)\). The orders are
143,151,259,975,680 and 24,094,766,530,560 for 6.3125M
and 6.375M. The [replay](prime_norm_window_wheel_exponentfold.py)
checks all three transform lengths in each field.
Every one of the 53 positive multipliers from 3 to
315 in steps of six had at least two split fields.
For each \(u\) choose its largest two and let \(Q_u\)
be their product. Use exactly this pair on both sides
of every same-label comparison.

Write \(2r=an+v,\ 0\le v<n\) and \(b=\lfloor r/n\rfloor\).
Dropping the repeated-phase subtraction in the
[parity recovery test](prime_norm_window_wheel_narrowfold.md)
gives the sufficient inequality
\[
 (u+2)\left[(n+v)2^{a-1}+4u2^b+2u^2\right]<Q_u .
\]
The first term increases to its continuous limit at
every multiple of \(n\), and the next term never decreases.
Thus for each multiplier binary search gives an initial
interval of exact widths. At the smallest \(r\) even
\(2^{128}\) fails this cap for \(u=321\), and the left
side increases with \(u\). At 6.3125M there are 19
nonempty intervals through \(u=111\). At 6.375M there
are 38 through \(u=225\). The largest seven in length
there span the full \(2^{22}\) exponents. The largest
multiplier itself has 42,915 possible exponents.

The digit exponents \(b\) lie between 49 and 52.
Carry magnitudes of \(2^{83}\) and \(2^{46}\) suffice
in the two passes since
\(6\cdot2^{128}+2^{83}+2^{52}<2^{132}\) and
\(315\cdot2^{83}+2^{46}+2^{53}<2^{95}\). Split the
scaled coefficient before multiplication as before.
Use **pairs** of digits for the carry prefix steps,
so a group has 98 through 106 bits. With \(L=2^r\)
all candidates lie in \((L^2,2L^2)\) and the distinct
pairs \(r,u\) give distinct integers with at least
100 million digits. Both base-three and base-six
[deterministic Euler proofs](prime_norm_window_reciprocal.md)
apply at every exponent since \(N=17\bmod24\),
\(u^2<L\) and \(u\) is odd. A pass would force
every prime divisor to be one modulo \(L\). A split
\((1+xL)(1+yL)\) would have \(xy=1,x+y=u\),
impossible. Only the two exponent blocks
\(2^{2r-1}+u2^{r-1}\) are needed.

### Algebraic losses

For \(u=123,\ 5\mid r\) put \(X=2^{r/5}\).
Then \(X^2+3X+1\) divides \(X^{10}+123X^5+1\)
by substituting \(X+X^{-1}=-3\). This removes
299,322 positions in the larger panel before sieving.
The replay verified the exact factor for 30 smaller
powers of two.

The prime-researcher agent derived the following check
on the scope of the rule. Let \(\alpha\) be the more
negative root of \(T^2+uT+1\). Its discriminant is
between consecutive squares for \(u\ge3\). By the
composition and binomial irreducibility criteria of
Capelli, reducibility of the polynomial
\(X^{2r}+uX^r+1\) over the rationals requires
\(\alpha=\gamma^p\) for a prime \(p\mid r\) in the
real quadratic field, or \(\alpha=-4\gamma^4\) for
\(4\mid r\). The latter would make \(2\gamma^2\)
a totally positive unit of norm one with squared
trace \(u+2=2\bmod3\), impossible. Negative \(\alpha\)
excludes squares. For odd \(p\), \(\gamma\) is a unit
of norm one with both embeddings negative. Its negative
trace \(v\) is an integer at least three. Hence
\[
 u=D_p(v),\qquad D_0=2,\quad D_1=v,\quad
 D_{k+1}=vD_k-D_{k-1}.
\]
Here \(D_3(v)\) is even, \(D_5(3)=123,\ D_5(4)=724\)
and \(D_7(3)=843\). The values increase in both
arguments for \(v\ge3\), as is also seen by writing
them as \(z^k+z^{-k}\) for \(z+z^{-1}=v,\ z>1\).
This exhausts the polynomial cases within the tested
range. Individual values can have further divisors.

### Varying-exponent wheel

At an odd wheel prime \(p\ge5\) generate
\(H_j=2^j+2^{-j}\bmod p\) by \(H_0=2,H_1=5/2\)
and \(H_{j+2}=5H_{j+1}/2-H_j\). Strike each \(u\)
with \(u=-H_j\bmod p\) at \(r=\pm j\bmod d\),
where \(d\) is the actual period. The first midpoint
\(H_j=-2\) gives \(d=2j\), while \(H_j=H_{j+1}\)
gives \(d=2j+1\). Indeed equal traces require equal
or inverse powers. The first occurrence of either
event therefore identifies the period. The strike
mass on complete periods is zero, one or two divided
by \(d\). Treating the progression as uniform modulo
\(p\) ignores this dependence.

The trace sweep visited 4,175,175 phases at 1,898
primes, 1,188 of them with shorter period than \(p-1\).
For all 53 multipliers it produced 57,727 classes,
including 119 single-root contacts. After the wheel,
strip all its primes from \(2^d-1\) for each
\(1\le d\le192\). Evaluate the gcd of the remainder
with \(2^{2j}+u2^j+1\) for \(0\le j\le d/2\) and
reflect the residue. A hit certifies a proper divisor
since every tested modulus is smaller than the label.
All arithmetic for this step uses only small integers.

**At \(u=51\), exponents 18 and 48 modulo 66 have
divisor 20,857.** The repeated encounters at multiples
of this period remove a position only once. An
independent signed-period audit by the agent found
the same divisor from \(2^{33}+1\), with a second
contact at \(u=255\) already struck by five. Only
the first affects these panels. Moving from order
128 to 192 added no fresh strikes.

| Width | Raw | After algebra | Uniform-residue projection | Actual TF14 | After order 128 and 192 |
|---|---:|---:|---:|---:|---:|
| 6.3125M | 38,117,398 | 38,117,398 | 6,610,075 | 6,641,545 | 6,628,819 |
| 6.375M | 76,550,735 | 76,251,413 | 13,223,031 | 13,316,347 | 13,292,674 |

Direct primorial and order tests agreed at 114 and
228 sampled positions including each interval's ends.
The uniform benchmark multiplies the post-algebra
count by \(\prod_{5\le p\le2^{14}}(1-1/p)\). TF14
survival exceeded it by .4761% and .7057%. Neither
is measured enrichment for primality. The additional
order screen eliminates 12,726 and 23,673 certified
composites respectively. No extra gain is assigned
to the per-survivor prime probability.

### Price and uncertainty

Apply the assumed independent survivor rate to each
4,096-exponent interval separately in increasing order.
Charge the upper exponent both for odds and for work.
Take the product of failure probabilities, subtract
.002002 execution loss from success and count the
first passing integer within the final interval. At
6.375M the .50 model goes from .499999992671 to
.500000029585. Using the lowest exponents in each
interval instead gives 9,337,538 visits and 651,516
years. This spread reflects binning only.

Use a single M4 thread for 1,000 setup seconds and
.001 seconds per raw input including field, sieve and
period work. Transfer eight bytes per raw label and
per result at 320 GB/s. Use one T4 with one second per
handoff, at most nine small products at .002 s per
primary or .003 s per replay, \(2r-1\) squares per
path and a separately implemented base-six replay
at the largest priced exponent. Reserve 75 days.
Assume a full square costs 6.6899224 ms times the
ratio of spectral bits to the 9M Mersenne reference,
including interpolation, carries, all validation and
state transfers. Both sides of the matched comparison
use 128 bits per position. The reference is a rate
extrapolation from a different arithmetic kernel.

| Width | Rate multiple | Visits | Modeled success | Years | Years on same ranks at 8.25M |
|---|---:|---:|---:|---:|---:|
| 6.3125M | .5 | 6,628,819 | .216545 | 459,595 | 600,658 |
| 6.3125M | 1 | 6,628,819 | .387329 | 459,595 | 600,658 |
| 6.3125M | 2 | 4,668,481 | .500000 | 322,525 | 421,517 |
| 6.375M | .5 | 13,292,674 | .388049 | 930,980 | 1,204,797 |
| 6.375M | 1 | 9,337,769 | .500000 | 651,548 | 843,180 |
| 6.375M | 2 | 4,654,757 | .500000 | 323,802 | 419,038 |

At the unchanged rate 10M on the larger panel costs
1,022,036 years. The 6.375M estimate is 36.25% less
or 1.5686× faster. The nominal price advantage over
the 9M Mersenne reference itself is just 1.45% per
square, easily erased by differences in field and
carry cost. No measured T4 saving and no improvement
to the [deeper direct projection](prime_norm_window_queueprice.md)
near 138,000 years. The next supply test uses both
signs of the multiplier, with an exact division step
and new algebraic exclusions.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -u prime_norm_window_wheel_exponentfold.py
~~~

The complete pass used 4.43 CPU and 4.45 wall seconds
on one low-priority M4 thread, peak RSS 45,318,144
bytes. No target powers, GPU, cloud or training.
