# Four rotations with one Gaussian witness

The [Gaussian parent](grid_affine_word_gaussian.md) gives **134,217,728
distinct candidates** with 100,000,001 to 120,201,781 digits.
A periodic sieve through \(2^{18}\) leaves **12,714,928**. The same
Gaussian base \(2-i\) works for every survivor. The original positive
real coordinate and odd shifts alone supply 622,780 of the survivors.

The generic independent model gives a 67.30% chance of at least one
prime in the whole set. Reaching 50% takes 7,607,159 individual tests.
Even pricing only a single packed output write per binary squaring
gives 11,697 device-years at 320 GB/s under that model.

[Replay](grid_affine_word_gaussian_grid.py) · [Native recurrence](grid_affine_word_gaussian_grid.cpp)

## All four signs and swaps

Set
\[
 A=90107176919498753,\qquad B=2^{55},\qquad P=A^2+B^2.
\]
Use \(166096349\le h\le199650780\), \(X=2^h\), and either
\((r,s)=(A,B)\) or \((B,A)\). Take both signs in
\[
 U=1+\sigma rX,\quad V=\sigma sX,\qquad N=U^2+V^2=1+2\sigma rX+PX^2 .
\]
These are the norms obtained by rotating the parent by Gaussian
units, using conjugation to choose the displayed orientation.
They are distinct at each shift. Bounds \((P-1)X^2<N<(P+1)X^2\)
separate neighboring shifts. Interval logarithms verify both
decimal endpoints. Each N has \(2h+113\) bits.

Both coordinates of the parent are 3 modulo five. For
\(h=0,1,2,3\bmod4\), respectively, keep signs
\(-,-,+,+\). The discarded sign always gives a multiple of five.
With the retained sign, \((U,V)\bmod5\) equals \((3,2)\) for
even h and \((0,-1)\) for odd h.

## One witness

Write \(W=U+2V\), an odd number, equal to 2 or \(-2\bmod5\).
If N is prime, U and V are coprime. Since \(N=1\bmod8\),
quadratic reciprocity and \(N=5V^2\bmod W\) give
\[
 (W/N)=(5/|W|)=-1,\qquad
 (V/N)=(U^2/\operatorname{oddpart}(|V|))=1.
\]
Here the symbols with composite denominators are Jacobi symbols.
At any primitive label, \(\gcd(U,V)=1\), the quotient by \(U+iV\)
maps i to \(-U/V\bmod N\), with V a unit. The image of \(2-i\)
is \(W/V\). Thus the following criterion is necessary at a prime,
\[
             (2-i)^{(N-1)/2}=-1 \pmod {U+iV}.
\]

A pass at a primitive label, or an ordinary integer Euler pass
for W at any label, forces every prime divisor to be \(1\bmod 2X\)
since the exponent is divisible by X. If N is composite, write it
as \((1+2Xu)(1+2Xv)\) with positive integers u,v. This gives
\[
 u+v+2Xuv=\sigma r+PX/2 .
\]
Thus \(uv<(P+1)/4\) and \(u+v\le(P+3)/4\) since \(P=1\bmod4\).
But \(u+v=X/2+\sigma r\bmod 2X\), whose least nonnegative residue
exceeds \((P+3)/4\) throughout this range. This proves sufficiency.
For the reduced controls with \(P<X\), the same inequality follows
from \(r<\sqrt X,\ X\ge128\). FLINT and the integer test agreed on
2,518 labels, including 286 primes. The Gaussian image agreed on
all 2,129 primitive labels.

For the screened grid primitivity follows automatically. If
\(s=B\), V is a signed power of two. For \(s=A\) use
\(A=7\cdot67\cdot192126176800637\). The sieve removed any labels
divisible by 7 or 67. For the remaining prime q the replay confirms
that 2 has order \(q-1=4\cdot13^2\cdot14813\cdot19186547\)
by powering at each prime quotient. A common divisor q of U and V
would give \(2^{2(h+55)}=1\bmod q\), impossible by that order.

## Shared sieve

For \(0\le j<2^{23}\) take \(h=166096349+4j+k,\ 0\le k<4\).
Track \(2k\) has real coefficient A and \(2k+1\) has B, both with
the sign fixed above. From \(x=2^{166096349+4j}\), the four signed
arguments are \(-x,2x,4x,-8x\). At each trial prime evaluate
\(1+2r y+Py^2\) for each signed argument y, using one common
recurrence \(x\leftarrow16x\) until the starting value returns.
At primes 3 modulo 4 a zero norm forces both coordinates to vanish,
so those primes can be skipped unless they divide A.

The sieve checked 23,000 trial primes, used 11,474 cycles and
206,441,296 recurrence steps, then struck **26,718 progressions**.
For the independent check, verify the period T by testing powers
at its prime quotients. For each track, enumerate the possible
roots X of its quadratic using the square roots of minus one or
the repeated root when the imaginary coordinate vanishes modulo
the trial prime. The reachable ones are exactly the roots with
\(X^T=2^{(166096349+k)T}\), by cyclicity. Every root set agreed
with the recorded hits, which were also checked by direct substitution.

| Trial cutoff | Survivors |
|---:|---:|
| \(2^8\) | 28,420,547 |
| \(2^{12}\) | 19,251,958 |
| \(2^{16}\) | 14,314,680 |
| \(2^{18}\) | 12,714,928 |

Final track counts in order are 1,114,693, 643,620, 2,485,350,
1,786,347, 622,780, 2,265,578, 2,365,098 and 1,431,462.
The first two survivors have h = 166,096,350 with positive signs,
real coefficient B then A in increasing N order. The first original
positive A and odd h survivor has h = 166,096,419.

Use `flags = screen(*periodic_rows())` with assertions enabled.
Bit t of byte j indicates survival for track t at column j.
SHA-256 of this fixed-cutoff byte array is
`faa4de82c1c2559a021495013fb9538b5bbbc5de2279bc0630d4aa14957cf6d1`.
One full replay took 2.31 single-thread CPU seconds, excluding compiler time.

## Dependence and cost

The two survivors at any shared h are coprime. A common odd prime
must divide \(A-B=68205\cdot792879992677\). The small factors are
screened. A separate two-term recurrence over the whole h range
found zero divisibilities at the remaining prime. It doubles
\(2A X\) and quadruples \(2A^2 X^2\) there, checking
\(1+\sigma(2AX)+2A^2X^2\) because \(A=B\) at this prime.

Survival from \(2^{16}\) through \(2^{18}\) was 88.8244%,
versus 88.8889% from the generic logarithmic ratio. Among pairs
that both survived the earlier cutoff, match their marginal
survival frequencies within each h class modulo four. Multiplying
those frequencies by the number of pairs in each class and summing
gives 1,154,127.12 expected double survivors under independence,
compared with 1,154,193 observed. These checks cover only trial
divisibility. Different h can share prime divisors through periodic
recurrences. The fixed grid's prime density and independence remain
unverified.

For the illustrative model use
\[
 p_h=\frac{\prod_{p\le2^{18}}(1-1/p)^{-1}}{\log P+2h\log2}
     =\frac{22.22433001\ldots}{\log P+2h\log2}.
\]
Sum \(-\log(1-p_h)\) in increasing h order. The 50% boundary is
at \(h=186169832\), track 6. The sums before and after are
0.69314714585 and 0.69314723196. The original track 4 alone has
a modeled 5.33% chance across this range.

Charge \(2h+111\) binary squares and \(\lceil(2h+113)/8\rceil\)
bytes per square for a single packed output write. This permits
732 tests in a 365.25-day year at 320 GB/s, for a modeled
0.007065% chance. Using instead the [shift grid's reference
traffic](grid_affine_word_bands.md) of \(32\cdot2^{24}\) bytes
per square regardless of growth gives 142,465 device-years to
50% and 56 tests per year at 0.000541%. That fixed charge is for
comparison only. Neither scenario measures a Gaussian GPU kernel
or includes shared computation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_gaussian_grid.py
~~~
