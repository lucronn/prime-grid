# An exact count and a two-position readout from the joint gcds

On any subset of the 52,397,582 balanced labels, the [two checkpoint
gcds](grid_parallel_sqcross.md) have the following readout.

| Information requested | Bits per gcd | What can be recovered |
|---|---:|---|
| Coarse binary length | 29 | Exact number of primes, including zero |
| Length and logarithmic phase packed together | 61 | Count, singleton position, both coordinate sums for a pair |
| Also the residue modulo \(5^{24}\) | 61 + 56 | Both positions when there are two primes |

This uses only the two joint gcds \(g_0,g_1\). The earlier
[individual restrictions](grid_parallel_sqlow.md) supplied a separate
sum for a pair. The leading digits now supply the missing product
\((N_i-1)(N_j-1)\).

The [replay](grid_parallel_sqshort.py) checked 39 smaller grids
using both products and least common multiples. At full height
it constructed words from supplied positions. Evaluating even
the coarse lengths of the real checkpoint gcds at prize size
remains open.

## Counting from the lengths

Set \(H=83,048,203,\ R=52,397,582,\ \beta=(\log_2 3-1)/2\).
For \(1\le r\le R\) put
\[
 f_r=\lfloor\beta r\rfloor,\quad v_r=H-r-2f_r,\quad
 N_r=1+36\cdot16^{v_r}81^r,\quad C=4H+\log_2 36 .
\]
The exact quotient \(G=g_1/g_0\) is the product of the prime labels.
If there are k of them, with \(S=\sum r,\ F=\sum f_r\), then
\[
 \log_2G=kC+8(\beta S-F)+\epsilon,\qquad
 0\le\epsilon\le\frac{k}{36\cdot2^{4H}\log 2}.
\]
All contributions to the excess over \(kB,\ B=4H+5=332,192,817\)
are nonnegative. Thus a bound on the entire unscreened grid
applies to every selection of prime positions. Over that grid
\[
 \sum_{r=1}^R f_r=401,504,583,003,561,
 \quad
 R(C-B)+8\sum_{r=1}^R(\beta r-f_r)<218,494,000.
\]
For the first equality the replay evaluates the Euclidean floor sum
at slopes \(L/2^{64}\) and \((L+1)/2^{64}\), where
\(L=5,395,326,771,760,153,551\). They enclose the true slope and
the integer sums agree.

Take \(D=50,000,000,\ h(g)=\lfloor\log_2(g)/D\rfloor\).
This is the binary length minus one, divided by D with downward
rounding. For \(d=h(g_1)-h(g_0)\),
\[
 kB\le\log_2 G<(d+1)D
 < kB+218,494,001+2D < (k+1)B .
\]
Hence \(k=\lfloor(d+1)D/B\rfloor\). Even at the full product
\(h\le348,122,016\), since every label is below \(2^{4H+14}\).

## Recovering the coordinate sums

Now assume \(k=1\) or 2. Put
\[
 M=5^{14},\qquad A=116,282,759,\qquad Q=397,573,379 .
\]
Choose a phase p modulo M by rounding \(M\log_2(g)/16\) to within
one unit. The binary exponent and 32 leading significant bits suffice.
Dropping the rest changes the scaled logarithm by less than
\(M/(16\cdot2^{31}\log 2)<0.27\), leaving room for rounding.
The packed value \(Mh+p\) fits in 61 bits.

Write \(p_j=p(g_j)\) and compute
\[
 T=\operatorname{round}\left(
 \frac{2Q(p_1-p_0)}M-\frac{QkC}{8}\right)
       \equiv AS-QF\pmod{2Q}.
\]
Indeed, the distance to the indicated integer class is at most
\[
 2R|\beta Q-A|+\frac{4Q}M+\frac{Q\epsilon}8 < 0.285,
\]
even conservatively using \(H=7\) to bound the last term.
Since \(\gcd(A,Q)=1,\ 2R<Q\), the least nonnegative residue
\(A^{-1}T\bmod Q\) is exactly S. This gives the singleton address.
For a pair, F is either \(\lfloor\beta S\rfloor\) or one less.
Its parity is \((AS-T)/Q\bmod2\).

## A sharp low modulus for the pair

Use the two ordinary residues \(g_j\bmod 5^{24}\) to compute G
there, since each label is a unit at five. From the sums above
compute modulo the same power
\[
 D_*=(N_i-1)(N_j-1)
     =36^2\,16^{2H-S-2F}81^S,\quad
 U=G-D_*+1=N_i+N_j,\quad \Delta=U^2-4G=(N_i-N_j)^2 .
\]
If \(\Delta\ne0\bmod 5^{24}\), let \(d=v_5(N_i-N_j)\le11\).
The unit square root after removing \(5^{2d}\) gives at least
\(24-2d\ge13-d\) digits up to sign. Multiply by \(5^d\) and use U
to recover both labels modulo \(5^{13}\). The [singleton inverse](grid_parallel_sqlow.md)
then gives their two indices.

If \(\Delta=0\bmod5^{24}\), the indices must differ by
**12,736,015**. The two indices are half the sum S plus or minus
half that gap. To prove this, the same singleton code at one
less digit says that for the positive gap d and some integer t,
\[
 |(\lambda-\beta)d-mt|<1,\quad
 \lambda=143,538,428,\qquad m=5^{11}.
\]
This follows from \(N_r-1=36\cdot16^H256^{\lambda r-f_r}\bmod5^{12}\)
and the order m of 256. Take the integer basis
\[
 (d_1,t_1)=(12,736,015,\,37,439,643),\qquad
 (d_2,t_2)=(78,932,242,\,232,034,507),
\]
of determinant minus one. Write \((d,t)=x(d_1,t_1)+y(d_2,t_2)\).
The replay certifies \(-0.60<e_1=(\lambda-\beta)d_1-mt_1<-0.59\).
Taking determinants gives
\[
 |y| < (d_1+0.60R)/m<1 .
\]
So \(y=0\) and \(0<x,\ |xe_1|<1\), forcing \(x=1\).

The modulus is sharp given just the two sums and product residue
over arbitrary supplied positions. The following pairs have the same
S, F and 61-bit upper word using \(g_0=1\). Their products agree
modulo \(5^{23}\).

| Pair | Product modulo \(5^{24}\) |
|---|---:|
| 32,033 and 20,409,657 | 47,927,546,793,536,324 |
| 7,673,642 and 12,768,048 | 24,085,688,883,380,074 |

A separate four-position product at 9, 10, 214 and 38,459,941
equals one modulo \(5^{13}\), the same residue as the empty product.
Every polynomial in that residue has the same ambiguity. All eight
positions occur in the [70-million survivor mask](grid_parallel_sqholdout.md).
Their prime status is unknown.

## Checks

For the covered grids at odd heights 7 through 83 the program
used \(B=4H+5,\ D=1\) and verified the total drift bound for each
height. Among 1,050 covered labels FLINT found 35 primes.
Sixteen groups were empty, thirteen had one prime, eight had two
and two had three. The decoder gave the exact count on every group
and every requested position for groups with at most two primes.
The paired gcds were computed twice, using the product and the LCM.

At full height the replay formed the words with supplied addresses
and a common multiplier, testing 502 singletons, 505 pairs,
500 triples and one quartet. It included the exceptional gap and
both collisions. All counts and all singleton and pair addresses
matched. A single low-priority run took 0.39 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqshort.py
~~~
