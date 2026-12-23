# Sharing the square computation across all Pascal queries

A single sweep can supply the raw two-square parity, the primitive
prime bit and every possible [Pascal query](proth_diffusion_pascal.md).
On four reduced examples the sweep ran **1.71× to 2.72×** faster
than the [earlier circle scan](grid_octic_circle.md). Ordinary Proth tests
finished faster on all four. The complete sweep still requires
\(2^{110730943}+1\) rows at the prize exponent.

The [rational rows](proth_diffusion_pascalrays.md) give 23,118
additional points at the actual exponent. All are outside the
eligible candidate set. The [finite rank bound](proth_diffusion_pascalrank.md)
also excludes a small linear table covering the full prefix in either
of the two series coordinates. Evaluating the isolated queries on
the eligible region remains open. [Sweep and checks](proth_diffusion_pascalstrips.py)

## A single sweep

Use an odd exponent \(m\ge9\), \(T\) a power of four at least 64,
\(H=3T-1<2^m\), \(P=2^{m-4}\) and \(h=2+3t\), \(0\le t<T\).
For a representation of \(N=1+2^m h\), the even coordinate is
divisible by four, so the odd coordinate squares to one modulo 16.
Orient the odd coordinate to be one modulo eight. Write
\[
 X=1+8a,\qquad Y=4b,\qquad G(a,b)=a+4a^2+b^2=Ph .
\]
Choose \(L=2^k\) with
\[
 k=\min\left(\frac{m-5}2,
     \left\lceil\frac{m-4+\operatorname{bitlength}(H)}3\right\rceil\right).
\]
For \(s\bmod L\) form
\[
       (a_0,b_0)=(-s^2,s)/(1+4s^2)\bmod L .
\]
These residues solve \(G=0\bmod L\) and run through all solutions.
Indeed \(b_0(s)-b_0(s')\) is \(s-s'\) times an odd unit. For a
given \(b_0\), the difference quotient in \(a\) is also an odd unit.
Changing \(s\) to \(-s\) negates \(b_0\). Take \(0\le s\le L/2\),
allowing signed \(Y\) except for \(s=0,L/2\), where \(Y>0\)
removes the duplicate. At the other residues \(Y=0\) is impossible.

Now put \(a=a_0+Lx,\ b=b_0+Ly\). The [extra bit](grid_parallel_pelldiskmidgeo.md)
from \(y^2=y\bmod2\) makes \(G=0\bmod 2L^2\) equivalent to
\[
 x=C+dy\bmod 2L,\qquad
 C=-\frac{G(a_0,b_0)/L}{1+8a_0},\qquad
 d=-\frac{2b_0+L}{1+8a_0}.
\]
The box \(|X|,|Y|\le R=\lfloor\sqrt{1+2^mH}\rfloor\) gives integer
intervals for \(x,y\). Use the [continued-fraction method](proth_diffusion_fareyaggregate.md)
with the last convergent \(r/q\) of \(d/(2L)\) whose denominator
is at most the number \(n_y\) of integers in the second interval.
Take \(w=qd-2Lr\). Then \(|w|n_y<2L\), including zero for an exact
convergent. On each candidate line
\[
       qx-wy=qC+2L\ell
\]
the original congruence holds precisely for \(ry=\ell\bmod q\).
This leaves one progression with direction \((w,q)\), clipped to
the box. At the actual parameters \(k=110730944,\ R^2<6L^3\).
Thus \(q\) times the first interval's span is at most
\((R/(2L)+1)R/(4L)<L\). Adding the variation of \(wy\) gives
less than \(3L\) in total, hence at most two lines per row.

From the first point \((a,b)\) on the clipped progression the
remaining equation is
\[
 (4w^2+q^2)j^2+
 \frac{(1+8a)w+2bq}{L}j+\frac{G(a,b)}{L^2}=0\bmod P/L^2 .
\]
The line ensures integral coefficients. Remove the common power
of two with the modulus. If the reduced modulus is one, retain the
entire progression. Otherwise an odd constant with both other
coefficients even is impossible. In the remaining cases the
[quadratic solver](proth_eta_strips.py) gives at most two disjoint
progressions by simple lifting or completion of the square.

Divide the exact quadratic value by \(P/L^2\) to get \(h\).
Each result in range at two modulo three toggles one raw bit.
Requiring \(\gcd(X,b)=1\) also gives the [primitive parity](grid_octic_circle.md)
which equals the prime bit on this family. The proof for a finalist
uses \(3^{(N-1)/2}=-1\bmod N\) and an independent repeat.

For fixed \(T\) and large \(m\) the row work is
\(O((PH)^{1/3}\operatorname{poly}(m))\). After the quadratic test
even the corners of the box have \(0<h\le2H\). The two-square
divisor bound therefore limits the remaining point count to
\(O(H(PH)^{o(1)})\). This is still a cube-root method. The
[earlier polynomial method](proth_diffusion_ordered.md) treats
a different tradeoff between the number of rows and work per row.

## One address update per hit

Use the [rotated addresses](proth_diffusion_pascal.md). For each
raw hit \(t\), put \(C_0=(T+2)/3,\ y=(t+C_0)\bmod T\). Key a word
by the six high bits of \(y\) and the side of \(C_0\). At most one
of the 64 prefix blocks crosses that boundary. XOR \(1+2y\) into
the selected word. The same update can be made once per point
since contributions at repeated labels cancel.

For a parent \(x=(p+1)T/64-1\), XOR the words on the same side
with prefix a binary submask of \(p\). Every low bit of \(x\) is
one, so the parent answer is bit zero of the resulting word.
Bit \(j+1\) is the parity of its members with bit \(j\) set.
XORing this with bit zero gives the answer when bit \(j\) is
deleted from the parent, provided the deletion stays on the same
side. A deletion crossing below \(C_0\) supplies zero directly for
the intended subset. This produces all 191 possible answers from
at most 65 words of 27 bits once the points are known.

## Controls and measured cost

Independent square-root enumeration and FLINT agreed on 2,304
labels at eight small exponents. All 577 probe comparisons passed
against the original address differences. The decoder recovered
469,762,049 in eight queries at \(m=23,T=64\). The base-three
congruence and FLINT both proved the result. At the real address
width, all 191 upper contributions agreed with direct differences.

The table uses median CPU milliseconds for three runs per panel.
The sweep computes both flags, the subsequent query pass uses the
raw flags, and the earlier sweep and direct tests compute prime
flags. Direct tests use Python modular powering on all labels.

| \(m\) | Labels | Rows | Before quadratic | After quadratic | Pairs | Sweep ms | Queries ms | Earlier ms | Proth ms |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 23 | 64 | 257 | 221 | 221 | 88 | 0.659 | 0.014 | 1.128 | 0.057 |
| 31 | 1,024 | 4,097 | 3,174 | 3,174 | 1,141 | 10.210 | 0.076 | 21.494 | 1.888 |
| 37 | 4,096 | 32,769 | 12,540 | 12,540 | 4,425 | 76.355 | 0.144 | 207.766 | 8.802 |
| 45 | 64 | 65,537 | 12,288 | 256 | 129 | 148.154 | 0.021 | 277.888 | 0.141 |

At \(m=45\) the quadratic removes 47 of every 48 positions in
aggregate. The 65,537 rows already make that sweep over a thousand
times as expensive as the direct panel. No gain in the direct
165,480 T4 GPU-year estimate follows from these measurements.

The final offline single-thread Apple M4 replay used 0.2711,
2.9122 and 0.3692 internal CPU seconds for rank, sweep and
rational rows respectively. The combined process took 4.11
elapsed seconds with 65,241,088 bytes peak resident memory.
Pilot runs and independent checks were additional. GPU and
cloud usage were zero.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_pascalrank.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_pascalstrips.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_pascalrays.py
~~~
