# A short supplied certificate for the ternary strip

A supplied trace takes **54,545,496 triplings** to verify on any of
the 1,301,759 labels. Producing the trace remains the expensive part.
Across 22,426 reduced labels the fully generated certificate agreed
with FLINT. Six direct formulas gave zero short certificates on 799
primes. Adding small powers gave hits at three primes, all at the
central position whose prize-size counterpart is divisible by five.

[Replay](grid_parallel_sqseed.py) · [Original two checkpoints](grid_parallel_sqchain.md)

## Excluding an earlier split

Write
\[
 T=2\cdot3^f,\quad A=T-j^2>0,\quad Y=3^a,\qquad
 n=AY^2-2jY-1
\]
with f positive odd, j even, \(a\ge2(f+3)+1\).
For integers \(a/2<s\le a,\ k\ge1\), put
\(D=3^s,\ H=3^{a-s},\ L=3^{2s-a}\), so \(Y=DH,\ D=LH\).
Sufficient conditions to exclude every proper divisor greater than
one congruent to either sign of one modulo D are
\[
 L\ge2(8T)^{k+1},\qquad (L/(8T))^{k+1}>H.                     \tag{1}
\]
For \(a=109051904,\ f=25,\ s=54545497,\ k=1395\) the exponent
of L is 39,090. Substituting \(3^{28}\) for \(8T\) and three for
two in (1) gives margins of 1 and 24,145 in base-three exponents.

Use the split argument of the [binary strip](grid_sphere_shortorder.md).
A split would give \(n=(bD+1)(cD-1)\), \(b,c\ge1\). Then
\[
 m=AH^2-bc,\qquad c-b=H(mL-2j).
\]
If \(m=0\), then \((b+c)^2=4TH^2\), impossible. Write
\(m=\sigma M\), \(M>0\), \(\sigma=\pm1\), and put
\(d=ML-2\sigma j\). For \(x=\min(b,c)\) we get
\[
 x^2+Hdx=AH^2-m,\qquad d\ge ML/2,\qquad 0<x<2TH/d\le4TH/L.
\]
The last bound follows from \(Hdx<TH^2+2d/L\) and \(HL>4\).

Use the two recurrences
\[
 u_0=x,\quad u_1=AH-dx,\quad u_{i+1}=A u_{i-1}-d u_i,
 \qquad P_{-1}=0,\quad P_0=1,\quad P_{i+1}=dP_i+AP_{i-1}.
\]
By substitution, for \(i\ge1\),
\[
 u_i=(-1)^i(P_i x-AH P_{i-1}),\qquad
 H u_i=x u_{i-1}+(-1)^{i+1}mP_{i-1}.                        \tag{2}
\]

**Nonzero terms through k.** Reduce \(P_i\) modulo L by replacing
d with \(-2\sigma j\). The resulting integer is
\[
 B_i=\frac{(-\sigma j+\sqrt T)^{i+1}-(-\sigma j-\sqrt T)^{i+1}}
              {2\sqrt T}.
\]
For \(j\ne0\) or even i it is nonzero, since the two real roots
have unequal magnitudes or their powers have opposite signs.
Also \(|B_i|\le(i+1)(2\sqrt T)^i\le(4\sqrt T)^i<L/(4T)\).
Thus \(\gcd(P_i,H)\le |B_i|\), since H and L are powers of three
and \(|B_i|<L\). A zero in (2) would give \(H\mid P_i x\) and
\(x\ge H/|B_i|>4TH/L\). This covers multiples of three in j.

For \(j=0\) and odd i, \(A=T\). If \(u_1=0\) then \(m=-x^2\)
and \(x^3L=TH\), impossible by the exponent of two. For odd
\(i\ge3\) the recurrence as a polynomial in d gives
\[
 P_i/d\equiv ((i+1)/2)T^{(i-1)/2}=w\pmod{d^2}.
\]
Indeed this is the linear coefficient of \(P_i\). Since \(L\mid d\)
and \(0<w<L\), \(\gcd(P_i,H)\le d w\). A zero in (2) would imply
\(P_i\mid TH P_{i-1}\), and recursively \(P_i\mid T^i H\).
Consequently \(d^i\le P_i\le T^i d w\), contradicting
\(d\ge L/2\ge (8T)^{i+1}\) and \(i\ge3\).

**Finishing the exclusion.** Induct on \(0\le i\le k\) to obtain
\(1\le |u_i|\le H(4T/d)^{i+1}\). The first case uses the bound on x.
The previous case implies \(d^i\le H(4T)^i\). Since \(A<d^2\),
\(P_{i-1}\le(2d)^{i-1}\), so
\[
 MP_{i-1}/H\le(2d)^i/(LH)\le(8T)^i/L\le 1/2 .
\]
By integrality and the nonzero result, (2) gives
\(|u_i|\le 2x|u_{i-1}|/H\), proving the induction. At k this
contradicts the second inequality of (1).

## Supplying the trace

Write \(D_m(z+z^{-1})=z^m+z^{-m}\). Given t, iterate
\(u\mapsto u(u^2-3)\bmod n\) from t exactly \(s-1\) times and
accept if the result equals \(-1\). At every prime divisor p of n
a root of \(Z^2-tZ+1\) has exact order \(3^s\) on acceptance.
Indeed the final power has trace \(-1\), hence order three, and
\(p\ne3\). Frobenius fixes or inverts the root. Therefore
\(p=\pm1\bmod D\) and the exclusion gives \(p=n\).

For a prime n, the [assigned witness](grid_parallel_sqfold.md)
\(t_j\) has \(D_{(n+1)/3}(t_j)=-1\), so
\(D_{(n+1)/3^s}(t_j)\) is an accepting certificate. A binary trace
ladder for this index alone still uses over 518 million products.
The [two-checkpoint test](grid_parallel_sqchain.md) costs under
436,207,754 products after seed preparation.

The sufficient conditions matter. Outside the bound at
\(f=11,\ a=12,\ j=-90\),
\(n=97775411048162693=1164941\cdot83931642073\).
The trace 5087595929464526 passes after five triplings at
\(s=a/2=6\) and fails at \(s=12\).

## Can a rational map produce it cheaply?

Fix a prime n in the target strip. In the cyclic norm-one group of
order \(n+1\), consider all elements whose order has the full
three-part of \(n+1\). There are \(2(n+1)/3\), and inversion pairs
them into \(N=(n+1)/3\) distinct qualifying input traces. Exactly
\(3^{s-1}\) traces in the field pass the short test, by pairing the
\(\varphi(3^s)\) primitive elements. The map \(D_{(n+1)/3^s}\)
hits all of them with equal fibers of size \((n+1)/3^s\).

Allow any fixed straight-line rational computation over the field,
with constants depending on the label. Give it a qualifying input
trace and charge m scalar products or divisions. All intermediate
coordinates can be expressed over one denominator with degree at
most \(2^m\). Addition leaves the common denominator in place.
A product squares it and a division multiplies it by the divisor's
numerator, rescaling the remaining coordinates. Either step at most
doubles the maximum degree.

* To reproduce checkpoint \(D_b\) for \(b=Y/3\) or \(Y^2/3\) on
  more than \(2b/N\) of these traces requires \(2^m\ge b\). Otherwise
  the difference after clearing the denominator has a nonzero
  numerator of degree below \(2b\), since \(D_b\) is monic of degree b.
  Thus the two respective lower bounds are **172,843,177** and
  **345,686,356** products or divisions. For the second checkpoint,
  \(2b/N<2/3328321\) even at the edge of the strip.
* Any **nonconstant** rational result can hit at most
  \(3^{s-1}2^m\) of the qualifying inputs with an accepting trace,
  by counting the preimages of each possible output. Success on
  half of them requires
  \(2^m\ge(n+1)/(2\cdot3^s)\), giving **259,233,811** products or
  divisions. With the ordinary 109,090,992 verification products,
  that route costs at least **368,324,803** operations in this model.

These are coverage bounds. They leave open an identity special to
the assigned numerical seed, a certificate already known for the
label, and methods outside fixed rational arithmetic.

## A fixed torus element loses the first factor of three

Take \(b=(f-1)/2,\ K=\mathbf Q(\sqrt6,\zeta_3)\) and
\(\beta=1+Y(j+3^b\sqrt6)\). The norm of \(\beta\) from
\(\mathbf Q(\sqrt6)\) to the rationals is \(-n\). For a prime n
this generates a prime ideal which stays prime in K, since
\(n=2\bmod3\) and \(X^2+X+1\) is irreducible modulo n. Its residue
field is \(\mathbf F_{n^2}\).

For any \(h\in K^\times\) that is a unit at \(\beta\) and has
valuations divisible by three away from primes above two and three,
h reduces to a cube at \(\beta\). To see this, apply the product
formula for the cubic Hilbert symbol \((h,\beta)_v\) over K.
At primes over two, \(\beta\equiv1\) in the residue field since j
is even and \(\sqrt6\) reduces to zero. Hensel's lemma gives a
local cube. At primes over three, \(v(\beta-1)\ge a v(3)>2v(3)\)
also gives a local cube by lifting the root one. At other finite
places apart from \(\beta\), remove cube powers of a uniformizer
from h. The tame symbol of two units is trivial. The complex places
contribute one. Hence the symbol at \(\beta\) is trivial too, and
the tame formula with a uniformizer there gives the claimed cube.

In particular
\[
 h=(1+\sqrt{-2})/(1-\sqrt{-2}),\qquad h+h^{-1}=-2/3
\]
qualifies, as the numerator and denominator have quadratic norm
three and \(\sqrt{-2}\in K\). Frobenius sends h to its inverse.
Since \(3\nmid n-1\), the cube condition in the full field puts h
in the cube subgroup of the norm-one group. Thus
\(D_{(n+1)/3}(-2/3)=2\) at **every** prime label. A deeper index
can give \(-1\), but the original full-index check would reject
all these primes with this choice of seed.

## Fixed low-height formulas at the terminal step

One step before \(-1\) an accepting path needs a trace r satisfying
\(r^3-3r+1=0\bmod n\). The corresponding integer polynomial is
irreducible by the rational root test. Suppose
\(r=u/v\bmod\beta\) for \(u,v\in\mathbf Z[\sqrt6]\) and v a unit
at \(\beta\). Let M bound both real absolute values of u and of v.
Then \(u^3-3uv^2+v^3\ne0\) in this quadratic field, yet its norm is
divisible by n. Therefore
\[
 n\le 25 M^6,\qquad \log_2 M>57614395.
\]
For example, take two integer Laurent polynomials in Y whose
combined exponent interval has width W and whose respective sums
of absolute coefficients are at most \(2^{64}\). Shift both by
the same power to put the interval in \([-W,0]\). Since
\(Y^{-1}=3^{12}\sqrt6-j\bmod\beta\), they give
\(M\le 2^{64}(1301758+3^{12}\sqrt6)^W\), forcing
\(W\ge2703372\). Width alone gives no comparable running-time
bound, since repeated squaring can reach a large exponent quickly.

## Reduced experiments

The replay uses \(f=1,3,\ldots,13,\ w=f+3\), all even j and
\(a=2w+1,\ldots,2w+8\). It also uses \(4w+3\) through \(f=11\)
and \(10w+3\) through \(f=7\). For each label, the binary generator
and short verifier agreed with independent FLINT primality. Complete
factorization of 210 labels up to 76 bits checked 2,354 proper divisors
against the split exclusion. On primes 269, 4,373 and 27,917 exhaustive
enumeration gave 90, 1,458 and 9,306 qualifying inputs respectively.
Each of the three order-nine traces had 30, 486 and 3,102 preimages
respectively under \(D_{(n+1)/9}\).

For each of 799 primes the direct formulas were the assigned witness,
\(-2/3,\ \sqrt6=(j+Y^{-1})/3^b,\ 2+Y^{-1}\), and the two torus traces
\[
 \frac{2(1-3Y^2)}{1+3Y^2},\qquad
 \frac{2((1+jY)^2-2)}{(1+jY)^2+2}.
\]
None passed directly. Write \(n+1=3^e h,\ 3\nmid h\), and
\(d=\gcd(h,\operatorname{lcm}(1,\ldots,64))\). For each formula t
the replay also tested \(D_d(t)\) at every depth \(s-1\) through
\(e-1\). This covers all trace orders \(3^r u\) with
\(s\le r\le e,\ u\mid d\). It gave 16 successes, all on three
central primes with \(h=2\). There were zero hits on the 796 primes
with nonzero j. At prize size \(n_0=2\cdot3^{218103833}-1\) is
divisible by five.

For the trace \(-2/3\) the number of consecutive indices
\((n+1)/3^r,\ r=1,2,\ldots,e\), giving 2 before the first failure
had the following distribution.

| Consecutive 2s | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Primes | 521 | 192 | 64 | 14 | 6 | 0 | 1 | 1 |

~~~sh
rtk proxy nice -n 19 env VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqseed.py
~~~
