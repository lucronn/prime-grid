# How much of a joint prime group would identify its prime?

For each of the [157,282 odd groups](grid_parallel_sqjointmarks.md),
the guaranteed prime p satisfies
\[
                    p>1.36\cdot 10^{192114380}.
\]
Thus each has at least **192,114,381 decimal digits**. There is no
corresponding guarantee of a feasible upper size.

A single ratio of coordinates could identify a prime in a specified
size range. For example, any p of at most 200 million digits could be
recovered from 83,048,203 bytes of ratio data. The group calculation
does not supply that ratio. If p has at most one billion digits,
then the square multiplier s has **more than \(10^{96057175}\)
decimal digits**, and the two coordinates together need over
\(10^{48028594}\) nonnegative ternary terms even allowing coefficients
up to a billion decimal digits. The two size caps are illustrative
choices. [Replay](grid_parallel_sqjointsize.py)

## A compact readout and its missing input

Put \(E=3^{201326595}\), \(T=2\cdot3^E\). A mark comes from
\(t^2+p s^2=T\), with t odd and signed one modulo three,
\(p=5\bmod24\), and \(\gcd(s,6)=1\). For \(b\le E\) the ratio
\[
                   z=t/s\bmod 3^b
       \quad\text{gives}\quad p=-z^2\bmod 3^b .
\]
For \(b=419180655\) this gives p itself if \(p<10^{200000000}\).
The ratio must belong to a single mark at the target E. The result
would still need a deterministic prime proof.

Even fixing t at arbitrary precision modulo \(2^a3^b\), with \(a\ge3\)
and \(b\ge1\), leaves **exactly eight choices of s for every p in
the stated congruence class**. Indeed \((T-t^2)/p\) is one modulo
eight and one modulo three. There are four square roots on the
binary side and two on the ternary side. This also holds for \(b>E\).

At every other prime q allow t to vary, preserving the above t
residues by CRT. If \(q\ne p\), the two sets of residues \(t^2\) and
\(T-p s^2\) each have size \((q+1)/2\), so they meet. The gradient of
the equation cannot vanish there since \(q\nmid T\). At p itself,
six is a square since \(p=5\bmod24\), and T is six times a square.
Set \(s=1\), compatible with the mark valuation condition, and solve
for the unit t. All solutions used here lift to every power.
Thus these local solvability requirements on the two coordinates
cannot supply a filter among primes \(5\bmod24\). The global class
order below imposes an additional constraint.

## A larger lower bound for p

The [ideal calculation](grid_parallel_sqjointmarks.md#removing-inherited-primes)
gives \(2E\mid h(-4p)\) for the guaranteed new primes. Set \(q=4p\).
The imaginary quadratic class number formula for the fundamental
discriminant \(-4p\) gives
\[
 h(-4p)=\frac{2\sqrt p}{\pi}L(1,\chi_{-4p}).
\]
For this primitive character, put \(U=\sqrt q(1+\log q)\).
Every initial character sum has absolute value at most U. In fact
Fourier inversion gives a factor \(1/\sqrt q\) from the primitive
Gauss sum. At each nonzero frequency r the geometric sum is at
most \(1/|\sin(\pi r/q)|\le q/(2\min(r,q-r))\), proving the bound
after summing the harmonic series.

Cut off L at \(A=\lceil U\rceil\). The even terms vanish and the odd
reciprocal sum is at most \(1+\tfrac12\log A\) by integral comparison.
Partial summation bounds the remainder by \(2U/A\). Since \(A\le2U\),
\[
 \frac{h(-4p)}{2E}\le
  \frac{\sqrt p}{\pi E}\left(3+\tfrac12\log(2U)\right).
\]
This increases with p. At \(1.36\cdot10^{192114380}\) it is below
0.997 by interval arithmetic, proving the stated lower bound.

At \(10^{192114381}\) the right hand side is below 2.71.
Consequently a guaranteed prime with the minimum digit count would
require **exactly \(h(-4p)=2E\)**, as \(h(-4p)/2\) is odd.
To see the parity, an ideal class of order dividing two has a
conjugation-invariant representative. If \(\bar I=\alpha I\) then
\(\alpha\bar\alpha=1\), so take \(\beta/\bar\beta=\alpha\) with
\(\beta=1+\alpha\) or \(\sqrt{-p}\) at \(\alpha=-1\).
The ideal \(\beta I\) is invariant. Inert factors and paired split
factors are principal, as is the ramified factor above p. Thus the
only nontrivial two-torsion is the ideal above two, nonprincipal
since norm two is impossible. If the class number were a multiple
of four, this element would be a square in the finite abelian class
group. With a representative of the square root of norm d prime
to p we would get \(u^2+p v^2=2d^2\), contrary to two being a
nonsquare modulo p. The factor above p can always be removed from
an integral representative because it is principal.

## Even the closest square leaves a huge complement

Let \(m=(E-1)/2,\ r=3^m,\ n=6r^2-t^2>0\). Replace t by its absolute
value. Use the fixed unit \(u=5+2\sqrt6\) and write
\[
 \beta=t+r\sqrt6=\alpha u^k,\qquad
 1\le\alpha<u,\quad 1\le k<E .
\]
Here \(\alpha\) is an algebraic integer of norm \(-n\), so its
conjugate has magnitude \(n/\alpha\). This reduction makes the
logarithmic height depend on the unknown **complement**. In the
real quadratic field, for absolute logarithmic height h,
\[
 2h(\alpha)\le\log u+\log n,\qquad
 2h(\lambda)\le\log u+\log n+\log 24<6+\log n,
 \qquad\lambda=\alpha/(2\sqrt6).
\]
Rationalizing the difference gives
\[
 0<|\lambda u^k3^{-m}-1|
 =\frac{n}{2\sqrt6\,r\beta}<\frac{n}{4\cdot3^E}.
\]

Use the real form of Matveev's lower bound for a nonzero product
difference \(\Lambda=\prod_{i=1}^d\gamma_i^{b_i}-1\), with positive
algebraic bases in a real field of degree D and \(B\ge\max|b_i|\).
For \(A_i\ge\max(Dh(\gamma_i),|\log\gamma_i|,0.16)\), a sufficient
bound is
\[
 \log|\Lambda|>
 -1.4\cdot30^{d+3}d^{4.5}D^2(1+\log D)(1+\log(dB))\prod_i A_i .
\]
[E. M. Matveev, *Izvestiya Mathematics* 64 (2000), 1217–1269](https://doi.org/10.1070/IM2000v064n06ABEH000314)

Take \(d=3,\ D=2,\ B=E\), with height bounds \(3,3,6+\log n\)
for \(u,3,\lambda\). Absorbing the first two bounds into the
constant gives less than \(10^{13}\). Set \(C=10^{13}(1+\log(3E))\).
Comparison with the previous upper bound gives
\[
        \log n>\frac{E\log3-6C}{1+C}.
\]
For \(n=p s^2\) and \(p<10^{1000000000}\), substitution gives
\(\log_{10}\log_{10}s>96057175.64\). Thus searching t at the very edge
of the sphere to get a manageable complement cannot reach such a p
with a manageable explicit s. This estimate holds for every positive
complement here independently of the distribution of marks.

## A separate elementary bound on sparse input

Write \(|t|\) and s as sums of R terms in total, each a coefficient
of absolute value at most \(H=10^{1000000000}\) times a nonnegative
power of three. Assume the same cap on p. For
\(R\le10^{48028594}\), put
\[
           G=\log_3((1+p)H^2 R^2)<6500000000.
\]

For **nonnegative coefficients**, expand the two squares. There are
at most \(R(R+1)/2\) distinct occupied exponents below E. Zero occurs
since t is a unit. Append E to the increasing list of exponents.
Between consecutive entries \(a<b\), the partial sum through a is
a positive multiple of \(3^b\) and at most \(3^{a+G}\).
This forces \(b-a\le G\) and then \(E\le R(R+1)G/2\).
Even at the allowed maximum R this covers less than 79% of E.

For **signed coefficients**, instead order the original occupied
exponents of the two coordinates together and append E. At consecutive
entries \(a<b\), truncate both coordinates through a. Their weighted
sum of squares is still positive since the truncated t is a unit.
It is divisible by \(3^b\) and at most \(3^{2a+G}\).
Starting at zero and iterating \(b\le2a+G\) gives
\(E\le(2^R-1)G\). This covers under 55% of E at \(R=319095070\),
so at least 319,095,071 signed terms are needed. These estimates
concern explicit sums. A recurrence can encode many terms.

## Direct controls

Factoring every odd-coordinate complement coprime to three reproduced
the original 157,282-cell digest after the inherited cells were removed.
The replay identified the prime from the unique odd factor exponent
when the divisor count is two modulo four, and checked both coordinates
against the cubing rule for every inherited prime.

| e | All marks | New marks | New with s=1 | New decoded by the ratio modulo \(3^e\) | Smallest new p |
|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 | 0 | 5 |
| 3 | 3 | 2 | 2 | 0 | 29 |
| 9 | 25 | 22 | 20 | 9 | 293 |
| 27 | 157,307 | 157,282 | 136,502 | 62,098 | 2,957 |

At e=27, \(t=205849,\ s=71717,\ p=2957\) gives
\(t/s=1064\bmod 3^8\), and \(-1064^2\bmod3^8=2957\).
The replay also checked 3,024 eight-root counts, 167 other local
tests, 303 exact Pell reductions through exponent 2,187, and reduced
form counts for every new prime through e=9.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_parallel_sqjointsize.py
~~~
