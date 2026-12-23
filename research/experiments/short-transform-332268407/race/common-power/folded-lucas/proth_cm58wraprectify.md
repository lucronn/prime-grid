# Counting the first prime factors with ordinary binomial residues

On the [quadratic inputs screened through \(2^{25}\)](proth_cm58band25.md),
let \(2^j=k\), \(j\ge26\), and assume no prime divisor through \(k/2\).
At this stage the exact cyclic coefficient difference below counts
the distinct prime divisors through \(k\). **One ordinary binomial
modulo \(n\)** decides whether the count is positive. The exact
integer count can be recovered deterministically from at most
three ordinary binomial residues. [Replay](proth_cm58wraprectify.py)

| Stage | Ordinary residues | Modulus |
|---|---:|---:|
| \(26\le j\le83\) | 3 | \(n^3\) |
| \(84\le j<4200\) | 2 | \(n^2\) |
| \(4200\le j\le166096435\) | 1 | \(n\) |

These are reductions of the readout. The binomial itself can
have index \(2^{166096435}\). The cost of computing the residues
is still open at that size. A reduced Proth semiprime below passes
the one-residue test if all prior stages are skipped.

## The cyclic statistic

With the [Gaussian polynomial](proth_cm58wrapgauss.md)
\(G_k=[w^k]\prod_{a=1}^{n-1}(1+wX^a)\), now over the integers,
use cyclic coefficients modulo \(X^n-1\) and put
\[
 B_k=([X^0]-[X^1])\bigl(1-(-1)^kG_k\bigr).
\]
Write \(J=\{p:p\mid n,\ p\le k,\ p\text{ prime}\}\),
\(c=|J|\), \(R=\prod_{p\in J}p\). Then \(B_k=c\) with any
multiplicities in \(n\). Indeed at a complex root of order
\(d\mid n\), the generating function for \((-1)^kG_k\) is
\((1-w^d)^{n/d}/(1-w)\). At \(d>k\) its coefficient is one.
Order one gets weight zero in the coefficient difference.
Every other \(d\le k\) is a prime \(p\in J\), and \(k<2p\).
The subtracted polynomial then takes value \(1-n/p\).
Fourier inversion contributes \((n/p)p/n=1\) since
\(\sum_{\operatorname{ord} z=p}(1-z^{-1})=p\).

## Ordinary power sums from a low-degree polynomial

Put
\[
 A(t)=(-1)^k\binom{tn-1}{k}=\prod_{a=1}^k(1-tn/a).
\]
At \(p^e\parallel n\), at most one denominator in the product
is divisible by \(p\), namely \(a=p\) when \(p\le k\). Thus
each coefficient of degree \(r\ge1\) has valuation at least
\(re-1\). In particular \(A(t)\bmod n^D\) has degree at most
\(D\) for \(D=1,2,3\). Clear only denominators prime to the
modulus after cancellation. The constant term is one. Use the
first \(D\) arguments in \(1,-1,2\), where
\(A(-1)=\binom{n+k}{k}\). Their values determine the polynomial
by interpolation because \(n\) is coprime to six.

Let \(E_j\) be the coefficient of \(t^j\) with the sign
\((-1)^j\) removed. Form the Newton sums
\[
 E_1,\qquad E_1^2-2E_2,\qquad E_1^3-3E_1 E_2+3E_3 .
\]
Take the least nonnegative residue of sum \(a\) modulo \(n^a\).
The result is exactly
\[
                  F_a=\sum_{p\in J}(n/p)^a .
\]
Indeed the rational sum before reduction is
\(\sum_{b\le k}(n/b)^a\), and all terms except the displayed
ones vanish modulo every prime power of \(n^a\). The displayed
sum lies below \(n^a\), since
\(c\le\lfloor332192870/25\rfloor<2^{25}<p\).
In particular
\[
 F_1=(1-A(1))\bmod n,\qquad
 F_2=(1-A(1)A(-1))\bmod n^2,\qquad
 R=n/\gcd(n,F_1).
\]
For the last identity, \(F_1=(n/R)\sum_{p\in J}R/p\)
and the inner sum is coprime to \(R\). Thus \(F_1=0\)
exactly at an empty stage. The argument specializes the
[earlier harmonic test](proth_eta_harmonic.md) to one multiple
of each crossing prime, and recovers higher powers as well.

## The count modulo 576

Every \(n/p\) is odd, so \(c=F_1\bmod2\).
For two or three moments one has more precision.
Each \((n/p)^2\) is one modulo 24. In the product all terms
with two corrections vanish modulo \(24^2\), giving
\[
   1+F_2-c\equiv\prod_{p\in J}(n/p)^2
           =n^{2c}R^{-2}
           \equiv (1+c(n^2-1))R^{-2}\pmod{576}.
\]
This determines \(c\bmod576\) since \(1+(n^2-1)R^{-2}\)
is one modulo 24.

## Rounding from three, two or one moments

Set \(x_p=k/p\in[1,2]\). For any polynomial
\(P_D(x)=\sum_{a=0}^D b_a x^a\) with
\(|P_D(x)-\log x|\le\epsilon\) on this interval, use
\[
  \widehat c=\frac{\log R+
        \sum_{a=1}^D b_a(k/n)^aF_a}{j\log2-b_0}.
\]
Since \(\sum_p\log x_p=c\log k-\log R\),
the absolute error is at most \(c\epsilon/(j\log2-b_0)\).
All logarithms here are natural.

Write \(r=3-2\sqrt2\), \(t=2x-3\), and \(T_a(\cos\theta)=
\cos(a\theta)\). Take
\[
 P_D(x)=-\log(4r)+
       2\sum_{a=1}^D(-1)^{a+1}r^a T_a(t)/a,\qquad
 \epsilon=\frac{2r^{D+1}}{(D+1)(1-r)} .
\]
This follows from \(x=(1+2rt+r^2)/(4r)\) by expanding
\(2\operatorname{Re}\log(1+r e^{i\theta})\) and bounding
the omitted terms geometrically. The replay checks the following
outward bounds with ball arithmetic and rational comparisons.

| \(D\) | Lowest \(j\) | Upper bound on \(c\) | \(\epsilon\) below | \(-b_0\) above | Count error below |
|---:|---:|---:|---:|---:|---:|
| 3 | 26 | 10,614,000 | 0.00052302 | 1.486 | 284.588 |
| 3 | 29 | 11,864,031 | 0.00052302 | 1.486 | 287.462 |
| 2 | 84 | 4,002,323 | 0.004065 | 1.153 | 274.020 |
| 1 | 4200 | 79,112 | 0.035534 | 0.652 | 0.966 |

For the last three bounds use \(c\le\lfloor332192870/(j-1)\rfloor\).
For \(j=26,27,28\), the interval has length at most \(2^{27}\).
All its relevant primes split since \(n=1+58S^2\) and
\((58S)^2=-58\bmod p\). Thus they lie in the 56 invertible
classes modulo 232 with \((-2/p)(p/29)=1\). Put
\(V=\{3,5,7,11,13,17,19,23\}\). Inclusion-exclusion in each
class, with error at most one per term, gives
\[
 c\le\frac{56\cdot 2^{27}}{232}
         \prod_{q\in V}(1-1/q)+56\cdot2^8 <10\,614\,000 .
\]
The first three count errors are below half of 576 and the
last below half of two. Rounding to the nearest member of the
known residue class recovers the exact integer, using interval
arithmetic and increasing precision if needed.

## Skipping ahead can miss a composite

At \(u=21,\ i=13086,\ s=3073+6i\), the Proth number
\[
    n=1+58(2^u s)^2=79\cdot21494331401145893197487
\]
has \(F_1=n/79\) at \(k=128\). At \(k=2^{41}\), the first
power of two above its square root,
\(\binom{n-1}{k}=1\bmod n\). The replay checks this by Lucas'
theorem modulo 79. The other prime exceeds \(k\), so its
congruence follows directly. The earlier stage is necessary
for this input.

## Checks

The replay compared 5,460 small stages with direct factorizations,
including 214 that encountered a repeated factor and 162 with
several distinct crossing factors. It verified the ordinary
residues at all three precisions and checked the cyclic statistic
on 84 stages by direct subset counting. Separate decoder controls
formed moments from known lists of 576 and 1,153 split primes
above \(2^{25}\), including a repeated prime in the input. Two
further arithmetic controls exercised the smaller degrees. These
large-list checks start with known moments.

The final nice-19 single-thread replay used 0.59 CPU seconds,
0.62 elapsed and 34,521,088 peak resident bytes. Pilots were
additional. No GPU or Colab use.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58wraprectify.py
~~~
