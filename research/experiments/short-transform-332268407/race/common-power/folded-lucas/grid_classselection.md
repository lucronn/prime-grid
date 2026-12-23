# How much of Euler's prime-rich pattern survives a sieve?

Euler's \(x^2+x+41\) supplied 7,709 primes on 32,768 consecutive
inputs. Replacing 41 by 3 gave 1,179. After removing multiples of
primes through 4,096, the respective prime fractions were **52.58%**
and **52.92%**. [Replay](grid_classselection.py)

At prize size, an unconditional finite sieve bounds the actual prime
fraction among screened positions for a class of quadratic
polynomials. It covers the nine imaginary quadratic fields of class
number one, including the field behind Euler's example. On the
explicit Proth family below the bound is **less than 0.96 prime per
million survivors**. Uniform independent draws therefore need at
least **722,028** trials to reach 50%. A separate local-density
model estimates about **5.88 million**.

## A 100,000,001-digit family

Let
\[
 m=166096412,\quad a=83048196,\qquad
 N(t)=1+163\cdot2^m t^2,\quad 2^a\le t<3\cdot2^{a-1},
 \quad t=1\bmod6 .
\]
Every label has exactly 100,000,001 decimal digits by interval
logarithms. Each is \(1^2+163(2^{m/2}t)^2\), with
\(163t^2<2^m\). Since \(N=5\bmod12\), quadratic reciprocity and
Proth's theorem give the exact test
\[
 N\text{ prime}\quad\Longleftrightarrow\quad
 3^{(N-1)/2}=-1\bmod N.
\]
Indeed the congruence forces the order of 3 at any prime divisor
to be divisible by \(2^m>\sqrt N\). In the parameter \(j=(t-1)/6\)
the discriminant is \(-163\) times a square and the only exceptional
primes identified below are 2, 3 and 163. The interval has over
\(2^{82010000}\) consecutive j.

## A bound on actual fractions

Write \(F(x)=Ax^2+bx+c\), with integral coefficients, \(A>0\),
and \(b^2-4Ac=D f^2\) for a positive integer f and
\[
 D\in\{-3,-4,-7,-8,-11,-19,-43,-67,-163\}.
\]
This includes restrictions of binary forms to affine lines since
substituting \((u,v)=(u_0,v_0)+x(u_1,v_1)\) multiplies the
discriminant by \((u_0v_1-u_1v_0)^2\). Let \(B=2^{22}\).
Use any interval of \(T\ge2^{82010000}\) consecutive inputs with
all values above \(10^{100000000}\), and assume at least one value
is coprime to every prime through B. Among these survivors the
prime fraction is bounded as follows.

| Condition | Upper bound |
|---|---:|
| Every prime dividing \(Af\) is at most B | \(9.6\cdot10^{-7}\) |
| \(Af<2^{2^{31}}\) | \(2.05\cdot10^{-6}\) |

The measure is uniform over the surviving inputs. A mixture of
these sampling laws has the same upper bound. Shorter windows
and further selection within a window require separate analysis.
The [earlier polynomial bound](construction_short.md) controls
local multipliers over many more degrees and fields.

### The Selberg square

Let \(\rho(p)\) count roots of F modulo p. For \(p\le B\) the
survivor assumption gives \(\rho(p)<p\), so F is nonzero modulo p
and has at most two roots.

Put \(V=\prod_{p\le B}(1-\rho(p)/p)\). Counting each allowed
residue through a full primorial by the Chinese remainder theorem
gives \(TV(1+\epsilon)\) survivors, with
\(|\epsilon|\le\prod_{p\le B}p/T<2^{-500}\). Here
\(V\ge\tfrac12\prod_{n=3}^B(1-2/n)=1/(B(B-1))\).
If the coefficients share a factor greater than one, a prime value
must equal that factor, which occurs at most twice. The survivor
count already gives both bounds in that case. Henceforth take F
primitive, so \(\rho(p)\le2\) for all primes.

Use
\[
 z=2^{41000000},\qquad Z=zB^{200},\qquad
 g(p)=\rho(p)/(p-\rho(p)),\qquad G(Z)=\sum_{d\le Z}g(d),
\]
where g is multiplicative on squarefree numbers and zero elsewhere.
Use the [Selberg upper weights](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)
with \(\alpha(p)=\rho(p)/p\), omitting primes with no roots. Since
every prime label exceeds Z, the prime count divided by T is at most
\[
 \frac1{G(Z)}+\frac{Z^2(1+\log Z)^2}{T}.
\]
Indeed each pair d,e in the square has absolute weight at most
one. The counting error for divisibility by their least common
multiple is at most \(\rho([d,e])\le\tau(d)\tau(e)\) by CRT,
and \(\sum_{d\le Z}\tau(d)\le Z(1+\log Z)\). The additive error
is below \(2^{-600}\).

Write \(G_{>B}(z)\) for the sum restricted to primes above B.
Multiply each of its indices by a product of at most 200 distinct
primes through B. All resulting indices are distinct and at most Z.
In the full small-prime sum \(\prod_{p\le B}(1+g(p))=1/V\),
the normalized weights describe independent Bernoulli choices
with probabilities \(\rho(p)/p\). Their sum of probabilities is
at most \(2\log M(B)<7\) for
\(M(B)=\prod_{p\le B}(1-1/p)^{-1}\).
The chance of choosing at least 201 primes is at most
\(7^{201}/201!<2^{-500}\) by counting subsets. Consequently
\[
 G(Z)\ge(1-2^{-500})G_{>B}(z)/V .
\]

### Counting the remaining split primes

Let \(\chi=(D/\cdot)\), \(L=L(1,\chi)\),
\(H=\prod_{p\le B}(1-\chi(p)/p)^{-1}\), and
\(r(n)=\sum_{d\mid n}\chi(d)\ge0\).
The replay evaluates all nine characters, using the odd primitive
character formula
\[
 L=-\frac{\pi}{|D|^{3/2}}\sum_{i=1}^{|D|}i\chi(i).
\]
It gives \(L>0.24,\ 0.999<H/L<1.001,\ 27<M(B)<27.17\).
For each finite product the primes below \(2^{14}\) are accumulated
exactly as numerator and denominator. In the remaining logarithms
replace \(-\log(1-u/p)\) by \(u/p\) for \(u=1\) or \(\chi(p)\).
The error is at most \(1/(2p(p-1))\) per term. Rounding each
reciprocal down in units of \(2^{-40}\) is also included.

The summatory function \(R(t)=\sum_{n\le t}r(n)\) satisfies
\(R(t)\ge tL-2\sqrt{2|D|t}\) for \(t\ge2|D|\).
Split the divisor sum at \(u=\sqrt{2|D|t}\). Replacing the first
floors costs at most u. The rest costs at most \(|D|t/u\) by
summing over the complementary divisor and bounding each character
interval by one period. The omitted tail of \(tL\) has the same
bound by partial summation. Integrating \(R(t)/t^2\) from \(2|D|\)
to z gives
\[
 \sum_{n\le z} r(n)/n\ \ge\ L\log z-100,
\]
using \(L\le 2+\log|D|\) from a first period and a bounded tail.

For \(p>B\) with \(p\nmid Af\), the number of roots is
\(1+\chi(p)\). At a split prime, grouping all positive powers
of p by their support gives weight
\((1-1/p)^{-2}-1\le2/(p-2)=g(p)\). Inert primes contribute at
most \(\prod_{p>B}(1-p^{-2})^{-1}\le(1-1/B)^{-1}\) altogether.
Allow unrestricted powers of small primes for a factor \(M(B)H\)
and of exceptional large primes for a factor at most
\(J=\prod_{p>B,\ p\mid Af}(1-1/p)^{-2}\).
The remaining squarefree support is at most z. Hence
\[
 G_{>B}(z)\ge\frac{(L\log z-100)(1-1/B)}{M(B) H J}.
\]
Combining the bounds gives the first row for \(J=1\).
For the second take \(Y=2^{31}\). The large prime divisors above Y
number at most \(2^{31}/31\). Therefore
\[
 J\le\left(\frac{e^\gamma(\log Y+0.2/\log Y)}{M(B)}\right)^2
        \exp\left(\frac{2\cdot2^{31}}{31(Y-1)}\right)<2.13 .
\]
[Explicit Mertens bound, Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

## Local prediction and reduced checks

For the Proth family the Bateman–Horn estimate per screened label is
\[
 \frac{M(B)}{\log N}\prod_{p>B}(1-\chi(p)/(p-1))
   =\frac{M(B)H}{L\log N}e^\delta,\qquad
 |\delta|\le1/(B-1).
\]
Dividing each factor by \(1-\chi(p)/p\) gives
\(1-\chi(p)/((p-1)(p-\chi(p)))\). The absolute log is bounded by
\(1/(p(p-2))\), and summing over integers gives the stated error.
This gives about \(1.18\cdot10^{-7}\) per survivor. Turning the
estimate into a median trial count assumes independent draws.

The first six rows use \(x^2+x+(d+1)/4\) at
\(2^{20}\le x<2^{20}+2^{15}\). The other six use
\(1+d2^{48}t^2\) at \(2^{18}\le t<3\cdot2^{17},\ t=1\bmod6\).
A gcd with the product of primes through 4,096 screens each value.
FLINT checked primality on all survivors. The Proth rows also
passed an independent comparison of every survivor with the
base-three test.

| Family | d | Inputs | Prime | Survivors | Prime % before | Prime % after |
|---|---:|---:|---:|---:|---:|---:|
| Euler | 3 | 32,768 | 2,625 | 4,977 | 8.011 | 52.743 |
| Euler | 11 | 32,768 | 1,179 | 2,228 | 3.598 | 52.917 |
| Euler | 19 | 32,768 | 2,222 | 4,129 | 6.781 | 53.814 |
| Euler | 43 | 32,768 | 3,892 | 7,192 | 11.877 | 54.116 |
| Euler | 67 | 32,768 | 5,003 | 9,188 | 15.268 | 54.451 |
| Euler | 163 | 32,768 | 7,709 | 14,663 | 23.526 | 52.575 |
| Proth | 1 | 21,845 | 1,024 | 4,011 | 4.688 | 25.530 |
| Proth | 7 | 21,845 | 1,600 | 6,820 | 7.324 | 23.460 |
| Proth | 19 | 21,845 | 699 | 2,945 | 3.200 | 23.735 |
| Proth | 43 | 21,845 | 1,161 | 4,892 | 5.315 | 23.733 |
| Proth | 67 | 21,845 | 1,468 | 6,279 | 6.720 | 23.380 |
| Proth | 163 | 21,845 | 2,304 | 9,835 | 10.547 | 23.427 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_classselection.py
~~~

