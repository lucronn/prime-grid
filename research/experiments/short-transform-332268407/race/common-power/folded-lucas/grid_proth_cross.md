# A shared Proth test from collisions of two sums

A single integer depending on a power of two D detects every prime
\(n=1+2Dk<(D-1)^2\) with positive k. The proof uses the pigeonhole
principle and needs no preliminary sieve. At the prize scale it covers
all \(2^{26}\) original inputs. An implementation reducing the polynomial
coefficients modulo a batch product took 23.088 ms for 42 small inputs,
against 0.0121 ms for separate Proth tests. The full integer is too
large to construct.

[Replay](grid_proth_cross.py) · [Earlier Wendt determinant](principal_wendt.md) · [Binomial sums](grid_proth_oddchannels.md)

## Why the collisions detect primes

Let \(D=2^r\) with \(r\ge2\), \(d=D/2\), and take a primitive D-th root
\(\zeta\) over the complex numbers. Define
\[
 A_j=(1-\zeta^j)^D,\qquad
 C_D=\prod_{1\le i<j\le d}(A_i+A_j).
\]
The inverse pair \(j,D-j\) gives the same value. Thus the Galois
group permutes the list of A's and the product is a rational integer.
For a prime q dividing n, reduce the roots in an algebraic closure of
\(\mathbf F_q\). The order D persists since q is odd and
\(\zeta^{D/2}=-1\). Write \(H=\langle\zeta\rangle\) and choose x
with \(x^2=\zeta\). Then
\[
 q\mid C_D \quad\Longleftrightarrow\quad
 (a,b)\longmapsto a+xb\quad\hbox{has a collision on } H^2.
\]
Indeed, \(a+xb=c+xe\) for distinct ordered pairs requires \(a\ne c\)
and \(b\ne e\). It gives
\[
 \frac{1-c/a}{1-b/e}=xe/a\in xH .
\]
Taking D-th powers gives a pair of opposite A values. Inverse
identification cannot merge that pair since the A's are nonzero and q
is odd. Conversely, if \(u,v\in H\setminus\{1\}\) give opposite values,
then \((1-u)/(1-v)=xw\) for some \(w\in H\). Thus \(1+xwv=u+xw\).

If n is prime, the field \(\mathbf F_n\) contains x since \(2D\mid n-1\).
The map has \(D^2>n\) inputs, forcing a collision. If n is composite,
every prime q dividing n satisfies \(q\ne\pm1\bmod D\). Otherwise
\(n/q\) would have the same residue as q and both would be at least
\(D-1\). Some power of q is then \(1+D\bmod 2D\). For \(q=1\bmod4\)
start with q, and for \(q=3\bmod4\) start with \(q^2\). The initial
valuation of the difference from one is at most r. Each further
squaring increases it by one until it reaches r. Hence a Frobenius
power fixes H and sends x to \(-x\). Applying it to a collision and
subtracting forces \(b=e\) and \(a=c\). Consequently
\[
 \gcd(n,C_D)=
 \begin{cases} n& n\text{ prime},\\1& n\text{ composite}.\end{cases}
\]
For the [original family](proth_eta.md), take
\(n=1+(2+3t)2^{332192807}\), \(0\le t<2^{26}\),
\(r=166096418\). Then \(2D\mid n-1\) and
\(n<3D^2/8<(D-1)^2\). The proof applies also to overlapping batches
and to inputs sharing a divisor.

## Folding the product

Put \(P(T)=\prod_{j=1}^d(T-A_j)=E(T^2)+T O(T^2)\). Inversion,
discarding the diagonal, and interchanging i and j leave
\(D(D-2)/8\) factors in \(C_D\). A still smaller representation is
\[
 |C_D|=|\operatorname{Res}(E,O)|.
\]
In fact \(\operatorname{Res}(P(T),P(-T))=2^dP(0) C_D^2\)
by pairing the terms directly. At a root a of P,
\(P(-a)=-2a O(a^2)\), so canceling \(2^dP(0)\) gives
\(C_D^2=\operatorname{Res}(P(T),O(T^2))\). Evaluating at the two
square roots of each root of O gives \(\operatorname{Res}(E,O)^2\),
including the leading coefficient because \(\deg P=2\deg E\).

To compute P, first form the polynomials with roots
\(S_j=2-\zeta^j-\zeta^{-j}\) separately for even and odd j.
At D = 4 these polynomials are \(T-4\) and \(T-2\). Doubling D
replaces the even polynomial by their product. The odd one Q becomes
\(Q^2-2\), by the double-angle identity for cosine. Since
\(A_j=(-1)^j S_j^d\), square the roots \(r-1\) times. A monic
polynomial \(U(T^2)+T V(T^2)\) of degree m maps under root squaring
to \((-1)^m(U(T)^2-T V(T)^2)\). Negate the odd-indexed roots and
multiply the two polynomials. The largest degree in the final
resultant is \(D/4\).

All coefficient operations can use residues modulo a chosen batch
product. The replay takes integer representatives of the reduced E
and O for the last resultant. Since E stays monic, a drop in the
degree of O under reduction preserves the resultant modulo the
batch product. Each input is tested by divisibility of that one
integer.

## Exact size after removing powers of two

For \(e_j=v_2(j)\) we have \(v_2(1-\zeta^j)=2^{e_j+1}/D\), since
the \(2^{r-e_j}\)-th cyclotomic polynomial shifted by one is
Eisenstein at 2. Thus \(v_2(A_j)=2^{e_j+1}\). If \(e_i=e_j=e\),
then \(U=(1-\zeta^i)/(1-\zeta^j)\) satisfies
\(v_2(U-1)\ge 2^{e+1}/D\) because \(2^{e+1}\mid i-j\).
Each squaring increases a positive valuation t of the difference
from one to at least \(\min(2t,1+t)\). Consequently
\(v_2(U^D-1)\ge2\) and \(v_2(U^D+1)=1\). This gives
\[
 v_2(A_i+A_j)=2^{1+\min(e_i,e_j)}+[e_i=e_j].
\]
Summing over pairs using \(d/2^e\) indices divisible by \(2^e\),
\[
 v_2(C_D)=2\binom d2+
 \sum_{e=1}^{r-1}(2^e+1)\binom{d/2^e}2
 =\frac{5D^2-(3r+9)D+4}{12}.
\]

Set \(b_j=2\sin(\pi j/D)\), so \(A_j=(-1)^j b_j^D\).
For \(i<j\), \(b_i/b_j\le\cos(\pi/D)\) by the sine subtraction
formula. Hence
\[
 1/D\le 1-\exp(-\pi^2/(2D))\le |A_i+A_j|/b_j^D\le 2.
\]
The lower bound follows from \(\cos t\le\exp(-t^2/2)\) here and
\(\exp(z)\ge1+z\). Also \(\sum_{j=1}^d\log_2 b_j=\log_2(2D)/2\)
by evaluating \((T^D-1)/(T-1)\) at one. Each
\((j-D/6)\log_2 b_j\) is nonnegative. For \(j\ge D/3\) it is
at least \((D/6)\log_2\sqrt3\). Thus for \(D\ge256\),
\[
 \log_2\left|C_D/2^{v_2(C_D)}\right|
 \ge \frac{\log_2\sqrt3}{36}D^3-
       D^2\left(\frac r8+\frac5{12}\right)>D^3/64.
\]
An upper bound of \(D^2(D+1)/8\) follows from \(b_j\le2\).

For exact rational expressions with inputs of at most 332,192,835
bits, let B bound the binary log of each absolute numerator and
denominator, using 1 for zero. One layer of binary arithmetic with
addition, subtraction, multiplication and division raises B to
at most \(2B+1\). Initially \(B+1<2^{29}\), so constructing the
odd part exactly requires at least \(3r-34=498,289,220\) such layers
at prize size. This bound applies to the exact integer. Modular
methods can avoid that height. The implemented modular method
requires polynomials of exponential degree in r.

There is also a limit to pruning by counting alone. If a subset of K
unordered index pairs is retained, each point of \(H^2\) has at most
\(8K\) potential neighbors, from assigning i and j to coordinates and
choosing signs independently. A greedy coloring with \(8K+1\)
colors can avoid every retained edge. A pigeonhole proof relying only
on the number n of output values thus needs at least
\(\lceil n/8\rceil\) pairs. A stronger proof could exploit the
arithmetic of the particular map.

## Reduced checks and timings

For \(D=4,8,16,32,64,128\) the odd parts had 2, 26, 265, 2,327,
19,416 and 158,355 bits. The replay checked the valuation and
squared resultant identity at each size. For every
\(1<n<(D-1)^2\) with \(n=1\bmod 2D\), the exact and reduced tests
agreed with FLINT on all 30 primes and 84 composites. At every
prime the replay enumerated the original sums and checked the
polynomial against the individual field roots.

For timing, restrict to \(n=17\bmod24\) so the Jacobi symbol of 3 is
negative and a single base-3 Proth test is decisive. The condition
\(n<(D-1)^2\) ensures that the power of two in \(n-1\) exceeds the
odd part. Each row reports median CPU microseconds over seven
interleaved rounds on one low-priority thread. Both methods receive
the same list and return a flag per input. The shared time includes
forming the batch product, computing the polynomial, taking the
integer resultant of reduced coefficients and reading out the flags.

| D | Inputs | Primes | Shared µs | Individual µs | Time ratio |
|---:|---:|---:|---:|---:|---:|
| 32 | 5 | 3 | 26.533 | 0.670 | 39.6 |
| 64 | 10 | 4 | 179.375 | 1.905 | 94.1 |
| 128 | 21 | 7 | 2,277 | 4.410 | 516.3 |
| 256 | 42 | 12 | 23,088 | 12.128 | 1,903.7 |

The complete reduced replay used 0.56 CPU seconds. These are
small-input measurements. The degree bound already rules out a
dense implementation on the prize family.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_proth_cross.py
~~~
