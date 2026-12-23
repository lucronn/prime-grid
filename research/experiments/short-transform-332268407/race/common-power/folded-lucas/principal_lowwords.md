# A limit on sharing the prime and divisor-parity calculation

Use \(W=2^{332192807},\ T=2^{26}\) and the
[4,798,529 eligible multipliers](principal_onenorm.md)
\(k_i=2+3t_i,\ 0\le t_i<T\). Suppose a calculation accepts a varying
low word \(0<a<W,\ a=1\bmod24\) and returns all the answers at
\(a+Wk_i\). Two possible answers are the primality bit and
\(\tau(a+Wk_i)/2\bmod2\). The second is the first-stage screen
in the [two-theta test](principal_squaregap.md).

For **each** eligible column i, more than
\[
       0.017\,W/\log W
\]
distinct low words give a prime in that column and integers of the
form neither prime nor prime times a square in every other column.
Both answer matrices thus contain a full identity matrix, over any
field. Even restricting to \(a=1\bmod192\) gives more than
\(0.002\,W/(8\log W)\) such witnesses per column.

This tests sharing across low words. The prize list needs only the
single row \(a=1\), so a method specialized to that row remains open.
The witnesses are existence results with varying offsets. They do
not identify an individual prime.

[Interval arithmetic and small controls](principal_lowwords.py)

## Consequence for linear algorithms

If each answer row is a linear combination of d fixed rows, then
\(d\ge4,798,529\) for correctness on all the low words. This includes
a product of digit matrices with a d-dimensional intermediate state
after consuming the low bits. A subspace of dimension d contains at
most d different coordinate vectors. Because the sets of witness
words above are disjoint, for \(d<4,798,529\) the fraction of
incorrect whole rows among \(a=1\bmod24\) is at least
\[
       \frac{24\cdot0.017(4798529-d)}{\log W}\,
       \frac{W}{W+24}.
\]
For example it exceeds 0.84% at width 1,024. This concerns exact
row recovery, including errors in just one position.

## Counting possible diagonal primes

Write \(L=\log W,\ c=1\) or 8 and take \(a=1\bmod24c\).
A prime \(q=a+Wk_i\) lies in the interval \([Wk_i,W(k_i+1))\)
and one reduced class modulo \(24c\). In either case
\(q=17\bmod24\). At these endpoints the explicit error in the sum
of logarithms of primes in that class is at most
\(x/(840\log x)\). This is Theorem 1.2 with (1.10) and (1.11),
for moduli at most 10,000 and \(x\ge8\cdot10^9\).
[Bennett, Martin, O'Bryant and Rechnitzer](https://arxiv.org/pdf/1802.00085#page=5)

In units of \(W/(cL)\), the number of possible primes exceeds
\[
    \left(\frac18-\frac{c(6T-1)}{840L}\right)
             \frac L{L+\log(3T)} .
\]
This exceeds 0.12291 and 0.10834, respectively. Every off-diagonal
number has the same residue modulo 24. It is nonsquare. If its
divisor-pair count is odd, it has exactly one prime to an odd
exponent. Thus it suffices to exclude \(q+h=\ell^2 p'\) with
\(h=W(k_j-k_i)\ne0\), \(p'\) prime and \((\ell,6)=1\).
This includes \(\ell=1\).

## A uniform bound for each other column

For \(\ell>L^3\) the divisibility by \(\ell^2\) alone allows at most
\(W/(L^3-1)+\sqrt{3TW}\) possibilities in total for the given h.
For smaller \(\ell\), we may assume \((\ell,h)=1\) since q is prime
and larger than \(\ell\). Use the unique residue of q modulo
\(24c\ell^2\) satisfying both congruences and write q as a linear
polynomial of the progression index. Both q and
\(p'=(q+h)/\ell^2\) are linear and larger than \(D=W^{0.499}\).

At primes \(r\ge5\) the product has \(\rho(r)=1\) root when
\(r\mid h\ell\) and two otherwise. At \(r\mid\ell\) only the second
linear polynomial varies modulo r. At 2 and 3 put \(\rho=0\).
Define the squarefree-supported multiplicative g by
\(g(r)=\rho(r)/(r-\rho(r))\), and \(G=\sum_{d\le D}g(d)\).
The elementary upper-bound sieve gives
\[
 \#\{q,p'\text{ both prime}\}
 \le \frac{W}{24c\ell^2G}+D^2(1+\log D)^2 .
\]
Indeed the [Selberg weights and diagonal identity](proth_diffusion_fareythin.md)
apply with \(\alpha(d)=\rho(d)/d\). The exact residue count at
\([d,e]\) has rounding error at most \(\rho([d,e])\le\tau(d)\tau(e)\).
The weights have magnitude at most one and
\(\sum_{d\le D}\tau(d)\le D(1+\log D)\).

Put \(J(v)=\prod_{r\mid v,r\ge5}r/(r-1)\) over primes. We show
\(G\ge0.999\log^2 D/(18J(h\ell))\). Write g as the Dirichlet
convolution of \(\tau(d)/d\) with a correction sequence u. Its local
generating polynomials are
\((1-X/r)^2(1+g(r)X)\). Consequently
\[
 C=\sum u(d)=\prod_r\frac{(1-1/r)^2}{1-\rho(r)/r}
     \ \ge\ \frac1{9J(h\ell)}.
\]
The product of primes at least five dividing \(h\ell\) is below
\(TL^3\), smaller than the product of the first 22 primes from five.
Bounding by those 22 primes gives \(J(h\ell)<2.75\),
\(\sum1/r<0.96,\ \sum(\log r)/r<2.61\) on that finite support.

For \(\rho=1\) the absolute sum of the nonconstant coefficients of
the local polynomial is \(1/r+2/(r^2(r-1))\le1.1/r\).
For \(\rho=2\) it is \((7r+4)/(r^2(r-2))\le13/r^2\).
Summing \(1/r^2\) and \(\log r/r^2\) even over all odd integers
from five gives upper bounds 0.14 and 0.326 by integration.
The absolute factors at 2 and 3 multiply to four. Thus with
\(A=\sum|u(d)|,\ B=\sum |u(d)|\log d\) we have
\[
 A\le4\exp(1.1\cdot0.96+13\cdot0.14)<72,\qquad
 B/A\le3+3.3\cdot2.61+39\cdot0.326<25.
\]
For \(U\ge1\), the sum of \(\tau(d)/d\) through U differs from
\(\tfrac12\log^2 U\) by between 0 and \(1+2\log U\), by summing
harmonic numbers over the first divisor. Convolution then gives
\[
 |G-\tfrac12 C\log^2D|
 \le A(1+2\log D)+B\log D<2000\log D.
\]
Here the terms \(d>D\) of the main term are covered by
\((\log D)\log d\) as well. Since \(\log D=0.499L\), this proves
the asserted lower bound.

The leading sieve term is therefore at most
\(3.02 J(h)J(\ell) W/(c\ell^2 L^2)\).
The sum of \(J(\ell)/\ell^2\) over \((\ell,6)=1\) is
\[
 \frac{\pi^2}{9}\prod_{r\ge5\ {\rm prime}}
        \left(1+\frac1{r^2(r-1)}\right)<1.12 .
\]
For the tail after five, bound the log by
\((7/6)(1/343+1/196)\) using all integers from seven.

## Summing over the actual multiplier range

Fix i and let \(s=4798529-1\). Expanding \(J(h)^{17}-1\)
over squarefree divisors r of \(t_j-t_i\), at most \(T/r\) other
labels occur for each r, by adding the two available interval
lengths. Thus
\[
 \frac1s\sum_{j\ne i}J(W(k_j-k_i))^{17}
 \le 1+\frac Ts\left[
 \prod_{p\ge5\ {\rm prime}}\left(1+\frac{(p/(p-1))^{17}-1}p\right)-1
 \right] < 1.5^{17}.
\]
The code bounds the log of the product beyond 500 by
\(17\exp(17/500)/499\), by the mean value inequality and integration.
The ordinary mean is below 1.5 by the power mean inequality.

In units of \(W/(cL)\), the combined leading loss is at most
\(3.02\cdot1.12\cdot1.5s/L<0.10574\).
The code checks the sum of all remaining errors, bounded in those units by
\[
 cs\left[L^4(1+\log D)^2 W^{-0.002}
   +\frac L{L^3-1}+L\sqrt{3T/W}\right].
\]
Subtracting gives margins above 0.01718 and 0.00261. This proof
uses only the number of distinct eligible labels and their range.

The replay uses 160-bit interval arithmetic and four exact rational
checks of the sieve weights. Literal low-word searches with 8, 12
and 16 columns found respectively 71, 108 and 285 witness rows.
FLINT independently checked the prime and parity identities on
one complete square submatrix per case.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_lowwords.py
~~~
