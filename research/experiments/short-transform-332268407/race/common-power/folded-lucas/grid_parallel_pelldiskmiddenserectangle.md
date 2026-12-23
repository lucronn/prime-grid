# One fixed-base prime product on a grid of 67,108,864 numbers

The two coordinates control the powers of two and three in each
candidate's predecessor. Trial division excluded **54,885,872** positions
and a common exponent divisor excluded **423,304** more. That leaves
**11,799,688** unresolved. The two passes agreed on the full mask.

The gcd below specifies the exact product of all prime entries using
two recurrences of 32,765 steps each after a common initial power.
It needs no list of the numbers in its definition. One 31-bit residue
of this gcd would locate a singleton anywhere on the grid. Producing
the residue efficiently remains open. The faster of two direct group
implementations still took about 24 times the CPU time of separate
tests on the 12 by 12 example.

[Code and full screen](grid_parallel_pelldiskmiddenserectangle.py) ·
[Earlier one-axis selector](grid_heritage_selector.md) ·
[Squarefree order selector](proth_divisor_order.md) ·
[Two-dimensional power test](grid_eisenstein_slice.md)

## The screen

Choose \(A=166096406,\ B=104795165,\ D=2^A3^B,\ s=8192\), with
\[
 n_{ij}=1+D\,16^i81^j,\qquad 0\le i,j<s .
\]
The exponents uniquely determine the address. Interval logarithms put
the numbers between 100,000,001 and 100,025,497 digits. The endpoint
values of \(\log_{10}(n-1)\) are between 100000000.99133 and
100025496.33891, far enough from the next integers at both ends.

Each number has the form \(1+3t^2\), for
\(t=2^{A/2+2i}3^{(B-1)/2+2j}\). Any prime divisor p exceeds three
and has a square root of minus three, so \(p=1\bmod3\).
For each such prime through 8,192, the first pass tabulates columns
by \(16^i\bmod p\) and clears the entire set matching
\(-D^{-1}81^{-j}\) in each row. The second pass visits all primes
from five through the bound, tabulates inverse powers of 16 and
compares against \(-D81^j\). Exactly 345 primes hit the grid.
Both methods left 12,222,992 positions.

An odd prime dividing both \(A+4i\) and \(B+4j\) makes the label
a sum \(1+c^\ell\) divisible by \(1+c\). One calculation factors
the column exponents, groups columns by each odd prime and removes
the matching row progressions. The other factors the row exponents
and removes the matching columns. Both left 11,799,688 positions.
The SHA-256 digest with j increasing and column zero at the low bit
of the first byte of each row is

~~~text
a49a5cec3dfa6e32cba5dc28a1eef90765d3fb065fedf00a070aa43a0eb55ca9
~~~

These exclusions preserve any prime in this rectangle. They do not
establish a probability that it contains a prime.

## Why five suffices

The same construction works for even \(A\ge4\), odd \(B\ge3\) with
\(A/2+(B-1)/2\) odd. Then \(t=\pm2\bmod5\), so \(n=3\bmod5\).
If n is prime, quadratic reciprocity gives \((5/n)=-1\). In the
Eisenstein integers write \(\pi=1+t\sqrt{-3}\), of norm n. Since
\(3\mid t\), use the primary associate \(-\pi\). Cubic reciprocity
at the inert prime five gives \((5/(-\pi))_3=\pi^8\bmod5\).
For \(t=2,3\bmod5\) these are the two nonidentity cube roots,
as in the [cubic calculation](grid_parallel_pellprimitive.md).
Thus five has order divisible by the full powers of two and three
in \(n-1\), hence order \(n-1\).

For an individual test let \(z=5^{(n-1)/6}\bmod n\).
Accept exactly when \(z^2-z+1=0\bmod n\). At any prime divisor
this forces order six for z, hence order \(n-1\) for five since
the only primes in the exponent are two and three. Such a divisor
is at least n. This gives a deterministic proof for every proposal.

## Separating two order coordinates

For a rectangle of width w and height h write
\[
 u=4w-3,\quad v=4h-3,\quad T=2^u3^v,\qquad X=5^{D/6}.
\]
The arguments of the gcd are \(X^T-1\) and a value \(L(X)\).
For the two axes use \((p,m)=(2,u),(3,v)\). Start at
\(z=X^{T/p^m}\) and \(H=0\). For \(c=1,\ldots,m\), let \(a_c\)
equal \(p^{c-1}\) if \(c=1\bmod4\) and coordinate \((c-1)/4\)
is selected, and zero otherwise. Set
\[
 H\leftarrow a_c+(H-a_c)\frac{1+z+\cdots+z^{p-1}}p,
 \qquad z\leftarrow z^p .
\]
The quotient is integral at our X since \(X=1\bmod6\).
Write \(H_2,H_3\) for the two final values. Then
\[
 L(X)=1+D H_2H_3,\qquad
 G=\gcd(X^T-1,L(X))=\prod_{n_{ij}\ {\rm prime\ and\ selected}} n_{ij}.
\]

Indeed at \(q^e\parallel X^T-1\) with \(q>3\), reduction to q
preserves the order because \(q\nmid T\). When the initial z has
order \(p^k\), the geometric factor at step k is zero modulo \(q^e\).
Its denominator is a unit and \(z-1\) is invertible at that step.
All subsequent factors are one. Thus the output equals \(a_k\), with
zero when the initial order is one. Two nonzero coordinates mean X has
order \(2^{4i+1}3^{4j+1}\). It follows that five has order
\(D16^i81^j=n_{ij}-1\). Now \(L(X)=n_{ij}\bmod q^e\), so any
contributing q is at least \(n_{ij}\) and divides it. This forces
equality and contributes exactly one copy. Conversely the order at
a selected prime gives the two required coordinates. Two and three
are excluded since \(L(X)=1\bmod6\).

## Which modulus is really needed?

There are two different answers. First treat X as a formal variable.
At the prize parameters \(6T\mid D\), so \(L\in\mathbf Z[X]\).
For a set of selected columns and rows, the least positive integer
in the ideal generated by \(X^T-1,L(X)\) equals the lcm \(\Lambda\)
of the selected labels. At a complex root of each active order L
equals the corresponding label, so the constant divided by that label
must be a rational algebraic integer. For sufficiency, interpolate
\(\Lambda/n_{ij}\) on active order pairs and \(\Lambda\) elsewhere.
The indicator of one order pair uses the same recurrences with target
one for the desired coordinate and zero elsewhere. Its denominator
divides T. Each difference \(\Lambda/n_{ij}-\Lambda\) is a multiple of
D, so the interpolant is integral. Its product with L equals \(\Lambda\)
at every T-th root. This construction extends to arbitrary masks by
summing pair indicators.

Now substitute \(X=b^{D/6}\) for an integer b and write \(G(b)\)
for the gcd. The same proof for \(q>3\) gives exactly the selected
prime labels at which b is a primitive root. Here \(L=1\bmod6\)
for all b by \(6T\mid D\). For any integer k we obtain
\[
 G(5k^6)=G(5)/\gcd(G(5),k).
\]
Indeed multiplying a generator by a sixth power preserves both
required order components at every prime where k is a unit.
Consequently **the least period of \(G(b)\bmod5\) in b is the
prime product itself**. The product is a period. If a proposed
period omits a prime p in it, choose b congruent to five modulo p
and make its translate zero there by instead choosing a suitable
multiple of the period. Choose that multiple divisible by all other
prime labels by CRT. Then only p disappears, changing the residue
since \(p=3\bmod5\). In particular, the numerical task can be
much smaller than the formal elimination bound. Finding this period
still requires distinguishing prime positions.

## Size of the formal modulus

For any subset of the square let \(m_{p^a}\) count entries divisible
by the prime power \(p^a\). The log loss from product to lcm is the
sum, for \(k\ge2\), of \(\log_2 p\) over prime powers with
\(m_{p^a}\ge k\). Put \(t=\lfloor\sqrt{k-1}\rfloor,\ d=\lfloor(s-1)/t\rfloor\).
Partition each axis into t consecutive intervals of lengths differing
by at most one. Two entries sharing that power must occur together
in one of the \(t^2<k\) boxes. Cancel the common factors of two
and three in the difference. The power then divides
\[
 \left|16^{x_+}81^{y_+}-16^{x_-}81^{y_-}\right|,\qquad
 |x|,|y|\le d,\quad (x,y)\ne(0,0),
\]
where subscripts denote positive and negative parts. The differences
are nonzero. Up to simultaneous sign there are \(2d(d+1)\), each
below \(2^{11d}\). At each k their product is a multiple of the
maximum required power of every contributing prime. There are at
most \(2t+1\) layers per t. Summing \((2t+1)22d^2(d+1)\) gives
a total allowance of **54,301,841,379,324 bits**.

Even on just the unresolved positions the lcm therefore exceeds
\(2^{3865469696063332}\). Writing one full residue per binary squaring
for the initial \(5^{D/6}\) at 320 GB/s would take over **15,905 years**
on a 365-day basis. This bound covers dense powering on the universal
elimination modulus. It leaves numerical methods specific to five open.

## The small output

Every prime contributes three modulo five, so \(G\bmod5\) gives
the hit count modulo four. For one hit, \(G\bmod5^{13}\) locates it.
Subtract one and divide by D in this ring. Match the resulting value
times \(81^{-j}\) to a table of \(16^i\) for the 8,192 columns.
The replay checks distinct \(16^x\) for all \(|x|<8192\), with
none equal to \(81^y\) for \(0<y<8192\). This certifies injectivity
on the whole rectangle. One less digit fails since
\(16^{7978}81^{721}=1\bmod5^{12}\).

For any positive count, select rows and columns with independent
fair bits. Fix a hit and condition on all bits except its two.
The four possible counts have mixed difference one. Hence at least
one is nonzero modulo four. After 155 independent trials the chance
of missing every hit is at most \((3/4)^{155}<2^{-64}\). From a
nonzero count modulo four, halve the selected columns or rows and
query one half. Keep it if its count is nonzero modulo four, otherwise
keep the other. At most 26 more queries isolate a prime. This procedure
assumes exact gcd residues. A result still needs the individual test.

Reducing the arguments first loses this information. At prize size
\(X=0\bmod5^{13}\). The two recurrences at zero give the same values
as \(2^{-u}\sum_i16^{2i}\) and \(2\cdot3^{-v}\sum_j81^{2j}\).
The raw operands reduce to 1,220,703,124 and 910,284,552. Their
ordinary gcd is four. On the reduced one-cell grid with \(A=4,B=3\)
the same shortcut gives one when the true gcd is 433.

## Direct evaluation and controls

The direct implementation can reduce the operands modulo the product
P of all labels and include P in the gcd. For \(D>16^{w-1}81^{h-1}\)
a faster calculation uses \(g(k)=\gcd(P,X^k-1)\) and returns
\[
 \frac{g(T)g(1)}{g(2^u)g(3^v)}.
\]
This keeps exactly prime powers whose orders of X include both two
and three. The valuation is constant once a prime divides a term,
because T is coprime to P and the exponent ratios divide T.
Such a prime is one modulo D, as is its complement in the label.
The size bound excludes a proper divisor. All prime labels survive.

The replay matched FLINT and individual order tests in 3,944 label
occurrences including 306 prime occurrences. It checked 61 panels
with multiple hits, 408 masked panels, 641 four-corner calculations
and eight fully expanded gcds. At \(A=4,B=3\), testing every base
from 0 through 432 found 144 generators as expected. A further 256
seeds on a four-cell grid and seven sixth-power omissions agreed.
Median CPU milliseconds over five passes at \(A=132,B=95\) were

| Side | Prime hits | Recurrences modulo P | Four corners | Separate |
|---:|---:|---:|---:|---:|
| 4 | 0 | 1.620 | 1.148 | 0.186 |
| 8 | 2 | 24.075 | 13.133 | 0.842 |
| 12 | 4 | 110.075 | 49.792 | 2.108 |

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectangle.py
~~~
