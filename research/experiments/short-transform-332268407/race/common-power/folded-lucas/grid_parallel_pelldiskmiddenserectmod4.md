# The first informative eta bit on the two-exponent rectangle

At **all 67,108,864 positions**, entire groups of terms in the
[eta coefficient](grid_parallel_pelldiskmiddenserecteta.md) reduce
to one known contribution. Only 2,582 positions needed individual
residue checks, all with primes through 73. The groups account for
at most \(2^{-83048201}\) of a direct scan at each position. On
18 small labels the parity calculation took 24.3 ms against 24 µs
for the exact base-five check. One composite passed parity.

A separate finite rank bound applies after reducing modulo four.
Even after stripping roughly 166 million bits of common zeros,
a linear recurrence reading the remaining binary and ternary
digits of **arbitrary indices** in that section needs width
greater than \(2^{28364}\). This applies in every order of the
digits. Extracting just the requested smooth indices could bypass
the bound.

[Replay](grid_parallel_pelldiskmiddenserectmod4.py) ·
[Grid and exact check](grid_parallel_pelldiskmiddenserectangle.md) ·
[Related weighted digit bound](grid_parallel_pelldiskmiddenseeulerread.md)

## Reducing the fourth power

Set \(E(q)=\prod_{m\ge1}(1-q^m)\), \(S(q)=\sum_{y>0}q^{y^2}\) and
\(f(v)=[q^v]E(q)S(q^2)\bmod2\). Squaring \(E(q)^2=E(q^2)\bmod2\)
gives \(E(q)^4=E(q^2)^2\bmod4\). Jacobi's identity
\(E(q)^2=E(q^2)(1+2\sum_{m>0}(-1)^m q^{m^2})\) then gives
\[
 [q^{4v}]E(q)^4=[q^v]E(q)+2f(v)\pmod4.
\]
Euler's pentagonal formula makes the first term vanish whenever
\(n=24v+1\) is nonsquare. It identifies f as the parity of positive
solutions \(x^2+48y^2=n\), via \(x=|6m-1|\). At a rectangle label
\(n=1+2^a3^b\), \(v=2^{a-3}3^{b-1}\), and \(n=3\bmod5\) rules out
squares. Write
\[
 w=2^{a/2-2}3^{(b-1)/2},\qquad v=2w^2,\qquad (x,y)=(1,w).
\]
The displayed pair is always present and all other pairs have \(y<w\).

For every nonsquare \(n=1\bmod24\), \(f(v)=\tau(n)/2\bmod2\).
Indeed the [Eisenstein count](grid_order_new_theta36_count.md)
gives one pair per conjugate pair of ideals. The norm modulo eight
forces the first coordinate odd and the second divisible by four.
An inert prime at odd exponent prevents any representation.
Otherwise the ideal count is the product of \(e+1\) over split
prime powers \(p^e\). The half-count can be odd only for precisely
one odd exponent, equal to one modulo four. Conversely if
\(\tau(n)/2\) is odd the sole odd-exponent prime is one modulo 24,
since the other factors form a square coprime to six. It therefore
splits, and factors from inert primes of even exponent are all odd.
Thus a mark means \(n=P u^2\) with P prime and \(v_P(u)\) even.

For \(n=3\bmod5\) the Lambert sum over divisors \(d=\pm1\bmod5\)
counts one member of each divisor pair. It gives the same parity.
For a binary dissection Jacobi's triangular identity gives
\(S(q)+S(q)^4=qE(q)^{24}\) modulo two by taking just odd squares.
Consequently
\[
 E(q)S(q^2)=\sum_{r\ge0}q^{2\cdot4^r}E(q)^{1+48\cdot4^r}\pmod2.
\]
Layer r has exactly \(v_2(y)=r\). There is also a ternary split by
\(v_3(y)\), using differences of successive \(S(q^{2\cdot9^r})\).

## Evaluating a tail of the layers at every grid point

Use \(T=2^a,\ U=3^b,\ a=166096406+4i,\ b=104795165+4j\)
with \(0\le i,j<8192\). In the following table **every solution
with the listed divisibility is the known pair**. The layer count
sums \(d+1\) per label from the indicated valuation through the
valuation of w. Higher valuations contribute zero as well.

| Regime | d | Divisor of y | Positions | Layers |
|---|---|---|---:|---:|
| \(T>U\) | \(\lfloor\log_2(T/U)/4\rfloor\) | \(2^{a/2-2-d}\) | 21,170,989 | 57,822,181,062 |
| \(U>T\) | \(\lfloor\log_3(U/T)/4\rfloor\) | \(3^{(b-1)/2-d}\) | 45,937,875 | 137,943,190,687 |

**Binary case.** Write \(L=T/4^d,\ K=4^dU\). Then \(L>K\).
Substitution of \(y=2^{a/2-2-d}m\) gives
\[
 x^2=1+L(K-3m^2),\qquad 0<x<L .
\]
The square roots of one modulo L are \(\pm1\bmod L/2\).
Since \(L=1\bmod3\), both \(L-1\) and \(L/2+1\) are divisible by
three. The only alternative to \(x=1\) is \(x=L/2-1\), requiring
\(3m^2=K+1-L/4\). For \(d>0\) the right side is one modulo four,
which is impossible. For \(d=0\) positivity requires \(T/4<U<T\).
At fixed j there is at most one such i. The replay found 2,582 and
for each found a prime p through 73 with
\[
 \left(3(U+1-T/4)\right)^{(p-1)/2}=-1\bmod p .
\]
This excludes the square \((3m)^2\) at every exceptional position.

**Ternary case.** Put \(L=U/9^d,\ K=9^dT\). Again \(L>K\), with
\(L-K\ge2\) since the difference is two modulo three at \(d=0\)
and a multiple of three otherwise. Now \(L\mid48y^2\), so
\(x=\pm1\bmod L\). The next possible x after one is \(L-1\),
whose square is at least \(1+LK=n\).

For each j the first i satisfying \(T>U\) has \(d=0\). Each
successive i adds one to d. The transposed statement holds for the
ternary branch. The replay uses interval logarithms for both sets of
crossings and adds \(r(r+1)/2\) for each run of r positions. The
two counts cover the grid. Since \(d\le i\) or \(d\le j\) respectively,
both divisors in the table are at least \(2^{83048201}\). Only
multiples of these divisors are skipped among \(1\le y\le w\).
The reduction also holds for the integer norm count, and the pair's
weight in the signed eta sum is two.

## Rank after arbitrary zero sections

Choose any ordering of the 2 and 3 factors of v. Let H be their
first cumulative product at least \(2^h\). Starting afresh after H,
let R be the first product at least \(2^{122s+3}\). Each overshoots
by a factor below three. These products fit since the least
\(\log_2 v\) exceeds 332,192,808. Consider the matrix
\[
 M_{i,j}=f(H(j+Ri)),\qquad 0\le j<R,\qquad 0\le i<v/(HR).
\]
We may additionally set entries to zero unless \(n=73\bmod120\)
and unless n passes trial division through \(2^{40}\). The following
bounds apply with or without either filter.

| h | s | Lower bound on \(\log_2\operatorname{rank}M\) |
|---:|---:|---:|
| 83,048,203 | 453,700 | 27,675,699 |
| 166,000,000 | 465 | 28,364 |

A linear digit recurrence for all these indices factors M through
its state vector between the two digit blocks, in either reading
direction. Position-dependent digit matrices are allowed. A
deterministic finite state reader gives the same factorization
through state indicators. The rank bound concerns this shared
reader. Its identity minor uses marked composites outside the smooth
grid.

Take the primes \(P=1099511627953=73\bmod120,\ \ell=2^{61}-1\).
Choose the \(\ell^s\) distinct columns
\[
 j=5\sum_{k=0}^{s-1}c_k\ell^{2k+1},\quad 0\le c_k<\ell .
\]
They are below \(5\ell^{2s}<R\). Any two differ at an odd valuation
of \(\ell\) less than \(2s\). Put \(D=24HR\). For each chosen j solve
\[
 P u^2=1+24Hj\bmod D,\qquad
 u=0\bmod\ell^s,\qquad u=1\bmod5P .
\]
The required square residue is one modulo eight and one modulo
three, so roots lift to every needed power of two and three. Fix
one residue of u modulo \(L=5PD\ell^s\) by the Chinese remainder
theorem. Choose \(L\le u<(2^{11000}+1)L\) free of prime divisors
through \(2^{40}\), as justified below. Then
\(i=(Pu^2-1-24Hj)/D\) is nonnegative. At this row j is marked,
since \(P\nmid u\) and \(Pu^2=73\bmod120\). At any other chosen
column the norm differs by \(24H(j'-j)\). Its valuation at
\(\ell\) is odd, so it is nonsquare and cannot be marked since
\(\ell\ne1\bmod24\). This gives an identity minor.
Bernoulli's inequality gives \(\ell^s>2^{61s-1}\).

For the size check \(D<2^{h+122s+12}\), \(L<2^{h+183s+56}\),
so \(Pu^2<2^{2h+366s+22155}\). The two exponents are 332,172,761
and 332,192,345. Adding D for the rest of the row still fits
strictly below the least v, even before converting the norm back to
an index.

Primes two, three and five already miss the progression. Every
prime from seven through \(T_0=2^{40}\) removes one residue of the
progression index. As in the [weighted proof](grid_parallel_pelldiskmiddenseeulerread.md),
inclusion-exclusion through 255 primes bounds the surviving fraction
below by
\[
 \prod_{7\le p\le T_0}(1-1/p)
 -\frac{28^{256}}{256!}
 -\frac{256 T_0^{255}}{2^{11000}}>0
\]
where the product is over primes. Including all integers from two
in the product gives \(1/T_0\). The reciprocal sum is below 28, so
the first omitted term is below \(2^{-41}\). At most one rounding
error per subset gives the last term, also below \(2^{-41}\).

## Controls

The Euler, Jacobi and square calculations agreed through 65,536
indices, including the diagonal Euler correction on squares. Direct
divisor-pair parity agreed on all 65,118 nonsquare inputs, marking
16,781. The 18 small smooth inputs had eight binary and ten ternary
tails. All reduced to the one known pair. Two labels were prime.
At \(a=10,\ b=13\), the three representations of
\(1632586753=7^2\cdot33318097\) gave a composite pass.

The reduced identity minors used \(H=3,\ P=73,\ \ell=7\),
\(R=256,16384\) at depths one and two respectively. Direct divisor
counts verified the 49 and 2,401 entries. A literal positive norm
walk also reproduced the entire seven-by-seven matrix.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectmod4.py
~~~
