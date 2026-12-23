# Prime witnesses for the rank of the completed series

At \(Q=2^{166\,096\,402}\), write \(k=l+Qh,\ 0\le l<Q\)
and \(3Q/4\le h<Q\). Consider the matrix of coefficients indexed
by \(l,h\) **after multiplying both factors** in either
[binary formula](proth_diffusion_fareyternary.md).
Its rank exceeds \(2^{2\,949\,889}\). For the matrix of exact
primality indicators of \(1+8k\), or the prime-power indicators,
the rank exceeds \(2^{5\,899\,889}\). Both statements follow
from identity submatrices with primes on the diagonal and numbers
having at least two distinct prime factors off it. Every integer
in the witness matrices has 100,000,000 decimal digits.

The bounds still apply after any mask that preserves primes and
only changes ones to zeros, or after multiplying a series by the
reversed group mask in the binary formula. They cover algorithms
that represent all these entries as products of low and high
linear states. The desired indices form a much narrower set,
so a direct algorithm at those indices remains possible.
[Arithmetic certificate and controls](proth_diffusion_fareyprimeminor.py)

## How many primes are available in the window?

Set \(D=Q^2,\ X=8D,\ J=29\cdot4^{10},\ B=192J,\ A=1+8J\).
Require \(k=J\bmod24J\), hence \(k\equiv2\bmod3\). This ensures
that both formulas give \(\tau(1+8k)/2\bmod2\). In fact
\(k/J\) passes every local square test at two and three.
For \(3X/4<1+8k<X\) this restriction means counting primes
in the unit class \(A\bmod B\).

Write \(\theta(x;B,A)\) for the sum of log primes in that class
through \(x\). For the present \(B=87\cdot2^{26}\), the explicit
bound at both endpoints \(x\) is
\[
 |\theta(x;B,A)-x/\varphi(B)| < x/(160\log x).
\]
Indeed \(\log(3X/4)>230\,258\,507\), exceeding
\(0.03\sqrt B\log^3 B<26\,068\,015\).
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2 and (1.10)–(1.11)](https://arxiv.org/pdf/1802.00085#page=5)

The difference of the two sums is at least
\[
 \frac X{\varphi(B)}
 \left[\frac14-\frac{\varphi(B)}{160}
 \left(\frac1{\log X}+\frac3{4\log(3X/4)}\right)\right]
 >\frac X{8\varphi(B)} .
\]
The bracket exceeds 0.1607 and \(\varphi(B)=1\,879\,048\,192\).
Dividing by \(\log X\) gives more than \(D/2^{59}\) primes.
This argument counts primes in a broad progression. Providing
the actual decimal expansion or even a compact expression for a
specific qualifying prime would require locating one.

## Selecting rows and columns by averaging

For prime and prime-power flags take \(e=1,\ t=5\,900\,000\).
For the divisor parity take \(e=2,\ t=2\,950\,000\).
Choose \(t\) distinct primes \(q<2^{28}\) other than 2, 3, 29.
There are enough by taking the central binomial coefficient at
\(n=2^{28}\). Its size is at least \(2^n/(n+1)\) and each
prime contributes at most \(n\), since each prime power in
Legendre's formula adds at most one to its valuation.
Consequently \(28\pi(n)>n-29\). Put
\(L=\prod q^e<2^{165\,200\,000}<Q/4\).

For each modulus \(m=q^e\), independently choose two local
pairs of row and column residues. Write
\(N(l,h)=1+8(l+Qh)\).

1. Choose \((l_0,h_0)\) uniformly among pairs with \(N\) a unit.
2. Set \(l_1\) by \(N(l_1,h_0)=q\bmod m\).
3. Given \(l_1\), choose \(h_1\) uniformly among columns
   making \(N(l_1,h_1)\) a unit.

The second pair is uniform among the same \(m\varphi(m)\)
unit pairs. Indeed \(h_0\) is uniform and the map to \(l_1\)
is an affine bijection. The two pairs are distinct because
\(N(l_1,h_0)\) is a nonunit. Therefore a particular large prime
on the grid has probability \(2/(m\varphi(m))\) of matching one
of the pairs. Some simultaneous choice retains more than
\[
               (D/2^{59})\, 2^t/L^2
\]
primes. Each retained prime has a binary word specifying its
local pair at each coordinate. For a fixed word, CRT fixes both
indices modulo \(L\), giving at most
\((Q/L+1)(Q/(4L)+1)<D/L^2\) entries. There are more than
\(2^{t-59}\) distinct retained words.

## Removing all cross terms

Choose one prime entry per word. Group these entries by

* word weight,
* sum of positions of its one bits modulo \(t\),
* column \(h\bmod87\).

There are at most \(87t(t+1)<2^{52}\) groups. In the largest,
two distinct words have at least two coordinates in which the
first has one and the second zero. Otherwise equal weights
would force a single swap, violating equal position sums.

Take the rows and columns of this group. They are individually
distinct since both row and column residues differ between
pair zero and pair one in every coordinate. All cross entries
still have \(k=J\bmod24J\), since \(24J=87\cdot2^{23}\) and
each change in \(h\) is divisible by 87. At every cross entry
at least two distinct primes divide \(N\). For \(e=2\) each of
these primes has valuation exactly one, so \(4\mid\tau(N)\).
Thus the submatrix is the identity, of size above \(2^{t-111}\).

For a nonempty group of the actual indices \(k_i=29D s_i^2\)
and \(K=\max k_i\), the polynomial \(\sum_i q^{K-k_i}\) starts
with one and has no other exponent below \(D\). Hence the product
with this polynomial through degree \(K\) contains the same grid.
For vector weights project onto any nonempty bit and translate
by its first occupied multiple of \(D\). Neither argument requires
the table to contain a witness on the specific square sequence
at depth 166,096,402.

## Checks

A second review checked the unit-pair law, rounding in the CRT
count, period and progression constants against the original
explicit bound. The replay used 160-bit interval arithmetic and
enumerated all 2,620 local unit pairs for 5, 7 and both precisions.
Both series multiplied directly through degree 262,143 gave the
triangular minor at degrees 199,700, 202,760 and 199,688 with
entries one, one and zero. At a 104-bit split the replay found
256 prime diagonal entries per precision and checked 131,072
oriented divisibility conditions each. The code grouping gave
a ten-word identity subset in each case.

The low-priority single-thread M4 replay took 2.6983 internal CPU
seconds, 3.33 elapsed and 74,547,200 peak resident bytes. GPU and
Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyprimeminor.py
~~~
