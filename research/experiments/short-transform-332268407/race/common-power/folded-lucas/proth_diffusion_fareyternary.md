# Two binary series for a group of prime candidates

For the [quadratic pool](proth_diffusion_fareypool.md) write
\(r=u-1,\ R=2^r,\ D=R^2,\ k_i=29s_i^2D\). Then
\(n_i=8k_i+1\), \(k_i\equiv2\bmod3\) and \(n_i\equiv17\bmod24\).
The parity of half the number of divisors gives a [raw indicator](proth_diffusion_fareyraw.md).
Two products of sparse series give the same indicator, including
for a vector of simultaneous queries. For these shifts, multiplying
the query mask with any one of the four factors first gives disjoint
copies after one safe deletion rule. [Replay](proth_diffusion_fareyternary.py)

## From three triangles to one square and one triangle

Put \(T_b=b(b+1)/2,\ P(j)=j(3j+1)/2\) and
\[
 \psi=\sum_{b\ge0}q^{T_b},\quad E=\prod_{j\ge1}(1-q^j),\quad
 A=\sum_{j\in\mathbb Z}q^{P(j)},\quad
 O=\sum_{j\in\mathbb Z,\ j\ {\rm odd}}q^{P(j)}.
\]
For every positive \(k\equiv2\bmod3\), with \(n=8k+1\),
\[
 \tfrac12[q^{3k}]\psi^3
 \equiv [q^k] E(q^2)O(q)
 \equiv [q^k]\psi(q)\sum_{a>0} q^{a^2}
 \equiv \tau(n)/2\pmod 2 .
\]
The first division by two takes place over the integers.

Splitting the triangular indices into classes modulo three gives
\(\psi(q)=A(q^3)+q\psi(q^9)\). Indeed \(T_{3j}=3P(j)\),
\(T_{-3j-1}=3P(j)\) and \(T_{3j+1}=9T_j+1\).
In the cube, only the pure terms can contribute at \(3k\), and
the last cube has exponents congruent to three modulo nine.
Thus the desired coefficient equals \([q^k] A^3\). Euler's
pentagonal theorem gives \(A=E+2O\), whence
\(A^3\equiv E^3+2E^2O\bmod4\). Jacobi's identity
\(E^3=\sum_{b\ge0}(-1)^b(2b+1)q^{T_b}\) has no term at \(k\).
Divide by two and reduce modulo two to get the first product.

Use the triple product
\[
 \sum_j(-z)^j q^{P(j)}
  =\prod_{m\ge1}(1-q^{3m})(1-zq^{3m-1})(1-z^{-1}q^{3m-2}).
\]
Taking its logarithmic derivative in \(z\) at one gives modulo two
\[
 O/E=\sum_{\substack{m\ge1\\3\nmid m}}\frac{q^m}{1-q^m}
    =\sum_{a>0}(q^{a^2}+q^{3a^2}).
\]
The second equality counts divisors modulo two and removes the
multiples of three. Multiply by \(E^3\equiv\psi\bmod2\).
Terms from \(3a^2\) cannot reach \(k\), by triangular residues
modulo three.

Positive solutions of \(k=a^2+T_b\), allowing \(b=0\), correspond to
positive solutions of \(x^2+2y^2=n\) via \(x=2b+1,\ y=2a\).
The parities follow modulo eight. Neither axis contributes since
\(n\) is odd and a nonsquare modulo three. The norm on
\(\mathbb Z[\sqrt{-2}]\) is Euclidean by rounding both coordinates,
with error norm at most \(3/4\). A split prime of exponent \(e\)
allows \(e+1\) allocations to its two conjugate factors. Inert
primes require even valuations. With both unit signs and the
four sign choices of a nonaxis point, the positive count is
\(\frac12\prod_{\rm split}(e+1)\) when all inert valuations are
even. This agrees with \(\tau(n)/2\) modulo two. Otherwise
\((-2/n)=1\) forces at least two odd inert valuations, making
both parities zero.

## Exact correction and simultaneous outputs

A composite gives one exactly when \(n=p^{4h+1}v^2\) with \(p\)
prime, \(p\nmid v\), \(h\ge0\), and \(h>0\) or \(v>1\).
For example 425 gives one and \(17^3\) gives zero. A Möbius sum over
square divisors gives the corrected answer since
\[
 \sum_{d^2\mid n}\mu(d)\tau(n/d^2)/2=2^{\omega(n)-1}.
\]
Each prime contributes a difference of two in its local divisor
counts. All quotients are still 17 modulo 24. This detects prime
powers, hence exactly primes on the pool where proper powers are
excluded. Finding the requisite square divisors can itself be expensive.

For any binary vector weights \(w_i\), set \(K=\max k_i\),
\(B(q)=\sum_i w_i q^{K-k_i}\). Multiplying either binary product
by \(B\) and extracting degree \(K\) gives the XOR of all weights
with raw bit one. This applies to the last 18 answers of the
[three-round procedure](proth_diffusion_fareyrounds.md) together.
Correction terms involve different shifts.

## What happens when the mask is multiplied first

Every shift is divisible by \(D\). Up to \(K\) the exponents of
each of the following factors occupy distinct residues modulo \(D\),
after the square deletion below. Consequently the copies in its
masked product through degree \(K\) never cancel each other.
All indices have magnitude below \(2^{r+33}\) since
\(\sqrt K<2^{r+32}\).

* The exponents of \(O\) are \(6j^2+7j+2\). The difference at
  two indices is their difference times an odd number.
* For \(E(q^2)\) the exponents are \(3j^2+j\). The factors in
  a difference are \(j-j'\) and \(3(j+j')+1\). One is odd,
  the other nonzero with magnitude below \(D\).
* For triangles the factors of twice a difference are \(b-b'\)
  and \(b+b'+1\). Again one is odd and the other too small.
* Drop squares with \(2^{r-33}\mid a\). They would require
  \(2^{2r-66}\mid T_b\), impossible for \(b>0\) since the even
  member of \(b,b+1\) is too small. For \(b=0\), \(29s_i^2\)
  would have to be a square. For distinct remaining \(a,a'\),
  both \(a-a'\) and \(a+a'\) have nonzero magnitudes below
  \(2^{r+33}\). If their product were divisible by \(D\), each
  would be divisible by \(2^{r-32}\), forcing the deleted case.

## Linear rank at a binary cut

Take \(Q=2^{u-4}\), so \(D=64Q^2\). Set the matrix entry at low
row \(l\) and high column \(h\) to the coefficient at \(l+Qh\),
\(0\le l<Q\), through degree \(K\). For each nonempty projected bit
of the mask, the first nonzero shift is aligned to \(D\) and has a
full \(D\)-term window before another shift can contribute. Use
these exponents within that window.

| Factor | Indices | Distinct low rows |
|---|---|---:|
| \(O\) | \(P(2j+1),\ Q\le j<2Q\) | \(Q\) |
| \(E(q^2)\) | \(2P(j),\ Q\le j<2Q,\ j\) even | \(Q/2\) |
| \(\psi\) | \(T_b,\ 2Q\le b<3Q\) | \(Q\) |
| Positive squares | \(a^2,\ Q\le a<2Q,\ a\) odd | \(Q/8\) |

Every selected high column contains just one term. For the first
two rows the nearest opposite-branch gaps are \(2j+1\) and \(2j\)
respectively, and the adjacent same-branch gaps are larger.
Triangle and square gaps are at least \(Q\). The first two row
counts follow from the odd factors of differences on these
indices. For triangles the interval begins at \(2Q\), so the
residues equal those for \(0\le b<Q\), which form a permutation
by factoring twice a difference. Odd squares have four roots
per represented residue modulo \(Q\). Choosing one column per
distinct low position gives identity minors. Thus every one of
these masked factors requires rank at least
\(Q/8=2^{166\,096\,396}\) at this linear split.
A direct method for the single final coefficient remains open.

## Checks

The replay checked all 2,731 eligible indices through 8,192.
There were 821 primes, 128 composite raw hits and 129 changes
under the primitive correction. Both products and both orders
of grouping agreed in 32 packed 18-bit batches. The script also
checked 28 identity minors and 56 valuation and translation cases.
The small translation controls use a size-dependent power of two
larger than every \(b+1\) to drop squares that cannot contribute.

An independent calculation using direct integer triple counts and
coprime representations verified 683 indices through 2,048.
It checked all seven nonempty masks on three reduced shifts, all
four supports and the resulting 28 rank bounds with \(Q=512\).
The main low-priority M4 run took 0.2661 internal CPU seconds,
0.42 elapsed and 91,815,936 peak resident bytes. The independent
run used 0.1848 internal CPU seconds, 0.24 elapsed and 32,227,328
peak resident bytes. Both used one thread. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyternary.py
~~~
