# One unweighted sum for the parity of a Riesel block

Use the [sieve](../folded-lucas/proof.md) with \(Q=2^{332192808}\),
\(k_j=2^{30}+1+6j\), \(n_j=k_jQ-1\), \(0\le j<2^{27}\).
On any subset of the 12,082,520 survivors, count positive tuples

\[
   a<b,\qquad ab\,c_1^2 c_2^4\cdots c_{s-1}^{2^{s-1}}=n_j
\]

over the selected indices. **The parity of this sum equals the parity of
the prime count** for \(s=24\). Using \(s=28\) covers the entire original
progression, including the inputs removed by the sieve. Odd answers
allow [bisection](../folded-square/batch.md). The direct sum is still
exponential in the bit length.

## Why the composites cancel

Every input is 7 modulo 24. A proper power would have odd exponent
\(d>1\), and \(n=u^d\) would force \(Q\mid u+1\) since
\((u^d+1)/(u+1)\) is odd. This contradicts \(u\le\sqrt n<Q-1\).
Thus each composite has at least two distinct prime factors.

Write \(n=\prod q_i^{e_i}\). Since \(n<2^{332192839}\), the sieve
condition \(q_i>2^{27}\) gives \(\sum e_i\le12,303,438<2^{24}\).
Before sieving, \(q_i\ge5>4\) gives \(\sum e_i<2^{28}\).

Let \(Z(z)=\sum_{d\ge1}d^{-z}\) as a formal Dirichlet series.
Allowing both orders of \(a,b\) gives the coefficient at \(n\) of
\[
   F_s(z)=Z(z)^2\prod_{r=1}^{s-1} Z(2^r z).
\]
At each prime reduce the Euler factor modulo two. Successively using
\((1-x^d)^2=1-x^{2d}\) reduces it to \((1-x^{2^s})^{-1}\).
Thus each positive exponent below \(2^s\) contributes an even local
coefficient. Two such factors give a multiple of four. A prime gives
exactly two ordered tuples. Since \(n\) is nonsquare, swapping \(a,b\)
has no fixed point, proving the parity formula.

The 25 factors are minimal for this **exponent-only** argument with
products of ordinary \(Z(dz)\), \(d\ge1\). The ordered coefficient at
a prime must be 2 modulo 4, so at least two factors have \(d=1\).
Combine equal degrees in pairs modulo two, replacing \(d,d\) by \(2d\)
until all degrees differ. With \(t\) initial factors a chosen degree
one can participate in at most \(t-1\) merges. The smallest remaining
degree \(e\) is therefore at most \(2^{t-1}\). Its local coefficient
is odd, so \(p q^e\) for distinct primes gives 2 modulo 4. If \(t\le24\)
then \(e+1\le12,303,438\). This exponent pattern obeys the size bound.
Extra restrictions on the actual progression could exclude such patterns.

## Lower ordinary convolution degrees

For a separate decision at each screened input, let \(\tau_\ell(n)\)
be the coefficient of \(Z(z)^\ell\) at \(n\). A necessary and sufficient
test is
\[
   \tau_\ell(n)=\ell\bmod\ell^2\quad
   \text{for each of the 13 primes }\ell\le41 .
\]
Primes pass. Modulo \(\ell\), a local factor reduces to
\((1-x^\ell)^{-1}\), so two exponents indivisible by \(\ell\) would
force \(\ell^2\mid\tau_\ell(n)\). If every test passes, each product
\(e_i e_j\) with \(i\ne j\) is divisible by
\(\prod_{\ell\le41,\ \ell\text{ prime}}\ell=304250263527210\).
Yet \(e_i e_j\le12,303,438^2/4=37,843,646,654,961\), excluding composites.
This conjunction needs individual answers. The unweighted parity sum
above works across indices in a single calculation.

## Summing a complete progression

For a contiguous block with endpoints \(Y,X\), step \(6Q\), set
\(w=c_1c_2^2\cdots c_{s-1}^{2^{s-2}}\). Enumerate \(aw\le\sqrt X\)
with \((aw,6)=1\). For \(g=aw^2\) let
\[
   b_0=Yg^{-1}\bmod 6Q,\quad
   A=\max(a,\lfloor(Y-1)/g\rfloor),\quad B=\lfloor X/g\rfloor .
\]
The admissible \(b\) are exactly \(A<b\le B\) in that residue class.
For \(B>A\) add
\(\lfloor(B-b_0)/(6Q)\rfloor-\lfloor(A-b_0)/(6Q)\rfloor\).
This computes the aggregate with integer divisions and inverses.

For fixed \(s\) the scan visits \(O(\sqrt X\log X)\) tuples
\((a,c_1,\ldots,c_{s-1})\), each requiring at most one modular inverse.
Summing \(\sqrt X/w\) over the tuples gives a harmonic sum for \(c_1\)
and convergent sums for the other variables. For the target block even
\(w=1\) alone visits over \(2^{166096417}\) choices of \(a\).
The [lattice method](../folded-lattice/proof.md) has a smaller exponent.
The missing step is fast extraction of the aggregate coefficient.

## Checks

The [script](check.py) used \(s=4\) on all \(k=5,11,\ldots<2^m-1\)
at \(m=6,8,10,12,14\). The five counts were 20, 105, 495, 2338 and
10763. Trial division gave 4, 11, 35, 126 and 455 primes. Direct local
expansion reproduced each ordered total and checked the parity criterion
and 13 congruences at all 3,634 inputs. Dropping the needed final factor
gives false positives at \(175=5^2\cdot7\) and
\(62,308,351=7^4\cdot25,951\). [Record](result.json)

    rtk proxy nice -n 19 python3 -B check.py
