# A lower bound for varying the exponent in the canonical harmonic test

At the completed \(2^{34}\) cutoff, fix any subset of the
[4,798,678 eligible labels](proth_eta_band34.md) containing position
9. This includes that position alone and the whole batch. Vary the
exponent while keeping the positions fixed. For either the pass bit
or the first ternary digit of the **canonical modular coefficient**,
a uniform linear recurrence over \(\mathbf F_3\) needs order greater
than \(2^{2048}\). The same lower bound holds for the width of
linear digit recurrences reading the binary or ternary exponent.

The construction uses exponents far outside the search range. It
rules out uniform recurrences of the stated types. Direct algorithms
for one exponent, bounded exponent ranges and nonlinear arithmetic
can exploit other information. [Replay](proth_eta_exponent_rank.py)

## Sixty-four independently controlled primes

Set \(Y=2^{34},\ m_0=332192807,\ h_t=2+3t\) and
\[
 P(m)=\prod_t(1+2^m h_t),\qquad
 C(m)=\binom{P(m)^2-1}{Y}\bmod P(m)^2,\quad 0\le C(m)<P(m)^2.
\]
The product runs over the fixed positions. At \(m_0\) no prime
through \(Y\) divides the product. Position 9 has multiplier 29.

Choose 64 primes \(p_i=2\ell_i+1\) in \((Y/2,Y)\) such that
\[
  \ell_i>2^{32}\text{ is prime},\quad
  \operatorname{ord}_{\ell_i}(3)=\ell_i-1,\quad
  (-58)^{\ell_i}=1\bmod p_i.
\]
The replay takes the first 64 matches starting at \(\ell=2^{32}+1\)
with stride 12. The endpoint primes are 8,589,935,363 and 8,590,121,867.
The SHA-256 of the primes in order as eight little-endian bytes each is
740a6302fcb68f51c5082582af8e5eda5f31a251b369191079e680e8c313be0a.
Trial division checks their primalities and the factorizations used
to verify the orders. Each \(p_i=2\bmod3\).

Let \(T\) be the lcm of \(q-1\) over primes \(q\le Y\) other than the
selected primes, and \(L=\prod_i\ell_i\). Then \(\gcd(T,L)=1\).
Indeed \(4\ell_i>Y\) and for odd \(q\) the only possible positive
multiple of \(\ell_i\) in \(q-1\) is \(2\ell_i\). Define
\(m(s)=m_0+2Ts\) for nonnegative integers \(s\). Every unselected
prime through \(Y\) remains absent from \(P(m(s))\).

The function \(f_i(s)=[p_i\mid P(m(s))]\) depends just on
\(s\bmod\ell_i\). The order of 4 modulo \(p_i\) is exactly \(\ell_i\),
so \(4^T\) generates the subgroup of squares. As \(m_0\) is odd,
\(-29\cdot2^{m_0}\) is a square by the test on \(-58\). Some \(s\)
therefore gives \(4^{Ts}=(-29\cdot2^{m_0})^{-1}\bmod p_i\),
making position 9 a hit. Since \(f_i(0)=0\), each \(f_i\) is
nonconstant. The CRT permits every combination of their arguments.

## Reading the canonical coefficient

Write \(P=P(m(s))\), \(k=\sum_i f_i(s)\) and \(A=\prod_i(1-f_i(s))\).
The [harmonic calculation](proth_eta_harmonic.md) yields
\[
 C(m(s))=1+P^2\left(1-A-\sum_i\frac{f_i(s)}{p_i}\right).
\]
Indeed, in the product \(\prod_{j=1}^Y(1-P^2/j)\) only \(j=p_i\)
with \(f_i=1\) can meet a prime of \(P\). Every cross term with two
such corrections vanishes modulo \(P^2\), as checked at each prime
power of \(P\). When \(k>0\), the sum of reciprocals lies strictly
between 0 and 1 and is at least \(1/Y>1/P^2\). This selects the
displayed canonical representative, also for repeated prime factors.

Thus \([C=1]=A\) and since \(P^2=1\bmod3\),
\[
               C(m(s))=2+\sum_i f_i(s)-A \pmod3 .             \tag{1}
\]

## A discontinuity at the actual exponent

For any positive modulus \(M\) missing some \(\ell_i\), choose
\(s\) divisible by both \(M\) and \(L/\ell_i\) with \(f_i(s)=1\).
Then \(m(s)=m_0\bmod M\) and precisely one prime hits. Both the
pass bit and (1) change from 1 to 0. Any fixed collection of exponent
residues determining either output for all such exponents must
therefore have combined modulus divisible by \(L>2^{2048}\).
Even arbitrarily high precision at one prime misses this change.

For every prime \(q\le Y\), the full integer \(C\) is discontinuous
at \(m_0\) in the \(q\)-adic metric as well. Choose \(i\) with
\(q\notin\{\ell_i,p_i\}\) and take \(M=q^a\) for arbitrary \(a\).
Then \(q\nmid P\) and \(C(m(s))-C(m_0)=P^2(p_i-1)/p_i\) has
valuation zero for odd \(q\) and one for \(q=2\).

## Recurrence order and digit width

Over \(\overline{\mathbf F}_3\), expand \(f_i\) in the characters
of its cyclic group of prime order \(\ell_i\). Some nonconstant mode
is present. Since \(f_i\) is base-field valued, the support is closed
under cubing characters. The order test makes this a single orbit
of all \(\ell_i-1\) nonconstant modes. The same applies to \(1-f_i\).

By CRT the Fourier coefficients of \(A\) are products of the
individual coefficients. Every character nonconstant on **all**
coordinates occurs. The constant and single-coordinate terms in
(1) leave these coefficients intact up to sign. Both outputs
therefore have at least
\[
                         \prod_i(\ell_i-1)>2^{2048}
\]
nonzero modes. The period \(L\) is prime to three. Each nonzero mode
requires a distinct characteristic root of an annihilating recurrence.
Equivalently the \(L\)-by-\(L\) matrix \(g(a+j)\), for either output
\(g(s)\), has this rank lower bound by Fourier diagonalization and
column reversal. A fixed linear transition on the exponent would
induce a transition of the same dimension on the progression by
taking a power. A fixed transition period coprime to \(L\) can also
be absorbed into \(T\) without changing the proof.

For digit algorithms take \(b=2\) or 3 and \(B=b^e>m_0+2TL\).
Choose \(L\) consecutive integers \(a\) beginning at
\(\lceil B/(2T)\rceil\). Use high parts \(2Ta\in[B,2B)\) and low
parts \(m_0+2Tj<B,\ 0\le j<L\). All exponents have the same
\(2e+1\) digits. Their output matrix is \(g(Ba+j)\), a row
permutation of the preceding matrix since \(\gcd(B,L)=1\).
A linear digit algorithm of width \(d\) over \(\mathbf F_3\) factors
this matrix through its \(d\) states at the cut, in either reading
direction. This includes position-dependent digit matrices.

## Controls

At \(Y=256,\ m_0=5\), multipliers 29, 59 and 65 and primes 179 and
227 give a period \(89\cdot113=10057\). Direct binomials checked
the starting batch and nine representatives
\(257\cdot179^a227^b,\ 0\le a,b\le2\). The replay constructs both
signals from the two prime tables and checks the cyclic ranks
independently by polynomial gcds. Both ranks are 10,057. It also
checks the exponent splits in both bases and discontinuity witnesses
for all primes through 256.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_exponent_rank.py
~~~

Add --archive to rebuild the verified 34-bit mask and confirm position 9.
