# How many Pascal coefficients determine inverse parity?

The [twelve residue tables](proth_eta_histogram.md) need counts modulo
two of pairs with \(ab=1\bmod 2^m\). One possible shortcut is to map
the operands into a cyclic group, then retain only the low coefficients
of the product in characteristic two. Two intervals at the target size
agree through degree \(2^{332192715}-2\) and have different inverse
parities. There is also an exact rank formula for the table of answers
over all ordinary interval starts. [Replay](proth_eta_pascal.py)

## The logarithm permutation preserves the lowest degree

Write \(W=2^m,\ M=W/4\) for \(m\ge3\). Fix \(c=1\) or \(3\) and
put \(a_x=c+4x\) for \(0\le x<M\). Inverse pairs have the same \(c\).
Let \(\sigma=1\) for \(c=1\) and \(-1\) for \(c=3\). There is a
unique permutation \(\ell\) with
\[
             a_x=\sigma 5^{\ell(x)}\pmod W,\qquad 0\le\ell(x)<M.
\]
Indeed \(v_2(5^n-1)=2+v_2(n)\) for positive \(n\), by first taking
an odd exponent and then squaring. This gives order \(M\) and, for
distinct indices, \(v_2(\ell(x)-\ell(y))=v_2(x-y)\).

Use \(R=\mathbf F_2[X]/(X^M)\), \(g=1+X\). Then \(g^M=1\), and
\(1,g,\ldots,g^{M-1}\) is a basis. Write \(F_I=\sum_{x\in I}g^{\ell(x)}\).
For two sets in the same sign class the parity sought is
\[
  [g^0]F_I F_J=\sum_{k=0}^{M-1}[X^k]F_I F_J
              =[X^{M-1}]g^{-1}F_I F_J.
\]
Each \(X^k=(1+g)^k\) for \(k<M\) has identity coefficient one, and
\(g^{-1}=1+X+\cdots+X^{M-1}\).

The linear map \(g^x\mapsto g^{\ell(x)}\) preserves the exact lowest
nonzero \(X\)-degree, assigning degree \(M\) to zero. To see this,
the valuation identity implies that output bit \(i\) is input bit
\(i\) XOR a function of lower bits. By Lucas's theorem the coefficient
\([X^k]g^{\ell(x)}\) is the product of the output bits selected by
the one bits of \(k\). Expand in Boolean monomials in the input bits,
reducing squares to first powers. The original bit product is
\(\binom{x}{k}\bmod2\). Every other term has index \(j<k\), since the
highest replaced bit disappears and only lower bits can enter in its
place. Thus output coefficient \(k\) equals input coefficient \(k\)
plus a fixed linear combination of lower coefficients. This also
proves invariance of every ideal \((X^k)\) under the map.

## Windows, differences and rank

Let \(I\) have indices \(x_0+rj\bmod M,\ 0\le j<N\), where \(r\)
is odd and \(N\le M\) is a power of two. The operand step is \(4r\).
Before applying the permutation, the window polynomial is
\[
   g^{x_0}\sum_{j=0}^{N-1}g^{rj}=g^{x_0}(1+g^r)^{N-1}.
\]
Since \(1+g^r\) has order one, \(F_I\) has order \(N-1\).
For two such windows separated by a nonzero start difference
\(\Delta\), the polynomial before permutation gains the factor
\(1+g^\Delta\). The exact order of their difference is
\[
             \min\{M,N-1+2^{v_2(\Delta)}\}.
\]
Adjacent disjoint windows have \(\Delta=rN\), giving \(2N-1\) for
\(N\le M/2\). These identities also hold without wrapping whenever
the windows fit.

For \(r=1\) the \(M-N+1\) nonwrapping windows are independent by
their distinct first occupied indices. Hence their images span
exactly \((X^{N-1})\). For every odd step the full set of cyclic
starts has the same span, since before permutation all translates
generate the ideal of the window polynomial. For a second family
of length \(H\), also a power of two, the products then span
\((X^{N+H-2})\), interpreted as zero for exponents at least \(M\).
Any linear readout from the unshifted product coefficients that
works for all these pairs must use every surviving coefficient,
since its value on each \(X^k\) in that ideal is one.

The pairing \((U,V)\mapsto[g^0]UV\) is nondegenerate, since each
group basis element pairs with its inverse. The orthogonal complement
of \((X^b)\) equals \((X^{M-b})\) by multiplication and dimensions.
Restricting the pairing to the two spans gives exact binary rank
\[
                   \max(0,M-N-H+2)
\]
for the table indexed by all starts of these two families. For
positive odd steps \(r,s\) with only nonwrapping starts, the first
span has dimension \(\max(0,M-r(N-1))\) by the first occupied index,
and likewise for the second. Nondegeneracy gives the lower bound
by adding the dimensions and subtracting \(M\). Containment in the
cyclic spans gives the upper bound
\[
 \max(0,M-r(N-1)-s(H-1))
 \ \le\ \operatorname{rank}_{\mathbf F_2}\ \le
 \max(0,M-N-H+2).
\]
This rank bounds the number of separated binary terms
\(f_i(x_0)h_i(y_0)\) needed in a universal sum for arbitrary starts.
It leaves open direct algorithms for one fixed clipped sum, further
restrictions on the endpoints, and nonlinear ways to exploit them.

## A pair of nonwrapping windows at prize size

Take \(m=332192807,\ T=2^{26},\ A=2^{166096418}\). The
[archived factor](proth_eta_erasure.md) \(a=1073743397\) at
\(t=40543234\) gives
\[
  h=2+3t=121629704,\quad b_*=(1+Wh)/a,\quad
  a=5\bmod12,\quad b_*=1\bmod12.
\]
Put \(P=1154361293970885\), the product of the twelve moduli,
\(d=12P,\ N=2^{m-93}\). Compare the two windows of operands
\[
  b_*-dj,\quad 0\le j<N,\qquad
  b_*-dj,\quad N\le j<2N.
\]
Read in increasing order, both have additive index step \(3P\),
which is odd. All operands give identical residue data for the
twelve local weights, including the modulus 27 needed for the row
at 9. Since \(2d\,2^{-93}<6\,2^{-40}\), every operand satisfies
\[
  \frac1{16}<\frac ha-6\,2^{-40}
              <\frac bW<\frac ha+2^{-128}<\frac18 .
\]
Both inner bounds multiplied by \(2^{31}\) have floor 243259051,
so all operands have the same length and 28 leading bits.
They obey \(3T<a<A<b<W,\ ab=2\bmod3,\ ab<3TW\).
The unique inverse of \(a\) in this range is \(b_*\), giving
parities one and zero. Multiplication by the singleton
\(g^{\ell((a-1)/4)}\) preserves the order of the difference, so
the first different product coefficient is exactly at
\(2N-1=2^{332192715}-1\). This example uses a known composite label
in the full divisor sum. It addresses the information in a truncated
Pascal prefix when the local weights and leading bits are given.

## Replay

For \(m=4,\ldots,8\), both signs and steps \(1,3,5\), the replay
checks 4,584 cyclic windows and all start differences within each
family. It computes 1,292 nonempty nonwrapping tables by direct
modular inversion, checks their ranks, and compares 71,004 entries
against binary polynomial products. It verifies 7,920 archived
factors and checks the large example with exact rational endpoints
and modular powering.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_pascal.py
~~~
