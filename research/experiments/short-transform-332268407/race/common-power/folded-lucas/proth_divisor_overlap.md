# The size of a digit-by-digit calculation of the coefficient at one

The [power histogram](proth_divisor_fourier.md) has a coefficient test
at exponent one. One proposed way to sum it is to recognize qualifying
binary inputs with a deterministic layered graph and count paths through
that graph. Even for a single prime label, the version with 46 initial
squarings needs **more than \(2.4\cdot10^{22}\) state occurrences** across
its layers, in every fixed bit order. Processing that many individual
states in one year requires more than \(7.6\cdot10^{14}\) states per
second. The calculation below concerns that explicit graph. It leaves
methods computing just the sum, and the [quadratic XOR](proth_divisor_orbit.md),
open. [Replay](proth_divisor_overlap.py)

## From bit cuts to shifted subgroups

Suppose \(r\) is a prime candidate in either [anchored block](proth_divisor_channels.md).
Put \(b=2^s,\ E=b\ell\), with anchor \(\ell\) and \(0\le s\le118\).
Then \(E\mid r-1\). Extend the predicate by zero outside \(0\le x<r\)
on a binary word of the bit length of \(r\). Compute
\[
   f(x)=[x^E=1\bmod r]-[x^b=1\bmod r].
\]
It has \(K=E-b\) ones, all in the subgroup \(H\) of \(E\)-th roots of
unity. Bound the intersection of any \(k\) distinct translates of
\(H\) by \(\lambda_k\).

At a cut in the bit order write the index as \(x=u+v\), with the
prefix specifying \(u\) and suffix specifying \(v\) on disjoint bits.
Prefixes with positive completions have \(u<r\) and are distinct
modulo \(r\). Their positive suffixes are also distinct modulo \(r\).
At most \(k-1\) prefixes having more than \(\lambda_k\) positive
completions can reach any given state. Otherwise the identical suffix
sets violate the intersection bound.

In the binary tree branch only at prefixes with more than
\(\lambda_k\) completions. If \(S\) is the total number of nonterminal
states summed across the layers, this gives at most \(1+(k-1)S\)
leaves. Thus
\[
      K\le (1+(k-1)S)\lambda_k .
\]
Peak width is at least \(S/(332192816+3225)\).
If outputs beyond \(r-1\) are arbitrary, fix the most significant
bit to zero. For \(s>0\) at least \(K/2\) ones remain, by pairing
\(x\) with \(r-x\). The same argument then uses \(K/2\).

## An explicit multi-shift bound

Use distinct shifts \(a_1,\ldots,a_k\) in \(\mathbf F_r\) and
integers \(L,A,D>0\). Put \(T=\binom{L+k}{k}\). Require
\[
 \begin{split}
  A-1+EL&<r,\quad D<r,\\
  (T-1)(A-1)+(k-1)\binom{T-1}2&<EL,\\
  AD+(k-1)\binom D2&<AT.
 \end{split}
\]
Consider polynomials of the form
\[
 \Psi(X)=\sum_{\substack{\mathbf u\ge0\\|\mathbf u|_1\le L}}
     P_{\mathbf u}(X)\prod_j (X+a_j)^{E u_j},\qquad
           \deg P_{\mathbf u}<A .
\]
For the derivative of order \(i<D\), multiply by
\(\prod_j(X+a_j)^i\). After differentiating, factor out the
original powers of the linear factors term by term. At every common
point those powers equal one. The resulting polynomial has degree at
most \(A-1+(k-1)i\). Making it identically zero costs at most
\(A+(k-1)i\) linear conditions. There are fewer conditions than
coefficients, so some nonzero coefficient vector works. This is a
Stepanov auxiliary polynomial argument. [Related multi-shift work](https://arxiv.org/abs/1302.3839)

To see that this vector produces a nonzero polynomial, suppose there
were a minimal scalar dependence among \(t\ge2\) nonzero summands.
Subtract the minimum exponent index in each coordinate from every
index vector by dividing out the common factors. The normalized
vectors \(u_i\) are distinct and have maximum norm \(M_0\le L\).
After absorbing the dependence coefficients, take the Wronskian of
any \(t-1\) summands. All omissions give the same determinant up to
sign. It is nonzero since the summands kept are independent and
have degrees less than \(r\). Indeed a change of basis gives distinct
leading degrees, whose falling-factorial determinant is Vandermonde.

Write \(J=\binom{t-1}2\). Omitting a vector of largest norm bounds
the degree above by
\[
     (t-1)(A-1)+E\big(\sum_i |u_i|_1-M_0\big)-J .
\]
At \(-a_j\) omit a vector with zero \(j\)-th coordinate instead.
The order of vanishing is at least \(E\sum_i u_{ij}-J\), since the
total loss from differentiating is at most \(J\). Summing over the
distinct points and comparing with the degree gives
\[
 E M_0\le(t-1)(A-1)+(k-1)J.
\]
But \(t\le\binom{M_0+k}k\) and
\((\binom{u+k}k-1)/u\) is increasing for positive integers \(u\)
by its nonnegative polynomial coefficients. Hence
\(M_0\ge L(t-1)/(T-1)\), contradicting the second parameter inequality.
The constructed polynomial therefore has at least \(D\)-fold roots
at all common points, proving
\[
               \lambda_k\le\left\lfloor\frac{A-1+EL}{D}\right\rfloor .
\]

## Bounds and controls

The replay takes \(E_0=2^{124+s}\) for choosing \(A,D\) at both
anchors. Take the largest \(A\) satisfying the independence inequality
at \(E_0\), then the largest \(D\) allowed by the coefficient count.
Use the actual \(E\) for the degree and the number of ones. The
last row allows arbitrary out-of-range outputs.

| \(s\) | \(k\) | \(L\) | Total states exceed | Peak width exceeds |
|---:|---:|---:|---:|---:|
| 0 | 12 | 204 | \(5.23\cdot10^{15}\) | \(1.57\cdot10^7\) |
| 46 | 16 | 287 | \(2.43\cdot10^{22}\) | \(7.32\cdot10^{13}\) |
| 58 | 17 | 310 | \(2^{80}\) | \(4.09\cdot10^{15}\) |
| 116 | 22 | 413 | \(4.20\cdot10^{32}\) | \(2^{80}\) |
| 118 | 22 | 427 | \(4.13\cdot10^{32}\) | \(2^{80}\) |

Dense coefficient matrices over fields of sizes 193, 769 and 3,329
had full ranks 70, 120 and 460 respectively. All 18,336 unordered
shift triples containing zero at order 64 in the first field had
intersection at most 11, against the bound 26. A separate check
included 320 additional shift selections in the two larger fields.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_divisor_overlap.py
