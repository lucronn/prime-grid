# How many binary shifts does a Proth witness need?

On every nonsquare multiplier in the [screening campaign](proth_root_budget.md),
**17 shared shifts of signed 64-bit chunks are insufficient** for either
an exact two-square representation or a modular square root of \(-1\)
in the ranges below. The exact representation bound even excludes eight
shared shifts of 150,000-bit chunks. The shifts can depend on the input.
This limits sparse output formulas. It gives no runtime bound on an
algorithm producing dense coordinates. [Integer replay](proth_chunks.py)

Write
\[
 n=1+k2^m,\quad m=332\,192\,752,\quad k=5^{24}v<2^b,\quad b=86,
 \qquad v=1+6j,\quad 0\le j<2^{27}.
\]
Assume \(v\) is nonsquare. For a square multiplier \(v=w^2\) the two
shifts \(0,m/2\) already suffice, since
\(n=1+(5^{12}w2^{m/2})^2\). The [population model](proth_rough.md)
omits the 597 surviving square multipliers.

Each of \(P,Q,R\) is a sum over the same \(s\) distinct positions
\(e_i\), with coefficients of absolute value less than \(2^h\).
Coefficients can be zero or negative. Subtract the smallest shift
from every position, giving \(e_0=0\). This rescaling preserves both
targets below since \(n\) is odd. Put \(L=h+\lceil\log_2 s\rceil\).

* **Exact norm.** Allow arbitrary shift positions. Even rational
  coordinates \(A=P/R,\ B=Q/R\), with any nonzero \(R\), cannot
  satisfy \(A^2+B^2=n\) if
  \[
                  s(b+1+2L)2^{s-1}<m.                           \tag{1}
  \]
* **Modular root.** Take \(e_i<m+b\), \(\gcd(Q,n)=1\), and
  \(W=2,4,8,\ldots\). Then \((P/Q)^W=-1\bmod n\) is impossible if
  \[
                  s\big(2+b(W-1)+WL\big) W^{s-1}<m.              \tag{2}
  \]

The [earlier algebraic lift](lifts.md) treats modular targets over
several families. The comparison here uses its Proth \(D=1\) column
and the same 64-bit coefficient limit. Entries count excluded shifts.

| \(W\) | Earlier modular bound | (2) |
|---:|---:|---:|
| 2 | 11 | 17 |
| 4 | 7 | 9 |
| 8 | 5 | 6 |
| 16 | 4 | 4 |
| 64 | 3 | 3 |
| 256 | 2 | 2 |

At the campaign's last step \(W=128\), (2) excludes two shifts.
Equation (1) also covers nonprimitive norm representations and common
denominators divisible by \(n\). At \(h=64,s=17\) its left side is
250,675,200. At \(h=150\,000,s=8\) it is 307,295,232.

## A bound from separated groups of exponents

Suppose an exact equality \(\sum_j c_j2^{g_j}=0\) has integer
coefficients with \(\sum_j|c_j|<2^H\) and nonnegative integer
exponents. Sort the terms by exponent and split at gaps greater than
\(H\). Each group sums to zero. At a gap the lower sum is divisible
by the power of two starting the upper group, yet its magnitude is
smaller than that power.

Here the exponents \(g_j\) are integer linear forms in
\(e_1,\ldots,e_{s-1},m\). Within each group make a matrix row from the
difference of consecutive forms. Each row evaluated on the actual
positions has magnitude at most \(H\). A vector \(w\) in the kernel
assigns the same displacement \(g_j(w)\) to every term of a group.
Thus for integral \(w\)
\[
                    \sum_j c_j2^{g_j} Z^{g_j(w)}=0              \tag{3}
\]
as a Laurent polynomial.

Suppose every kernel vector has \(w_m=0\). It suffices to prove this
for integer vectors by rational elimination. Assume that after deleting
the \(m\)-column, each row is a difference of sums of at most \(W\)
coordinate vectors per side. Pad with zeros using \(e_0=0\). Each row
is then a sum of \(W\) differences of two coordinate vectors.
Every square minor of size \(u\) in these remaining columns has
absolute value at most \(W^u\). Expand multilinearly in the rows.
Each of the \(W^u\) determinants is an incidence minor with absolute
value at most one. Indeed a row with at most one entry permits expansion
or gives zero, and if every row has two entries the row sums vanish.

Take \(r\) independent rows spanning the row space. The \(m\)-column
is independent of the other columns, since a dependence using it would
give a kernel vector with \(w_m\ne0\). Complete that column to an
invertible \(r\)-column submatrix. Solve on these columns with the
actual row values on the right, setting the remaining variables to
zero. The value of \(m\) is forced to be the original one. Cramer's
rule, expanding in the replaced column and using a nonzero integral
denominator, gives
\[
                     m\le r H W^{r-1}.                           \tag{4}
\]

## The Gaussian obstruction

Write \(C=k2^m\). For every positive integer \(\Delta\),
\(F=1+C Z^\Delta\) is irreducible over \(\mathbb Q(i)\). Some odd
prime divides \(k\) to an odd power \(t<86\) since \(v\) is nonsquare.
A Gaussian prime above it has the same valuation \(t\), and \(1+i\)
has valuation \(2m\) on \(C\). Since \(m=16\cdot151\cdot359\cdot383\),
\(\gcd(2m,t)=1\). If the reciprocal \(Z^\Delta+C\) has a monic
factor of degree \(d>0\), the \(\Delta\)-th power of the factor's
constant term is \(\pm C^d\) by multiplying its roots. The two
valuations force \(\Delta\mid d\). This proves irreducibility.

For rational Laurent polynomials \(U,V\), divisibility of
\(U^2+V^2\) by \(F\) therefore implies divisibility of both \(U,V\).
The factors \(U+iV,U-iV\) are conjugates and \(F\) is fixed by
conjugation. Repeated division shows the multiplicity of \(F\) in
any nonzero such sum is even.

## Exact norms

Expand \(P^2+Q^2-R^2-k2^m R^2=0\) before combining terms.
The coefficient mass is less than \((k+3)2^{2L}\), so take
\(H=b+1+2L\). Each exponent is a sum of two shifts, possibly plus
\(m\). If the kernel allows \(w_m\ne0\), take an integral vector
with \(w_m=\Delta>0\). Replace each \(2^{e_i}\) by
\(2^{e_i} Z^{w_i}\), with \(w_0=0\). Equation (3) gives
\[
             P(Z)^2+Q(Z)^2=F R(Z)^2 .
\]
Here \(R(1)\ne0\). The two multiplicities of \(F\) have opposite
parities, a contradiction. Now (4) with \(W=2,r\le s\) proves (1).

## Modular roots

If there are high shifts \(e_i\ge m\), replace each \(2^{e_i}\)
by \(-2^{e_i-m}/k\) using \(2^m=-1/k\bmod n\). This turns each
high shift into a constant and removes its variable. Write \(D=W\)
in this case, and \(D=W-1\) when all shifts are low.

Expand \(k^D(P^W+Q^W)\) with those replacements. In one term let
\(t\) be the number of high shifts, and write the sum of the low
shifts as \(dm+u,\ 0\le u<m\). Then \(t+d\le D\). Replace
\(2^{dm+u}\) by \((-1/k)^d2^u\). Besides the product of the original
chunk coefficients, the resulting integer coefficient is
\[
       (-1)^{t+d} k^{D-t-d}
       2^{\sum_{\rm high}(e_i-m)} .
\]
Its displayed factor has absolute value at most \(2^{bD}\).
The folded sum \(S\) has coefficient mass \(M_0<2^{1+bD+WL}\).
All remaining exponents \(u\) are below \(m\).

For a successful modular root, \(S=z n\) for an integer \(z\).
As \(|S|\le2^{m-1}M_0\), we have \((1+k)|z|\le M_0\).
Append \(-z\) and \(-zk2^m\) to obtain the exact zero sum for
(3) with \(H=2+bD+WL\). Each exponent \(u\) uses the linear form
given by its low shifts minus \(dm\), with \(d\) fixed at its
original value.

If \(w_m=\Delta>0\) were possible, form \(P_*(Z),Q_*(Z)\) by giving
each low shift the displacement \(w_i\) and keeping the replaced high
terms constant. Modulo \(F\) we have \(2^m Z^\Delta=-1/k\).
Consequently the displaced folded terms in (3) agree modulo \(F\)
with \(k^D(P_*^W+Q_*^W)\), and the appended terms sum to \(-zF\).
Applying the Gaussian obstruction to \(P_*^{W/2},Q_*^{W/2}\) forces
\(F\mid Q_*\). Clear the denominator by \(k\) and any negative powers
by a monomial. As \(F\) is primitive, Gauss's lemma gives divisibility
over the integers. Evaluation at 1 now gives \(n\mid kQ_*(1)\),
contradicting \(kQ_*(1)\equiv kQ\bmod n\) with both factors units.

When all shifts are low, (4) gives the desired bound with
\(r\le s\) and \(H_0=2+b(W-1)+WL\). A high shift gives
\(r\le s-1\) and \(H=H_0+b\le W H_0\), so the same bound suffices.

## Controls

The replay checks all 51,672 distinct-row minors at sizes two and
three for degree two and at size two for degrees four and eight,
up to row order. All four maximum absolute determinants equal the
corresponding powers in (4). A scaled representation of 7,340,033
checks three separated zero groups. Eight true modular roots of
13,631,489 check the folding arithmetic at powers 2, 4, 8 and 128,
including an added \(2n\) to exercise the high-shift branch.

At \(n=1+13\cdot2^{256}\), set membership exhausts the ordered
two-shift formulas with chunk coefficients from \(-3\) to 3. The
second shift runs from 1 through 512 for norms and through 259 for
modular roots. All 59,002,174 norm formulas with nonzero denominator
and 1,156,008 modular formulas with unit denominator at powers 2 and 4
fail. Switching the multiplier to 9 gives both a two-shift norm and
a modular square root, illustrating the nonsquare hypothesis.

    rtk proxy nice -n 19 python3 -B proth_chunks.py
