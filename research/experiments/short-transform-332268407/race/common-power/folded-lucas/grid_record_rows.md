# Independent rows in the signed grid

On the [linear grid](grid_record_linear.md), the 8,154,009 labels
that passed through 1,048,575 lose **387,955** more to primes
through 2,097,151. The surviving count is **7,766,054**. The new
strips and their products give **82,595 linearly independent rows**
on the original screened list, for both [signed tests](grid_record_character.md).

Over the full infinite progression the only fixed linear dependencies
among the residue rows come from inversion. Even allowing arbitrary
finite shifts gives no further cancellation. The finite
rank and the infinite theorem have different proofs. Neither sets a
lower bound on the cost of computing one weighted sum by other means.
[Replay](grid_record_rows.py)

## Inverse pairs

Write \(N_j=1+b_jP^2\), where \(P=2^{136279841}-1\) is prime,
\(b_j=2^{59633129}(3j+2)\) and \(0\le j<2^{26}\).
Use \((m,\chi)=(1,\chi_{12})\) or \((2,\chi_3)\), with the quadratic
characters of discriminants \(12,-3\), respectively. Since
\(N_j=17\bmod24\), each character takes values \(\pm1\) on its
divisors, with \(\chi(N_j)=-1\). In \(\mathbf F_P\) put
\[
 A_r(j)=\sum_{\substack{d\mid N_j\\ d=r\bmod P}}\chi(d),
 \qquad r\in\mathbf F_P^\times .
\]
Sending \(d\) to \(N_j/d\) gives \(A_{1/r}=-A_r\) and
\(A_1=A_{-1}=0\). Therefore
\[
 \sum_{d\mid N_j}\chi(d)d^m
     =\sum_{\{r,1/r\},\,r\ne\pm1}(r^m-r^{-m})A_r(j)\pmod P.
\]
Take one representative per pair. Each multiplier is nonzero, since
\(P=3\bmod4\) and \(r^{2m}=1\) forces \(r=\pm1\).

## Exact strips at small rational residues

Suppose \(N=1+bP^2\), \(1\le b\le B\), \(8R^3B<P\).
For coprime \(1\le x,y\le R\), a divisor with residue \(x/y\bmod P\)
can occur only as follows.

* If \(y=1\) and \(x\mid N\), the divisor \(x\) occurs.
* If \(x=1\) and \(y\mid N\), the divisor \(N/y\) occurs.

Residue \(-x/y\bmod P\) is always empty. In particular a small
integer \(2\le r\le R\) gives precisely the strip
\(A_r(j)=\chi(r)[r\mid N_j]\).

Indeed let \(de=N\). For the positive residue write
\(yd=x+tP,\ xe=y+uP\) with \(t,u\ge0\). If one is zero, coprimality
gives exactly the cases above. Otherwise \(tu\le xyB\) and
\(xu+yt=0\bmod P\), impossible since
\(0<xu+yt\le(x+y)tu<P\).
For the negative residue write \(yd=tP-x,\ xe=uP-y\) with
\(t,u\ge1\). The two factors exceed \(tP/2,uP/2\), respectively,
so \(tu<4xyB+4xy/P^2\) and integrality gives \(tu\le4xyB\).
Again \(0<xu+yt\le8R^3B<P\), contradicting the same congruence.

The record grid permits \(R=2^{25548893}\), since
\(B<2^{59633157}\) and \(3+3\cdot25548893+59633157<136279841\).
Only \(R=2^{84}\) is needed for the measurements below.

## The measured finite rank

Retain the columns on the previous survivor list, in their original
order. Let \(\mathcal Q\) be the 73,586 primes in
\([2^{20},2^{21})\). For every \(q\in\mathcal Q\) the row hits
one residue of the label index,
\[
             j=(-2-L^{-1})/3\bmod q,\qquad L=2^{59633129}P^2.
\]
Exactly 73,322 of these strips are nonempty on the retained list.
The replay checks divisibility by \(q^2\) separately at the single
possible index for each nonempty strip. No retained column has a
repeated factor in this interval.

| Distinct factors in the interval | Labels |
|---:|---:|
| 0 | 7,766,054 |
| 1 | 378,586 |
| 2 | 9,210 |
| 3 | 158 |
| 4 | 1 |

For instance \(j=62932364\) has all four factors
\(1065131,1301323,1511743,1746007\).
Write \(Y_j=\prod_{q\in\mathcal Q,\,q\mid N_j}q\).
Then \(Y_j<2^{84}\) throughout. Among \(Y_j>1\), there are 73,226
distinct single-prime products and 9,369 distinct larger products.

Consider all rows indexed by \(1<r\le2^{84}\) with all prime factors
in \(\mathcal Q\). The strip lemma gives
\[
                   A_r(j)=\chi(r)[r\mid Y_j].
\]
Each column depends only on \(Y_j\), and \(Y_j=1\) gives the zero
column. For every other distinct value \(Y\), take the row \(r=Y\)
and one column of that type. Sort both in increasing order.
The resulting square matrix is upper triangular with diagonal
\(\chi(Y)=\pm1\). Thus this family has exact rank **82,595**.
The same holds after multiplying each row by \(r^m-r^{-m}\) or
grouping with its negative residue, since the latter is empty.
This bounds the rank of the whole finite matrix from below.

The contribution to the signed sum from these inverse pairs contracts
to one expression per distinct product. Writing \(Y=Y_j\), it is
\[
 \sum_{r\mid Y}\chi(r)(r^m-r^{-m})
      =(1-\chi(Y)Y^{-m})\sum_{r\mid Y}\chi(r)r^m \pmod P .
\]
The \(r=1\) term contributes zero. For \(Y>1\) both factors on the
right are nonzero. In the first factor \(1<Y^m<P-1\). The integer
sum in the second is a product of nonzero terms \(1+\chi(q)q^m\)
of total absolute value at most \(Y^{m+1}<P\).
Every new survivor has \(Y=1\), where this part of the sum vanishes.
Its remaining rows still require evaluation.

The replay reconstructs the prior mask and verifies its published
digest. It computes \(L\) both as a product and as three binary
powers modulo each tested modulus. The new mask, one for a survivor
and packed low bit first in increasing index order, has SHA-256
**d9ec16c104235a5bca63a67171cdb5c84b02c5df99e620f5bca23461a4758de6**.

## Exact rank on the infinite progression, including shifts

Let \(P>3\) be prime. Take any progression \(n_j=a+Mj\), \(j\ge0\),
where \(a>0\), \(24P\mid M\), \(\gcd(a,M)=1\),
\(a=17\bmod24\) and \(a=1\bmod P\). This includes extending the
linear grid to all \(j\ge0\). Define \(A_r\) as above using \(n_j\).
Choose one representative per nonfixed inverse pair. The
\((P-3)/2\) series
\[
                   \sum_{j\ge0}A_r(j)z^j
\]
are linearly independent over \(\overline{\mathbf F}_P(z)\), even
modulo rational functions.

To prove this, clear denominators in a putative relation. In every
sufficiently large degree it reads
\(\sum_{h,r}c_{h,r}A_r(j+h)=0\) for a finite set of integer offsets.
Fix one offset \(h_0\) and one pair \(r,1/r\). We can make all
unwanted offsets vanish and leave exactly that pair at \(h_0\).

For each \(h\ne h_0\), take a distinct prime
\(\ell_h=1\bmod24P\) larger than \(M\) and all offset differences,
using Dirichlet's theorem on primes in progressions. Require
\[
              n_{j+h}=\ell_h^{P-1}\pmod{\ell_h^P}.
\]
These simultaneous conditions on \(j\) are possible by the Chinese
remainder theorem. Each unwanted value has exact exponent \(P-1\)
at its assigned prime. Multiplying every divisor of the remaining
cofactor by \(1,\ell_h,\ldots,\ell_h^{P-1}\) repeats the same
residue and sign \(P\) times. Every row at this offset is zero.

The target \(n_{j+h_0}\) now runs over a progression \(a'\bmod M'\)
with \(M'=M\prod_{h\ne h_0}\ell_h^P\). It is primitive, since
\(n_{j+h_0}=M(h_0-h)\ne0\bmod\ell_h\) at every added prime.
Choose a prime \(u=r\bmod P,\ u=1\bmod24\) coprime to \(M'\),
then an arbitrarily large prime \(v=a'/u\bmod M'\), again by
Dirichlet's theorem. Now \(uv\) is a target value, with
\(v=17\bmod24\) and \(v=1/r\bmod P\). The terminal divisors
\(1,uv\) cancel. The two others give \(A_r=1,\ A_{1/r}=-1\).
Thus \(c_{h_0,r}=0\), proving independence.

These constructed witnesses can lie far beyond the finite grid.
The proof excludes fixed linear cancellations and rational shift
filters on the full progression. It leaves open nonlinear transforms
and faster ways to obtain a selected finite coefficient.

## Scaled checks

The replay constructs a semiprime for every nonfixed inverse pair
at \(P=7,31,127\), and isolates one middle position with both
neighbors forced to vanish at \(P=7\). It also checks 1,294 signed
fractions at each of 80 labels with \(P=2^{31}-1\) using complete
factorizations, then runs the finite record screen using small residues.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_rows.py
~~~
