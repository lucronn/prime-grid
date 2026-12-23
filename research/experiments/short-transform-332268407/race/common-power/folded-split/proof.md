# A shared recurrence for the inverse graph and its exact length

The [batch parity calculation](../folded-square/batch.md) seeks coprime
factorizations \(ab=kQ-1\) with \(Q=2^{332192808}\) and \(k\equiv5\bmod6\).
One possible order of operations is to compress the multiplication
congruence, then impose the size and coprimality restrictions. Even
after fixing the residue of \(k\), a shortest common linear recurrence
for the entire congruence has length strictly between
\(2^{166096374}\) and \(2^{166096375}\) in the model below.

## Keeping the candidate progression in the congruence

Set \(A=2^s,\ s\ge3,\ Q=A^2\). Each successful factorization has
\(ab\equiv7\bmod8\), so exactly one orientation has \(a\equiv1\bmod4\).
The congruence with the prescribed progression is
\[
 ab\equiv5A^2-1\pmod{6A^2}.
\]
Write \(a=r+6Au,\ b=t+6Av\) with \(0\le r,t<6A\).
The low coordinate \(r\) is coprime to six and \(1\bmod4\).
Determine \(t\) uniquely by \(rt\equiv5A^2-1\bmod6A\).
If \(c=(rt-5A^2+1)/(6A)\), the remaining equation is
\[
 tu+rv+c\equiv0\bmod A,\qquad
 v\equiv r^{-2}u-cr^{-1}\bmod A.
\]
This uses \(t\equiv-r^{-1}\bmod A\). Use one full period
\(0\le u,v<A\). The matrix has one row per \(r\) and a column per
\((u,v)\). Its entries are the indicators of this last congruence.

The slopes \(r^{-2}\) range over all \(1+8i\) for \(0\le i<A/8\).
Indeed the units \(1\bmod4\) form a group of size \(A/4\), with
squaring kernel of size two, since \(2\) divides \(r+1\) exactly once.
Their squares are \(1\bmod8\), and cardinality gives equality.
Each such low residue can be lifted modulo \(6A\) coprime to three.

## Shortest common monic recurrence

Pack the \(v\) coordinate into
\(R=\mathbf F_2[Y]/(Y^A-1)=\mathbf F_2[Y]/((Y+1)^A)\).
Every row is the sequence
\[
 f_r(u)=Y^{-cr^{-1}} \lambda_i^u,\qquad \lambda_i=Y^{1+8i}.
\]
The first factor is a unit. Consequently a monic polynomial in the
forward shift annihilates every row precisely when it vanishes at
all \(\lambda_i\). Define
\[
 V(n)=8\sum_{j=1}^n 2^{v_2(j)}
     =8\left(n+\sum_{\ell\ge1}2^{\ell-1}
                     \left\lfloor n/2^\ell\right\rfloor\right),
 \qquad D=\min\{n:V(n)\ge A\}.
\]
Here \(V(0)=0\) and \(D\le A/8\). An explicit shortest recurrence is
\[
 P_D(T)=\prod_{i=0}^{D-1}(T-\lambda_i).
\]

To prove this, use valuation in powers of \(Y+1\), capped at \(A\).
For \(i\ne j\) the valuation of \(\lambda_i-\lambda_j\) equals
\(8\cdot2^{v_2(|i-j|)}\) by Frobenius. Thus for \(i\ge n\), the
valuation of \(P_n(\lambda_i)\) is at least \(\min(A,V(n))\).
The \(n\) consecutive positive differences contain at least
\(\lfloor n/2^\ell\rfloor\) multiples of each \(2^\ell\). Equality
holds at \(i=n\) when that index exists. Earlier indices are roots
by construction. This proves the upper bound.

For the lower bound, suppose a monic polynomial of degree \(d<D\)
vanishes on every slope. Expand it in the monic Newton basis
\(\sum_{j=0}^d b_jP_j\), where \(b_d=1\). Evaluating successively
at \(\lambda_0,\ldots,\lambda_d\) forces \(b_j\) to be divisible by
\((Y+1)^{A-V(j)}\). Indeed all earlier terms already vanish at every
slope by the valuation bound and the later terms vanish there by
construction. The condition at \(j=d\) contradicts \(b_d=1\).

## A binary rank bound

Even an arbitrary linear summary separating the low row from the
high coordinates needs at least \(D\) binary dimensions to represent
the whole matrix. Select one row for each of the first \(D\) slopes.
In a putative zero XOR, fix a contributing row \(i\). Apply the
forward-shift polynomial \(\prod_{0\le j<D,\,j\ne i}(T-\lambda_j)\)
at \(u=0\). All the other rows vanish. The surviving valuation is
\[
 V(i)+V(D-1-i)\le V(D-1)<A
\]
by superadditivity of the floor sums. This contradicts a zero XOR.
The argument needs only \(D\) consecutive \(u\) columns with all
\(v\) coordinates available.

Since \(V(2^h)=4(h+2)2^h\) and \(V(2^h-1)=4h2^h\), the exact length
has order \(A/\log A\). At \(s=166096404\) these two evaluations give
the strict bounds above. This is an obstruction to a common linear
summary of the full inverse relation. Early truncation to the candidate
range, a nonlinear algorithm, or a method computing only the final
parity could avoid representing this matrix. In particular when
\(u,v>0\), the size condition gives \(36uv<k\) and removes most columns.

## Independent checks

The [checker](check.py) uses inverses modulo the entire \(6A^2\)
to reconstruct all rows for \(s=3,\ldots,8\). It then uses ordinary
binary elimination on the cyclic coefficient equations to check
existence at \(D\) and failure at \(D-1\). A shorter recurrence could
be multiplied by a power of \(T\) to give one at \(D-1\).
Separately it computes the binary rank of each full indicator matrix.

| \(A\) | Least recurrence | Binary rank | Rows |
| ---: | ---: | ---: | ---: |
| 8 | 1 | 4 | 8 |
| 16 | 2 | 9 | 16 |
| 32 | 3 | 24 | 32 |
| 64 | 4 | 56 | 64 |
| 128 | 8 | 121 | 128 |
| 256 | 15 | 249 | 256 |

The [saved output](result.json) includes the symbolic target bounds.
Run from the parent directory with Python 3.

    rtk proxy nice -n 19 python3 -B folded-split/check.py
