# Two compression limits for the determinant coefficients

The [simple-root decoder](grid_parallel_sqprune.md) asks for the first
few coefficients of a determinant. A tempting way to get them is to
represent the permutation \(A:x\mapsto5x\bmod N\) as a small matrix
product over digit pairs, then combine powers and differentiate. A
second approach uses one column of the adjugate at a zero, encoded by
a recurrence along the column.

* After 26 squarings of A, the first approach needs more than
  \(10^{93814165}\) states at one binary cut of a single label. The bound
  also holds for every polynomial of the same degree, including shifted
  powers, geometric sums, and the corresponding first derivative below.
* At any prime label, even a single nonzero adjugate column requires a
  constant-coefficient scalar recurrence of order at least \(N/3\) to
  reproduce its entries in natural order across one period.

These statements apply to explicit intermediate representations.
A calculation targeting just the scalar determinant coefficients could
bypass both. [One-thread controls](grid_parallel_sqjet.py)

## Exact cut ranks of the powers

Pad the permutation matrix by zeros to the full digit rectangle. Write
the input \(x=u+Bh\), output \(y=v+Bg\), with \(0\le u,v<B\).
Flatten the matrix with \((u,v)\) as row index and \((h,g)\) as column.
Its rank is a lower bound on the number of states joining the low and
high digits in a tensor train. Each state gives at most one outer product.
Write \(\rho\) for this rank, over any field.

Take \(B^2\le N,\ \gcd(N,B)=1,\ M=5^m<B\). Then
\[
 M^2\le \rho(A^m)\le M^2+3M,\qquad
 \rho(A^m)=M^2+M\quad\text{if } N=1\bmod B,\ B\ge2M .
\]

Indeed \(Mx=y+jN\) determines \(0\le j<M\). A low pair fixes j
uniquely through \(jN=Mu-v\bmod B\). For a fixed j let u run from
zero to \(B-1\), taking v as the least nonnegative residue. The high
pairs satisfy
\[
 g=Mh+c,\qquad c=\left\lfloor(Mu-jN)/B\right\rfloor .
\]
There are M or \(M+1\) consecutive values of c, because each increment
is zero or one and the total real change before rounding is \(M-M/B\).
Different j have disjoint c ranges since \(N/B\ge B>M\).

Put \(J=\lfloor N/B\rfloor\). Every such c is occupied. Choose
\(h=\lceil-c/M\rceil\ge0\) and \(g=Mh+c\in[0,M)\).
Then \(y<N\), and \(Mx=y+jN<MN\) implies \(x<N\).
Different c have disjoint column supports. At a fixed c every row agrees
on all columns with \(g<J\). Its only possible variation is the column
at \(g=J\), present if \(J=c\bmod M\) and \(v<N-BJ\). At most two
values of c per j permit that column. This gives both inequalities.

For \(N=BJ+1,\ B\ge2M\), the c range at \(j=0\) has M values.
At every \(j>0\) it runs from \(-jJ-1\) to \(-jJ+M-1\), for a total
of \(M^2+M-1\) classes. The sole boundary output is \(y=N-1\).
It occurs once since \(5\nmid N\) on this grid. At the corresponding
low pair \(v=0,\ Mu=j\bmod B\). Thus \(u<B-1\), since \(B-M\ge M>j\).
Increasing u by one leaves c fixed and gives \(v=M\), losing the
boundary column. These two independent rows supply exactly one extra
rank.

## Why linear combinations still require a large representation

If \(P\) has degree \(m\ge1\), subtracting all its lower powers and
using subadditivity gives
\[
 \rho(P(A))\ge M^2-\sum_{i=0}^{m-1}(25^i+3\cdot5^i)
 =M^2-\frac{M^2-1}{24}-\frac{3(M-1)}4>\frac45 M^2 .
\]
The controls used \(A^m\), \((\zeta I-A)^m\),
\(\sum_{i=0}^m\zeta^{m-i}A^i\), and
\(\partial_\zeta\sum_{i=0}^{m+1}\zeta^{m+1-i}A^i\) over the actual
64-bit field. A power itself also resists approximation over the
complex numbers. For a row there are at most \(\lceil N/(BM)\rceil\)
choices of h since j is fixed. For a column, x ranges over B consecutive
inputs, so there are at most two j and at most
\(2\lceil B/M\rceil\) choices of u. The product of the two maximum
counts is at most \(8N/M^2\). This bounds the squared operator norm.
The squared Frobenius norm is N. Thus relative Frobenius error at most
\(\epsilon\) requires rank at least \((1-\epsilon^2)M^2/8\) for a power.

For every balanced label take \(B=2^{166096408}\).
The [size bound](grid_parallel_sqgenerate.md) ensures \(B^2<N\).
After 26 squarings \(m=2^{26}\) and \(2M<B\). The lower bound has
base-ten logarithm 93,814,165.8252. The exact
\(M^2+M\) power formula applies on the [first half](grid_parallel_sqjoint.md).
It also applies on the other half with \(B=3^{104795165}\).

More generally, start with A and scalars and explicitly form polynomial
matrices using sums and binary products. Let \(d=35766915\). The first
degree reaching d lies between d and \(2d-2\). Throughout this interval
\(M<B\), and already \(\log_{10}(4\cdot5^{2d}/5)>50000001\).
This covers alternate polynomial addition chains with the same cut.
Representing a power just by the integer multiplier \(5^m\bmod N\)
requires far less space. A method using those multipliers for scalar
traces is considered [separately](grid_parallel_sqmodeeval.md).

## A different bound on the finished adjugate

Now suppose N is a prime label in the frozen selection. Five is a
[primitive root](grid_parallel_sqgenerate.md), \(q=27\cdot2^{59}+1\)
and \(\zeta=5^{27}\bmod q\). The matrix \(\zeta I-A\) has a
one-dimensional kernel and a nonzero adjugate. Every nonzero column of
the adjugate is proportional to the character
\(\chi(0)=0,\ \chi(5^i)=\zeta^{-i}\) over \(\mathbf F_q\).

Set \(C(X)=\sum_{x=0}^{N-1}\chi(x)X^x\). A linear recurrence of
order \(k\) holding over the N entries gives a nonzero P of degree
at most k such that \(PC=R\bmod X^N-1\) with \(\deg R<k\).
Indeed the convolution coefficients from k through \(N-1\) vanish,
and any wraparound lands below k. Multiplicativity gives
\(C(X^2)=\chi(2)^{-1}C(X)\bmod X^N-1\). Consequently
\[
 P(X)R(X^2)=\chi(2)^{-1}P(X^2)R(X)\bmod X^N-1.
\]
If \(3k<N\) this holds as a polynomial identity. The rational function
\(R/P\) must be constant, since substitution of \(X^2\) doubles its
degree and scaling preserves it.

In a splitting field let w be a primitive N-th root. All N roots are
distinct since \(q\ne N\). For \(1\le j<N\),
\(C(w^j)=\chi(j)^{-1}C(w)\), with \(C(w)\ne0\) since otherwise C
vanishes at every N-th root, including one. Any constant appears at
most \((N-1)/2^{59}\) times among these values. Yet \(PC=R\) with
\(R/P\) constant forces at least \(N-1-k\) matches. This contradiction
proves the claimed bound for one period. The same proof works for any
nontrivial character order dividing \(N-1\) and \(q-1\) here.

## Controls

Sparse elimination gave the following ranks. Independent dense FLINT
elimination agreed on all twelve cases in the first three rows.

| N | B | m | Power | Shifted | Geometric | Derivative |
|---:|---:|---:|---:|---:|---:|---:|
| 97 | 8 | 1 | 29 | 31 | 31 | 31 |
| 577 | 16 | 1 | 30 | 32 | 32 | 32 |
| 1,153 | 32 | 2 | 633 | 661 | 661 | 661 |
| 2,917 | 32 | 2 | 635 | 668 | 668 | 668 |
| 4,097 | 64 | 2 | 650 | 678 | 678 | 678 |
| 13,123 | 81 | 2 | 650 | 678 | 678 | 678 |
| 16,417 | 128 | 3 | 15,631 | 15,727 | 15,727 | 15,727 |

On \(N=37,97,193,257,577,1153,2917\), five traversed the full
nonzero cycle. Using the largest binary order dividing \(N-1\), the
Hankel matrices of the characters had 13, 33, 65, 86, 193, 385 and
973 independent columns, respectively. Direct minors reproduced both
adjugate columns for the first two moduli. One complete run took 2.22
low-priority CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqjet.py
~~~
