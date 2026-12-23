# A shared polynomial near the quarter-power bound

One lattice reduction produces an integer polynomial that vanishes
on **every solution in a dyadic divisor block across all labels**. The unconditional
extraction method can still take a univariate root calculation per
label. Two exact shortcuts worked on nonempty examples, including a
block spanning \(2^{40}\) possible divisor indices and all \(2^{26}\)
labels. The [replay](proth_eta_quarter.py) checks finite instances and
computes sufficient parameters for the full problem.

For \(m=332192807,\ W=2^m\), the method uses
\(W^{1/4+o(1)}\) seeds as \(m\) grows at fixed label width.
Even the most aggressive bound tabulated below takes
\(2^{83057891}\) seeds. This is an improvement over
[paired columns](proth_eta_columns.md) within the divisor enumeration.
The [necessary bound](proth_eta_capacity.md) limits further gains
from polynomial degree or subdivision within this method. The cost
is far outside the [discovery budget](proth_root_budget.md).
The earlier [quarter-precision construction](proth_divisor_quarter.md)
uses a circle for one fixed integer. Here the same relation covers
the whole progression \(1+Wh\) for each seed and size interval.

## The shared congruence

Use \(T=2^{26},\ L=3T,\ h=2+3t,\ 0\le t<T\). The
[histogram tail](proth_eta_histogram.md) counts \(L<a<b\) with
\(ab=1+Wh\). Each pair contributes label \(t\) once. Choose
\(B=2^r>L,\ M=W/B=2^\mu\). For \(a<B\) check the unique possible
\(h=-W^{-1}\bmod a\) on odd \(a>L\).

For each odd \(0<x<B\), put \(z=x^{-1}\bmod B,\ k=(xz-1)/B\).
All remaining pairs have
\[
 a=x+Bj,\qquad b=z+By,\qquad
 F(j,y)=k+zj+xy+Bjy=Mh.
\]
Here \(xy\) means the fixed residue \(x\) times the variable \(y\).
Use \(S\le j<2S\) for dyadic \(S\ge1\). Then \(y\ge1\),
\(S^2<LM/B\) and \(y<LM/(BS)\). Set
\[
 J=4S,\qquad Y=2\max(2,\lceil LM/(BS)\rceil).
\]
The extra room makes exact division by an exceptional component
safe. We have \(8LM\le BJY\le16LM\), so
\(\log_2(JY)<m-2r+32\).

## A lattice with an exact determinant

Use bidegrees at most \((d,d)\), rank \(N=(d+1)^2\).
For \(0\le e\le d\) define
\[
 E_e=\{1,y,\ldots,y^e,jy^e,\ldots,j^ey^e\}.
\]
Include the coefficient rows of \(M^e F^{d-e} E_e\), and also
\(M^d\) times each monomial. On every solution of \(F=Mh\), all
rows are divisible by \(M^d\).

Before multiplying by \(M^e\), the first \(N\) rows form a basis
modulo 2. Indeed \(F=k+j+y\bmod2\). On substituting \(j=k+y\)
the \(2e+1\) members of \(E_e\) have distinct leading degrees
\(0,\ldots,2e\). They complement the multiples of \(F\) times
the preceding bidegree box, by independence and the dimension count
\((e+1)^2-e^2=2e+1\). Induct on \(e\).

Consequently the first square matrix is invertible over
\(\mathbf Z/ M^d\mathbf Z\) before the row multipliers. After them,
its row span modulo \(M^d\) has index \(\prod_e M^{e(2e+1)}\).
The extra monomials lift exactly that span to the integers,
removing any odd determinant factor.
Scale the column of \(j^i y^s\) by \(J^iY^s\). The determinant is
\[
 \Delta=M^{d(d+1)(4d+5)/6}(JY)^{d(d+1)^2/2}.
\]

Write \(\|P\|=\sum |P_{is}|J^iY^s\) for the resulting 1-norm.
The standard LLL first-vector bound and Cauchy–Schwarz give a
nonzero \(H\) with
\[
 \|H\|\le(d+1)2^{(N-1)/4}\Delta^{1/N}.
\]
If this is below \(M^d\), then **\(H(j,y)=0\) over the integers**
on the entire block. A sufficient condition is
\[
 \frac d2\left(\frac{2d+1}{3(d+1)}(m-r)-(m-2r+32)\right)
 >\frac{N-1}{4}+\log_2(d+1).
\]
Thus \(r>\frac{d+2}{4d+5}m+O(d+1)\) suffices with an appropriate
additive term. Taking \(d\) of order \(\sqrt m\) gives
\(r=m/4+O(\sqrt m)\). There are \(B/2\) seeds and \(O(m)\)
blocks per seed. Lattice construction, reduction and the following
extraction cost at most polynomial work per block at fixed \(T\).

| Degree \(d\) | Lattice rank | Sufficient \(r\) |
|---:|---:|---:|
| 1 | 4 | 110,730,960 |
| 2 | 9 | 102,213,197 |
| 4 | 25 | 94,912,257 |
| 8 | 81 | 89,781,868 |
| 32 | 1,089 | 84,921,507 |
| 128 | 16,641 | 83,530,179 |
| 1,024 | 1,050,625 | 83,109,363 |
| 12,885 | 166,048,996 | 83,057,892 |

The table rounds \(\log_2(d+1)\) upward. The replay checks the
actual norm and divisibility of each finite example, including cases
where this worst-case inequality gives no guarantee.

## Extracting all pairs, including exceptional components

For a nonzero polynomial \(P\) of degree \(v\) in \(y\), set
\[
 P^*(j,h)=(x+Bj)^v P\left(j,\frac{Mh-k-zj}{x+Bj}\right),
 \qquad \nu(P)=\min_{c\ne0,\ c\text{ coefficient of }P^*}v_2(c).
\]
At any solution, \(x+Bj\) is odd and \(2^{\nu(P)}\mid P(j,y)\).
This valuation is additive on products. Clearing denominators is
multiplicative and the product of two nonzero polynomials modulo 2
is nonzero. In particular \(\nu(H)\ge d\mu\). Any candidate with
\(\|P\|<2^{\nu(P)}\) gives a valid integer relation. This also lets
us test the squarefree part directly.

For each label specialize \(P^*(j,h)\). If nonzero, enumerate its
integer roots, at most \(2d\), in the block. Each index determines
one possible multiplier by \(h=-W^{-1}\bmod a\). Check the actual
range, residue and order of the pair and deduplicate indices.

If the specialization vanishes identically, then \(F-Mh\) divides
\(P\) over the integers. The substitution is the root of that linear
polynomial in \(y\). Its two coefficients \(x+Bj,\ k+zj-Mh\)
have no common nonconstant factor since \(xz-Bk=1\) and
\(1+Wh\ne0\). Its integer content is 1, so Gauss's lemma applies.
Write \(P=(F-Mh)Q\). We have \(\nu(F-Mh)=\mu\), and the reverse
triangle inequality gives
\[
 \|P\|\ge (BJY-zJ-xY-|k-Mh|)\|Q\|\ge M\|Q\|.
\]
Indeed \(J,Y\ge4,\ x,z<B,\ k<B\) and \(BJY\ge8LM\).
Hence \(\|Q\|<2^{\nu(Q)}\). The quotient itself vanishes at every
solution, including those at this label. Restart with this smaller
polynomial. Each division drops the bidegree, and a nonzero constant
cannot satisfy the strict norm test. This gives unconditional
extraction without assuming independence of two LLL vectors.

## Two ways to skip the label loop

The tangent operator
\[
 \mathcal T=(x+Bj)\partial_j-(z+By)\partial_y
\]
annihilates \(F\). Under the substitution defining \(P^*\) it acts as
\((x+Bj)\,d/dj\) at fixed \(h\). Before cancelling any powers of
\(x+Bj\) the numerator becomes
\((x+Bj)\partial_j P^*-vB P^*\). The cancelled polynomials have
coefficient valuation zero, hence
\(\nu(\mathcal TP)\ge\nu(P)\) when \(\mathcal TP\ne0\).
Also \(\|\mathcal TP\|\le d(2B+x/J+z/Y)\|P\|\).
When the actual strict norm test passes for both polynomials and
\(\operatorname{Res}_y(P,\mathcal TP)\ne0\), every solution is
among the integer roots of one univariate resultant. The replay
tries the squarefree part and the original relation.

For a valid line \(pj+qy+c=0\) with \(pq\ne0\), solve the
linear Diophantine equation and intersect the resulting parameter
interval with \(F=0\bmod M\). This is a quadratic congruence. Remove
the common power of 2 in the coefficients and modulus, then branch
on the low bit of the parameter. For a primitive polynomial with
odd linear coefficient each simple root has a unique lift. With
even linear coefficient at most one low bit works. Thus the
recursion produces at most two progression classes. Given direction
\((u,v)\) and class step \(\lambda\), the second difference gives
\(M\mid 2Buv\lambda^2\). The number of indices per progression is
at most \(1+\sqrt{2BJY/M}=O(\sqrt L)\).

In fact a primitive relation of bidegree at most \((1,1)\) passing
the strict norm test is a line. Write \(P=c+pj+qy+ejy\).
The \(j^2\) coefficient of \(P^*\) gives
\(Bp-ze=0\bmod2^{\nu(P)}\), forcing \(e\) even. Primitivity and
the remaining terms modulo 2 force \(q\) odd. The coefficient of
\(h\) then gives \(\nu(P)\le\mu\). A nonzero \(e\) would cost at
least \(2^{\min(r,\nu(P))}JY\ge2^{\nu(P)}\), a contradiction.
A polynomial in \(j\) alone has valuation zero after removing its
content. A polynomial in \(y\) alone likewise reduces to a nonzero
polynomial in \(k+j\bmod2\).

## Replay

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_quarter.py
~~~

* At \(m=13,17,19\), three complete toy graphs agreed with direct
  factorization on all 18 large pairs and on the twelve parity rows.
  Of 1,070 blocks, 606 used a line and 464 specialized the labels.
  Another 1,000 small quadratic congruences agreed with brute force.
* At \(m=259,\ r=103,\ S=2^{40},\ T=2^{26}\), plant
  \(v=70\cdot2^{65},\ a=2v^2-2v+1\), using
  \((2v^2-2v+1)(2v^2+2v+1)=1+4v^4\).
  The rank-9 calculation yielded a line
  \(j+y-2630667468799\) with norm \(10327248863231\) and
  valuation 68. The congruence solver recovered the unique
  \(j=1315333734399\) and label \(64026666\). This example uses a
  seed chosen from a known composite.
* At \(m=87,\ T=8\), both \(r=33\) and \(r=43\) recovered
  \(a=11795509333313,\ t=2\). For \(r=43\) the squarefree relation
  had bidegree \((3,3)\). Its norm and tangent norm took 78 and
  122 bits, respectively, both with valuation 128. The degree-9
  resultant had one integer root \(j=1\). Multiplying the starting
  relation by \(F-8M\) forced the exceptional division path and
  recovered the same pair.

The two shortcuts depend on the relation found in that block.
The deterministic cost bound includes the full label loop.
