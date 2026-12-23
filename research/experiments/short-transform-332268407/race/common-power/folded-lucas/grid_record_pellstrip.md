# Why the Pell reflections fail to pair screened midpoints

On the [shifted Prime Grid](grid_record_neighbor.md), set
\[
 M=2^{(s-1)/2}(2^p-1),\qquad A=536838145,\quad Y=Ma,\quad N_a=2Y^2-1,
\]
where \(s=111062969,\ p=110564921\). Consider the 327,646 surviving
odd midpoints \(a\le A\) screened through \(A\). The Pell count
below gives the desired divisor-pair parity. Its simplest
translations align one known solution at every midpoint, yet
send every other solution outside the strip. A larger family of
integer matrix symmetries admits **no match at all** between
nontrivial solutions at different screened midpoints.
[Replay](grid_record_pellstrip.py)

## The count and the known solution

There is an exact identity
\[
 \frac{\tau(N_a)}2=\#\{(x,y)\in\mathbf Z^2:0<x<y,\ 2y^2-x^2=N_a\}.
\]
Each prime dividing \(N_a\) splits in \(\mathbf Z[\sqrt2]\), since
two is a square modulo it. This ring is norm Euclidean by rounding
each of the two rational coefficients to the nearest integer.
Distributing each prime power between conjugate factors gives
\(\tau(N_a)\) ideals of norm \(N_a\). Choose a generator of norm
\(-N_a\) using the unit \(1+\sqrt2\), then the sign giving \(y>0\).
Powers of \(3+2\sqrt2\) move the generator \(x+y\sqrt2\) into
\(-y<x<y\) uniquely. Indeed the ratio
\((y\sqrt2+x)/(y\sqrt2-x)\) lies between \(3-2\sqrt2\) and
\(3+2\sqrt2\) there and a unit step multiplies it by
\((3+2\sqrt2)^2\). The endpoints would make \(N_a\) a square,
impossible modulo eight. Conjugation with sign adjustment pairs
opposite nonzero \(x\).

Keeping only coprime coordinates forces each entire prime power
to one side, giving \(2^{\omega(N_a)-1}\) points. Its parity is
exactly the primality bit here. In fact \(N_a\) cannot be a proper
power. For \(N_a=z^e\) the exponent would be odd, and
\(2^s\mid z+1\) since \((z^e+1)/(z+1)\) is odd. This would give
\(N_a\ge(2^s-1)^3>N_a\) by the shifted parameters.

Every midpoint contributes the point \(x=1,\ y=Y\). Put \(b=y-Y\).
Then \(b\) is even and nonnegative, and
\[
                    x^2=1+4Mab+2b^2 .
\]
At fixed \(b\) the maps \(x'=x+2Mkb,\ a'=a+kx+Mk^2 b\) preserve
the equation for every integer \(k\). They shift the known point
from \(a\) to \(a+k\). For \(b>0\), \(x<Mb/2\) by \(M>2^{166096404}\)
and \(A<2^{29}\). Thus every nonzero \(k\) gives \(a'>A\).
Allowing the reflection \(x\mapsto-x\) gives the same bound.

## A larger group of reflections

Represent a point by
\[
 T=\begin{pmatrix}x&2(y+Y)\\Y-y&-x\end{pmatrix},\qquad
 J=\operatorname{diag}(1,-2).
\]
Then \(T^2=I\). Consider any \(g\in\mathrm{GL}_2(\mathbf Z)\)
such that
\[
 g^tJg=cJ\bmod M,\qquad
 \text{every entry of }g\bmod M\text{ has a representative in }[-B,B],
 \qquad B=2^{83048168}.
\]
For nontrivial points of two distinct screened labels we have
\[
                          T'\ne\pm gTg^{-1}.
\]
This includes every \(g=\pm I\bmod M\). It also covers matrices
congruent modulo \(M\) to multiplication by
\((1+\sqrt2)^j\) for \(|j|\le65000000\). The matrix of a unit
\(u+v\sqrt2\) has rows \((u,2v),(v,u)\) and scales \(J\) by its
norm. Its entries are bounded by \(2(1+\sqrt2)^{|j|}\), and
\((1+\sqrt2)^{65}<(29/12)^{65}<2^{83}\).

To prove the claim, write \(\langle u,v\rangle=u^tJv\) and
\(Q(u)=\langle u,u\rangle\). Since \(x\) is odd and \(y,Y\) are
even, the complementary eigenprojections \((I\pm T)/2\) are
integral. Their images give an integer eigenbasis
\([u\ v]=\left(\begin{smallmatrix}r&s\\c&d\end{smallmatrix}\right)\)
of determinant one, ordered by eigenvalues \(1,-1\).
Multiplying out gives
\[
 rs=-(y+Y),\quad 2cd=Y-y,\quad
 \langle u,v\rangle=-2Y,\quad Q(u)Q(v)=2N_a .
\]
For \(x>1\) both \(c,d\) are nonzero. The top equations for the
eigenvectors give \(|r|>2|c|,\ |s|>2|d|\) since \(x<y\).
Thus \(Q(u),Q(v)\ge7\) and, in the maximum norm,
\[
                         \|u\|\|v\|=y+Y<3MA .
\]
The product and magnitude statements also hold after changing
either vector sign or interchanging them.

Suppose a match exists. Then \(u'=gu,v'=gv\) are such an eigenbasis
at the second label, up to signs and order. Let \(R\) be the
small representative matrix of \(g\bmod M\). We have
\(432 B^2 A^2<M\). Hence \(\det R=\det g\) and
\(R^tJR=\pm J\) over the integers. Indeed the off-diagonal entry
and the combination of diagonal entries that should vanish are at
most \(9B^2\) in magnitude. The exact scalar is then fixed up to
sign by taking determinants.

Distinct screened labels have coprime \(N_a,N_{a'}\). A common
prime would divide \((a-a')/2\) or \((a+a')/2\), both nonzero
with magnitude at most \(A\). Consequently \(Ru\ne u'\), since
equality would give a shared absolute form value of at least seven
dividing both \(2N_a\) and \(2N_{a'}\). Likewise \(Rv\ne v'\).

In each of \((Ru,u')\) and \((Rv,v')\) the two vectors differ by
a nonzero multiple of \(M\), so one has norm at least \(M/2\).
But
\[
         \|Ru\|\|Rv\|<12 B^2 M A,\qquad \|u'\|\|v'\|<3 M A .
\]
The large vectors must be in opposite pairs of bases. The two
remaining vectors, one from each basis, have norms below
\(24 B^2 A\) and \(6A\) respectively. Write them in the original
column order as \(f,h\). Their determinant is \(\det g\bmod M\)
and their inner product is zero modulo \(M\). The size bounds
therefore make the determinant exactly \(\det g\) and the inner
product zero. Now \(Q(f)Q(h)=\langle f,h\rangle^2-2\det[f\ h]^2=-2\),
impossible since both absolute form values are at least seven.

This rules out savings by matching these Pell representatives with
that group. It leaves open summing the parities by other identities
or maps with larger residues.

## Independent checks

At \(M=248\) direct square tests agreed with the ring construction
on all 56 representatives from 20 labels. At \(M=1073739776\),
21 labels gave 174 points, with 33 nontrivial points surviving
the label-range screen. For each pair of these from different
centers the replay enumerated all conjugators up to overall sign
by matching eigenbases. All 1,572 matrices obeyed the exclusion.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_pellstrip.py
~~~
