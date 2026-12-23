# An exact count by pairs of binary forms on the disk grid

Each positive odd-first point on a circle of the [shifted grid](grid_parallel_pelldisk.md)
gives one pair of symmetric integer matrices. Their two determinants
and one linear equation suffice to recover the point. A single
calculation verified that all **71,582,789** labels meet the nonsquare
hypothesis needed for strict reduction. Their smaller matrix has
two entries of at most 1,048,592 bits in magnitude and a third of at
most 2,097,182 bits.

The [replay](grid_parallel_pelldiskgram.py) enumerated the pairs on
130 smaller labels. Both directions of the correspondence matched
all 104 points, including 24 whose shortest direction has both
coordinates even. At prize size a loop over the strict Gram matrices
alone would require **\(2^{165047825}-1\)** iterations. An affordable
way to sum over this range remains open.

## A common nonsquare test

Write
\[
 s=165047828,\quad R=2^s,\quad M=R/2,\quad
 a=z+(1+15t)2^{2097152},\quad N=1+aR^2 .
\]
Here z is the [disk constant](grid_parallel_pelldisk.py) and
\(0\le t<71582789\). Use \(m=332192808\) for the exponent of
the grid step, so \(m-2s=2097152\). The letter M in this note
always denotes the half-scale R/2.

The replay lifts one square root of z modulo \(2^{2097152}\).
It starts with \(u=1\) and replaces u by \(u(3-zu^2)/2\),
keeping enough bits for the exact halving. This is the inverse
square root iteration. The code checks the final square directly.
For odd z any two roots are equal up to sign modulo \(2^{2097151}\),
since one of their sum and difference has valuation one.
The smaller representative after choosing the sign has **2,097,149
bits**. Its SHA-256 in minimal unsigned little-endian bytes is
`1772b04a31efa93a629426bfde8fe41fd45419e7f7616197379f35f833a0b8ce`.
The square root of even the largest a has integer part of just
1,048,591 bits. Thus every a is nonsquare.

## From one point to two matrices

The argument works for \(R=2^s\), \(s\ge4\), with positive nonsquare a,
nonsquare \(N=1+aR^2\) and \(8(\sqrt N+1)<R^2\).
Choose x signed with \(x=1\bmod4\) and y positive, so each positive
odd-first representation gives one such point. Then \(4\mid y\).
Set
\[
 X=\begin{pmatrix}x&y\\ y&-x\end{pmatrix},\qquad
 w=(y/2)((x+1)/2)^{-1}\bmod M .
\]
Use the full lattice of directions \((u,v)\) with \(v=wu\bmod M\).
Take any integral basis D as columns and set
\[
 G=D^T D=\begin{pmatrix} c&k\\ k&d\end{pmatrix},\qquad
 E=\frac{D^T(X-I)D}{MR}=\begin{pmatrix}e&f\\ f&g\end{pmatrix}.
\]
To check integrality take the basis \((1,w),(0,M)\).
Here \(R\mid y-(x+1)w\). The off-diagonal entry f equals
\((y-(x+1)w)/R\) and \(g=-(x+1)/2\).
For the first entry use
\[
 (x+1)(x-1+2yw-(x+1)w^2)=aR^2-(y-(x+1)w)^2 .
\]
The right side is a multiple of \(R^2\), and x+1 is twice an odd
integer, so the first diagonal numerator is a multiple of MR.

Taking the determinant of \(G+\lambda E\) gives exactly
\(M^2-\lambda-a\lambda^2\). Hence the conditions on a positive
definite G and integral symmetric E are
\[
 cd-k^2=M^2,\qquad eg-f^2=-a,\qquad cg+de-2kf=-1.       \tag{1}
\]

## Converse and uniqueness

The last equation in (1) forces at least one diagonal entry of G
to be odd. Swap columns and rows if necessary to make c odd.
Take \(h=kc^{-1}\bmod M\) and replace the second abstract basis
vector by the second minus h times the first, divided by M.
The new Gram entries are \(c,k'=(k-hc)/M,d'=(1+k'^2)/c\).
Indeed \(c\mid1+k'^2\) follows from \(cd-k^2=M^2\) and
\(\gcd(c,M)=1\). This is a positive integral Gram matrix with
determinant one. Reduction to \(|2k'|\le c\le d'\) forces
\(1\ge3c^2/4\), so the reduced Gram is the identity. Undo the
basis steps to obtain an integral D with \(D^T D=G\).
Two realizations differ by an orthogonal matrix with denominator
dividing M. That matrix is a signed permutation because every
integer solution of \(u^2+v^2=M^2\) has both coordinates divisible
by M, by repeated reduction modulo four.

Now set
\[
                  X=I+MR D^{-T}E D^{-1}.
\]
It is integral and equals I modulo two since \(MR/M^2=2\).
Equation (1) gives \(\operatorname{tr}X=0\) and \(\det X=-N\).
Thus \(X_{11}^2+X_{12}^2=N\). Choose the signed permutation of D
so that \(X_{11}=1\bmod4,\ X_{12}>0\). The nonsquare hypothesis
on N rules out a zero coordinate. All realizations give the same
oriented point.

Moreover \((X-I)D=MR D^{-T} E\) is divisible by R entrywise.
Its lower row forces \(yu-(x+1)v=0\bmod R\) for each column
\((u,v)\) of D. These columns generate the entire direction lattice,
since both indices are M. This proves uniqueness up to a simultaneous
unimodular change of basis in G and E.

## Strict reduction and count

Choose a shortest first column, complete it to a basis, reduce the
second by the first and choose its sign to arrange \(0\le2k\le c\le d\).
Let
\[
 L=\frac{2(\sqrt N+1)}{R^2}.
\]
The eigenvalues of X are \(\pm\sqrt N\), so
\[
 |e|\le Lc,\qquad |f|\le L\sqrt{cd},\qquad |g|\le Ld .
\]
If \(e=0\), (1) would give \(a=f^2\). Consequently \(c\ge1/L>4\).

* If \(k=0\), \(cd=M^2\) and an odd diagonal force \(c=1\).
* If \(2k=c\), d is odd and \(k(2d-k)=M^2\). Thus k is even
  and \(2d-k\ge3k\). If \(4\mid k\), the second factor has
  valuation one and must be two. This is impossible, leaving only
  \(k=2,\ c=4\).
* If \(c=d\), c and k are odd. Then \(c-k,c+k\) are both even
  and powers of two with product \(M^2\) and smaller factor two. Their ratio
  exceeds three, contrary to \(2k\le c\).

Hence \(0<2k<c<d\). The shortest column is unique up to sign.
A vector with second coefficient of magnitude at least two has
squared length at least \(4(d-k^2/c)>c\), and for second coefficient
of magnitude one the minimum is d. Reduction of the second column
is unique up to simultaneous reversal of both columns. Thus one
point gives exactly one strict pair \((G,E)\).

To count all strict G with an odd diagonal, realize G as above.
After a signed permutation, some odd-norm column has first coordinate
odd and second even. The lattice has an even slope w modulo M since
its columns have determinant \(\pm M\). The slope is unique up to
sign, as swapping coordinates would make every first entry even.
Conversely each even w gives one such lattice. The two exceptional
slopes \(0,M/2\) give the boundary forms with \(c=1,4\) respectively.
These exhaust the boundaries by the preceding classification.
The remaining \(M/2-2\) slopes pair under negation, giving
\(M/4-1\) strict G. The replay checks equality of the two sets of
triples on the smaller grids.

At prize size put \(b=1048591\). Since \(a\le2^{2b}-2\cdot2^{2097152}\),
we have \(\sqrt N+1<R2^b\). The bounds \(c<R/\sqrt3\) and
\(cd=M^2+k^2<R^2/3\) give
\[
 c>2^{163999236},\qquad |e|,|f|<2^{1048592},\qquad
 |g|<Lc/4+M^2L^2=Lc/4+a+L<2^{2097182}.
\]
These are size bounds on the two forms. They do not bound the
time to find them by the bit length alone.

## When the shortest first coordinate is even

For any odd \(\ell\ge3\) take \(j=3\bmod120\) positive and set
\[
 \begin{aligned}
 R&=2^{3\ell+1},&
 x&=1-2^{4\ell+1},\\
 y&=2^{2\ell+1}(1+j2^{2\ell-1}),&
 a&=(j^2+4)2^{2\ell-2}+j.
 \end{aligned}
\]
Then \(x^2+y^2=1+aR^2\), and the norm has residue 17 modulo 240.
Also \(a=3\bmod8\) and \(w=2^{2\ell}\bmod M\).
An odd u forces \(|v|\ge2^{2\ell}\), giving minimum squared
length \(1+2^{4\ell}\) under that restriction. The unrestricted
minimum is \(2^{2\ell}\) at \((2^\ell,0)\), since every nonzero
second coordinate has magnitude at least \(2^{2\ell}\).
For fixed j the odd minimum divided by R grows without bound.

The replay verified the base-three Proth proof and both matrix
maps for the following prime examples. Their first diagonal e is
always \(-1\).

| \(\ell\) | j | Prime bits | Odd minimum divided by R exceeds |
|---:|---:|---:|---:|
| 31 | 843 | 268 | \(2^{30}\) |
| 63 | 1,803 | 526 | \(2^{62}\) |
| 127 | 86,163 | 1,049 | \(2^{126}\) |

## Direct enumeration on smaller grids

For every c and k in the strict range the replay first checks
\(d=(M^2+k^2)/c\). Given a and e, (1) implies
\[
              (cf-ke)^2=ac^2-ce-M^2e^2 .
\]
For \(0<|e|\le Lc\) test this square, both root signs and the exact
divisions for f and \(g=(-1-de+2kf)/c\). This enumerates all strict
pairs directly. A separate coordinate scan calculates y from
\(N-x^2\) at every signed \(x=1\bmod8\) in range. The replay
compares the full point sets and the full matrix sets, including
the two inverse maps.

Use \(a=15+(1+15t)2^\delta\) with \(\delta=4\) at even s and
\(\delta=6\) at odd s. In each row start at t equal to zero.

| s | Strict G | Labels | Points | Even shortest | Odd count | Primes |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 31 | 5 | 1 | 0 | 1 | 1 |
| 9 | 63 | 5 | 8 | 3 | 0 | 0 |
| 10 | 127 | 64 | 51 | 10 | 13 | 13 |
| 11 | 255 | 32 | 30 | 8 | 8 | 7 |
| 12 | 511 | 16 | 13 | 3 | 3 | 3 |
| 13 | 1,023 | 8 | 1 | 0 | 1 | 1 |

The 130 distinct labels had 25 primes, all marked, and one
composite mark. All FLINT decisions agreed with the base-three
test. One replay spent 0.68 CPU seconds on Gram enumeration,
0.31 seconds on direct circles and 0.23 ms on direct FLINT tests.
These times exclude the subsequent comparisons and the large
nonsquare check.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskgram.py
~~~
