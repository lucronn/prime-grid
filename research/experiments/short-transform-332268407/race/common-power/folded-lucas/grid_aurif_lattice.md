# How often can a new prime hit the signed grid?

The prime **2,888,050,001** eliminates **2,651** of the
[6,902,298 survivors](grid_aurif_pixels.md). Any prime above the
viewer limit that ties or beats this count must have joint period
**at most 6,298**, regardless of the prime's size. A strict improvement
requires period at most 6,296. The [replay](grid_aurif_lattice.py)
checks the sign rule, mask counts, and exceptional long lines.

## The hit lattice

Write \(y=2b+1\), \(X=2^{625a}5^{625b+312}\),
\(T=\sigma X\), and \(f(T)=25T^4+25T^3+15T^2+5T+1\). The coordinates are
\[
 5\le b\le16299,\qquad
 a=132876-\lfloor b\log_2 5\rfloor+i,\qquad 0\le i<512 .
\]
At a prime divisor \(q\) of \(f(T)\), \(5T^2\) has order five because
\(f(T)f(-T)=\Phi_5(5T^2)\) and \(q\ne5\). The two signs cannot both
hit since their difference is \(10T(5T^2+1)\). Modulo \(q\) set
\[
 U=2^{6250},\quad V=5^{3125},\quad p=\operatorname{ord}(U),
 \quad h=|\langle U,V\rangle|,\quad s=h/p.
\]
Every hit has \(U^a V^y=1\). The order of \(V\) modulo
\(\langle U\rangle\) is \(s\), so \(s\mid y\) and \(s\) is odd.
Choose \(0\le r<p\) with \(U^r V^s=1\). All solutions are
\[
 y=sz,\qquad a=px+rz,\qquad z\ \text{odd}.
\]
In the \((a,b)\) plane these form one translate of the lattice with
basis \((p,0),(2r,s)\), of determinant \(h\). Also
\(h\mid(q-1)/6250\). Indeed \(2^{2a}5^y\) has order 3125,
so \(6250\mid q-1\). Both \(U\) and \(V\) are 6250th powers since
5 has a square root modulo \(q\).

## Noncollinear hits

If \(m\) hits are noncollinear, triangulate their convex hull using
every hit as a vertex. With \(j\) boundary points this yields
\(2m-2-j\ge m-2\) nondegenerate triangles. Every triangle has area
at least \(h/2\) by the determinant. The area-preserving shear
\((a,b)\mapsto(a+b\log_2 5,b)\) puts all hits in the rectangle
\([132876,133388)\times[5,16299]\). Its right edge is excluded,
so
\[
 (m-2)h < 2\cdot512\cdot16294 = 16{,}685{,}056.
\]

## Excluding long lines simultaneously

Suppose at least 2,021 hits lie on one line. There are only 512 cells
in a row. Order the hits by increasing \(b\) and take a consecutive
pair with smallest positive gap \(v=\Delta b\). Its horizontal gap
after the shear is also smallest in absolute value, since all gaps
have the same slope. Putting \(u=\Delta a\), we obtain
\[
 2020v\le16294,\qquad 2020|u+v\log_2 5|<512.
\]
For \(1\le v\le8\), the bit length of \(5^{2020v}\) determines
the second comparison exactly. The only possible pairs \((u,v)\)
are **\((-7,3)\)** and **\((-14,6)\)**.

Along \((-7,3)\), the ratio of successive \(U^a V^y\) values is
\(C=5^{18750}/2^{43750}\). Either pair forces \(C^2=1\bmod q\).
Consequently \(q\) divides one of the two small displacement moduli
\[
 D_-=2^{43750}-5^{18750},\qquad D_+=2^{43750}+5^{18750}.
\]
To handle every possible location on the grid, write \(b=b_0+3k\)
with \(b_0\in\{5,6,7\}\) and \(a_0=a+7k\). The representative
\(R=2^{6250a_0}5^{3125(2b_0+1)}\) satisfies \(U^aV^y=RC^k\).
For each \(b_0\), take all \(a_0\) from the smallest to largest
possible normalized column, inclusive. These three intervals contain
2,093 representatives in total.

If \(q\mid D_-\) a hit requires \(R=1\bmod q\). If \(q\mid D_+\)
it requires \(R^2=1\bmod q\). The replay accumulates the two products
modulo their respective \(D\)'s and verifies the exact factorizations
\[
 \gcd(D_-,\prod_R(R-1))=
 11\cdot31\cdot71\cdot251\cdot311\cdot1871\cdot246251\cdot744251,
\]
\[
 \gcd(D_+,\prod_R(R^2-1))=
 101\cdot15901\cdot112501\cdot562501\cdot412001\cdot1427501\cdot6025001 .
\]
All factors are below 536,838,145. Thus each larger prime hits at
most 2,020 points on any line. Combined with the area bound this gives
\[
 m\le\max\big(2020,\ 2+\lfloor16{,}685{,}055/h\rfloor\big).
\]

## The exact sign rule

Choose a primitive fifth root \(\zeta\bmod q\) and put
\(S=\zeta+\zeta^{-1}-\zeta^2-\zeta^{-2}\), so \(S^2=5\).
Write \(\chi\) for the quadratic character modulo 5, with
\(\chi(0)=0\). Expanding gives
\[
 f(T)=\prod_{k=1}^4 (1+\chi(k)ST\zeta^k).
\]
On the lattice,
\[
 Z=SX=2^{625a}S^{625y}
 =(2^{625p})^x (2^{625r}S^{625s})^z.
\]
The two parenthesized values have tenth power one, so write
\(Z=(-1)^{Ax+Bz}\zeta^{Cx+Dz}\) for fixed exponents modulo 2
and 5. A factor can vanish only at \(k=-Cx-Dz\bmod5\).
Because \(\chi(-1)=1\), the required sign is exactly
\[
 \sigma=-(-1)^{Ax+Bz}\chi(Cx+Dz),
\]
where zero excludes both signs. For a lattice with any hits,
\((C,D)\ne(0,0)\bmod5\). Scaling this pair by a nonzero residue
can only flip all signs together. Since \(z\) is odd, the sign
patterns reduce to at most six projective directions, two choices
of alternation in \(x\), and a global sign. A histogram by
\((x\bmod10,z\bmod5)\) for each surviving sign suffices to count
all 24 possibilities.

## Direct check of the 2,651 removals

For \(q=2{,}888{,}050{,}001\), trial division certifies primality.
Powering gives \(p=979=11\cdot89\), \(U^{119}V=1\), hence \(h=979\)
and \(s=1\). The choice
\(\zeta=3^{(q-1)/5}=649928628\) gives \(S=1806403100\).
The two basis values are \(-1\) and \(\zeta^4\), yielding
\[
 x=(a-119y)/979,\qquad
 \sigma=-(-1)^x\chi(y).
\]
There are 8,522 geometric sites, of which 1,704 give zero.
Direct substitution of both signs at every site agrees with the
character. Each sign has 3,409 raw hits. The saved mask retains
1,323 positive and 1,328 negative hits.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_aurif_lattice.py
~~~
