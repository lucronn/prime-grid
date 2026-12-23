# Pairing the two odd coordinates on a sphere

Replacing \(x^2+3y^2\) by \(x^2+6y^2\) gives one undirected edge per
two readings of the [sphere tree](grid_sphere_tree.md). Both the full
count and the coprime count agree separately at every eligible vertex.
On the signed strip all requested vertices lie on one side of the
graph, so exchanging the coordinates never pairs two requested terms.

A calculation at the prize exponent also excludes **192,438** rational
coordinate projections from these two spheres into the strip, even
after dropping 20 low-bit constraints. This includes changes of the
sphere exponent and compositions whose resulting row meets the bounds
below. The alternate count still needs \(2^{166096418}\) edges by
direct traversal. [Replay](grid_sphere_formprobe.py)

The [path experiment](grid_sphere_path.md) follows just the edges
reachable by rotations at small prime divisors. It reached 1,194
screened endpoints at another prize exponent from 1,447 prime pixels.

## Two counts on one graph

Let \(e=2m+3,\ m\ge1\), and sign every odd label \(z\) to be 1 modulo
four. Require \(3\nmid z,\ n=2^e-z^2>0\), so \(n=7\bmod24\). For
\(F=3,6\) count positive pairs with \(x^2+F y^2=n\). The primitive
count imposes \(\gcd(x,y)=1\).

For \(F=3\) use the order of discriminant \(-12\), with a single
reduced primitive class. For \(F=6\) the discriminant is \(-24\),
with reduced forms \([1,0,6]\) and \([2,0,3]\). These lists follow
by checking \(a\le\sqrt{|\Delta|/3}\) and \(|b|\le a\le c\).
The second form only represents 0 and 2 modulo three. Consequently
every ideal of norm \(n\) belongs to the principal class for both
orders. All prime factors of \(n\) are coprime to six. Every such
prime \(p\) satisfies \((2/p)=1\) by \(2^e=z^2\bmod p\), so the two
orders have the same splitting behavior there.

With only the units \(\pm1\), and neither coordinate zero, the positive
count is half the ideal count. An inert prime at odd valuation makes
the count zero. Otherwise the count is half the product of \(1+v_p(n)\)
over split primes. The primitive count vanishes on any inert factor.
For split primes it chooses each entire prime power on one conjugate
side, giving \(2^{\omega(n)-1}\) positive pairs when all factors split.
Thus both readings coincide separately for the two forms.

On the [signed strip](grid_translate_family.md),
\(e=2r+2b+1,\ r\ge2b+2,\ z=1+2^r j\). No label value is a proper
power. Indeed \(n=v^k\) would have odd \(k\ge3\), and
\(2^{r+1}\mid n+1\) would imply \(2^{r+1}\mid v+1\) by the odd
quotient. Then \(v^3>2^{3r}>2^e\). Every prime value splits since
it is 1 modulo three and two is a square. Hence **primitive parity
equals the primality bit** on each signed label.

For \(F=6\), use the unordered edge \(\{x,z\}\) with positive y in
\[
                     x^2+6y^2+z^2=2^e.
\]
Choose both endpoint signs to be 1 modulo four. The equation forces
odd x and y for odd z and excludes multiples of three at either
endpoint. Modulo 16, \(6y^2=6\), so one endpoint is 1 and the other
5 modulo eight. The raw count is the degree. The primitive count at z
uses \(\gcd(x,y)=1\), while that at x uses \(\gcd(z,y)=1\). The two
gcds are coprime since an odd common prime would divide \(2^e\).
Both can exceed one, as at \((x,z,y)=(-259,-1175,329)\) for \(e=21\),
where they are 7 and 47.

An edge generator starts at \((u,v,w)=(1,1,-3)\), takes \(m-1\)
steps of the existing tree
\[
    (u,v,w)\longmapsto(w,2su-v,2su+3v),\qquad s=\pm1 ,
\]
and reads \(x=-w+2u,\ z=-w-2u,\ y=|v|\). The intermediate equation is
\(4u^2+3v^2+w^2=2^{2m+2}\) with all coordinates 1 modulo four.
Conversely orient the edge so that \(u=(x-z)/4=1\bmod4\), which
is possible uniquely by the opposite residues modulo eight. Then
\(w=-(x+z)/2=1\bmod4\), and choose the sign of y to give \(v=1\bmod4\).
For \(m>1\) the [tree inverse](grid_sphere_tree.md#the-two-branches)
uses only divisibility of the current norm by 32. It applies down
to norm 16, whose only normalized solution is the displayed seed.
Thus each edge occurs once. Every requested vertex is 1 modulo eight.
At most one reading per edge can contribute to a requested sum.

## Can a rational change of coordinates come back into the strip?

Use \(r=166096393,\ b=27,\ K=2^{r+b},\ e=2r+2b+1\). For either
\(F=3,6\), suppose \(x^2+F y^2+z^2=2K^2\). Set
\(L=2^{r-20}\) and require \(z,z'\equiv1\bmod L\).
Consider every row
\[
 z'=(a x+F b_1 y+c z)/d,\qquad
 g=a^2+F b_1^2+c^2,\qquad g/d^2=2^\ell
\]
with integer \(\ell\), coprime tuple \((a,b_1,c,d)\), \(1\le d\le128\)
and \(1\le g\le128^2\). Such a row has squared length \(2^\ell\)
in the inverse metric, as required for a rational similarity taking
the sphere to exponent \(e+\ell\). The denominator d is measured
in the coordinates \(x,Fy,z\). For any rational row, first divide
its middle coefficient by F and then clear the denominators of the
three coefficients with their least common multiple. The bounds
apply to the resulting primitive tuple.

The calculation forces the coordinate identity \(z'=z\).
For a nonidentity row put
\[
 V=g+d^2-2dc=a^2+F b_1^2+(d-c)^2>0,\qquad
 h=\gcd(g-dc,d^2-dc),
\]
\[
 p=(g-dc)/h,\quad q=(d^2-dc)/h,\quad C=p+q=V/h,\quad
 W=p z+qz',\quad M=F(b_1 x-a y).
\]
The binary norm identity gives
\[
 M^2=F\left[(g-c^2)2K^2-gz^2-d^2 z'^2+2dczz'\right].
\]
Also
\[
 C^2(gz^2+d^2z'^2-2dczz')=
 V W^2+(hCpq+C^2dc)(z-z')^2.
\]
Consequently
\[
       (CM)^2=\delta W^2\bmod L^2,\qquad
       W=C\bmod L,\qquad\delta=-F V<0.                 \tag{1}
\]

The replay enumerates \(g\) starting at the odd part of \(d^2\)
and successively doubling. It uses both signs of c and counts the
two signs of each nonzero a and \(b_1\) by multiplicity.
Write \(v=v_2(\delta),\ w=v_2(C)\). We have \(0<C<2^{16}\),
\(v<20,\ w<16\), so (1) forces v even and
\(D=\delta/2^v=1\bmod8\). The surviving rows have \(v+2w+2\le28\).

| Form coefficient | Nonidentity rows | Pass the local condition |
|---:|---:|---:|
| 3 | 114,323 | 29,804 |
| 6 | 78,115 | 10,970 |

There are 1,116 distinct negative D. For each, the odd integers
\[
 X=CM/2^{w+v/2},\qquad Y=W/2^w
\]
would satisfy \(X^2=DY^2\bmod 2^{2(r-20)-v-2w}\) and
\(Y=C/2^w\bmod 2^{320}\). Here \(|M|<\sqrt{2Fg}\,K\)
since the unscaled norm identity subtracts \((dz'-cz)^2\) and
\(z\ne0\). Thus \(|X|<2^{25}K\). By Cauchy–Schwarz,
\(|z'|\le\sqrt{2g}\,K/d\). Using
\(|g-dc|\le2\cdot128^2\) and
\(|d^2-dc|\sqrt g/d\le2\cdot128^2\) gives \(|Y|<2^{17}K\).

Apply the [two-dimensional lattice calculation](grid_sphere_wedge.md#computing-an-ideal-basis-with-short-integers)
at depth \(E=2(r-20)-28=332192718\). For
\(\theta=(1+\sqrt D)/2\), the two 2-adic evaluations of
\((X+Y\sqrt D)/2=(X-Y)/2+Y\theta\) have opposite parity and their
product is divisible by \(2^E\). Conjugating if necessary places
this vector in the lattice for the even root. The argument uses
the order generated by \(\theta\) and works also for nonsquarefree D.

The vector length is below \(2^{25}K\). The scaled determinant-one
basis in every case has squared Frobenius norm below \(2^{24}\), so
the two basis coefficients have joint length below
\(2^{12+25+27+34}=2^{98}\). Appending the residue \(\pm C/2^w\)
gives a nonzero vector in the three-dimensional relation lattice
with squared length below \(2^{196}+2^{32}\).
The checked Gram determinant ratios give a lower bound above
\(2^{198}\) in every case, a contradiction.

An isometry retaining z can still act on the binary form. For either
form, an isometry of that plane multiplies \(x+y\sqrt{-F}\) or its
conjugate by \((a+b_1\sqrt{-F})/d\) of norm one. On a screened
label with \(\gcd(n,d)=1\), the input is a unit modulo d. An
integral image forces d to divide both numerators, leaving only sign
changes. At equal exponent, a rational isometry between the two
different forms is impossible since their determinants differ by
a nonsquare ratio. The exclusion leaves open larger rows, nonlinear
matches, and cancellations involving endpoints outside the strip.

## Replay

For odd exponents 5 through 31 the two trees agreed on all 30,892
vertices. Direct coordinate enumeration also checked the edge sets
through exponent 19. Among 16,383 unordered edges, 1,711 were
primitive at exactly one end. All 113 signed labels in 26 reduced
strips agreed with FLINT primality, including 24 primes. On two
small spheres the replay checked 2,097 exact projection identities
covering both forms and upward, equal and downward exponent changes.
The full run used about 1.3 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_formprobe.py
~~~
