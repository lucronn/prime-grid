# Which part of one sphere walk would give the prime?

The [joint grids](grid_parallel_sqjointmarks.md) locate groups containing
solutions of \(t^2+p s^2=2\cdot3^E\), where \(E=3^{201326595}\) and
p is prime. For each new solution there is a specific walk on the
[three-coordinate sphere](grid_parallel_sqfold.md) with these properties,
conditional on the illustrative size cap \(p<10^{200000000}\).

* The first **419,180,654 branch choices**, the last **419,180,655**,
  or any contiguous block of **838,361,310** suffice to recover p.
* Every consecutive block of **419,180,656 choices** occurs only once.
  A straight-line grammar using binary concatenation for this one word
  needs more than \(10^{96057188}\) concatenation rules.

The first statement concerns a block taken from one particular
representation. The available calculation gives the parity of whole
groups of labels. It provides neither that block nor an upper bound on p.
The second statement rules out compression of the entire word by
reusing identical contiguous blocks. A calculation of selected branches
or aggregate parity by other methods is open.

[Single-thread replay](grid_parallel_sqjointword.py) ·
[Earlier size and ratio bounds](grid_parallel_sqjointsize.md)

## An integral normal of constant length

At any odd exponent \(e=2m+1\), let
\(t^2+p s^2=2\cdot3^e\) with t odd and signed one modulo three,
\(p=5\bmod24\) prime, and s positive. Write \(p=a^2+b^2\) with a odd
and b even. Choose signs to make \(sa,sb=1\bmod3\), possible because
p is two modulo three and s is a unit there. Use the terminal point
and its primitive perpendicular vector
\[
       w_m=(t,sa,sb),\qquad v_m=(0,b,-a).
\]
Taking an arbitrary representation of \(ps^2\) on the circle can give
a different primitive squared length. The choice above always exists,
including when \(p\mid s\).

Write \(u=(1,1,1)^\top,\ A=3I-2uu^\top,\ L_i=A D_i\), where
\(D_i\) flips coordinate \(i\in\{0,1,2\}\). The integer walk starts
at \(w_0=(1,1,-2)\) and uses \(w_{j+1}=L_{i_j}w_j\).
Along the unique path to the terminal point put
\[
           v_j=L_{i_j}^\top v_{j+1}/3 .
\]
This vector is integral by induction. Indeed \(v_{j+1}\) is orthogonal
to \(w_{j+1}=u\bmod3\), so its components sum to zero modulo three.
The relation \(L_i^\top L_i=9I\) gives
\[
           v_j\cdot w_j=0,\qquad v_j\cdot v_j=p,\qquad
           v_{j+1}=L_{i_j}v_j/3 .
\]
Every normal is primitive since its squared length is prime.

The initial condition gives
\[
                 v_0=(z+d,z-d,z),\qquad p=3z^2+2d^2 .
\]
Both z and d are odd by reduction modulo eight, and d is a unit
modulo three. Choose the overall sign of the normal so \(d>0\).
At each step exactly two components of \(v_j\) are units modulo
three because the squared length is two modulo three. Their sum
is zero modulo three. Consequently the unique branch making
\(L_i v_j/3\) integral flips the remaining component, the one
divisible by three. Its output again has sum zero modulo three,
since \(u^\top A=-3u^\top\). This rule generates the word from
the initial normal alone. At the end, a first component equal to
zero over the integers certifies the circle direction.

## One ternary digit per branch

Let \(B=L_{i_{k-1}}\cdots L_{i_0}\) be the product for a prefix of
length \(k\ge1\), and let r be its first row. Put \(M=3^k\).
Since \(L_i=u(D_i u)^\top\bmod3\) and \(u^\top D_i u=1\), we have
\(r=(D_{i_0}u)^\top\bmod3\) and \(ru=1\bmod3\). Integrality of
\(Bv_0/3^k\) now yields the slope
\[
              z/d=(r_1-r_0)/(ru)\pmod M ,
\]
using zero-based indices. This also shows that the correspondence
between words and slopes is bijective. Start with \(d=1\) and any
of the M integer representatives for z. The forward rule is defined
for each of them because it only requires squared length two and
component sum zero modulo three. Each resulting word determines its
input residue by the displayed equation. There are exactly M words.

Given this slope c, form the lattice of pairs \((a,b)\) satisfying
\(a=cb\bmod M\) and \(a=b\bmod2\). A basis is \((2M,0),(c',1)\)
where \(c'\) is an odd lift of c. Use the inner product with diagonal
weights \(3,2\). The area of a fundamental cell in this metric is
\(2\sqrt6\,M\). If
\[
                           p<2\sqrt6\,M ,
\]
then any independent pair of vectors of squared length at most p
would have area at most p, impossible. Since \((z,d)\) is primitive,
it and its negative are the shortest vectors. Two-dimensional Gauss
reduction recovers them and the squared length gives p. At the
illustrative cap this sufficient inequality holds for \(k=419180654\).
The reconstruction assumes a prefix from the specified representation
and still requires independent primality verification.

For the [example at exponent 27](grid_parallel_sqjointsize.md),
\(t=205849,\ s=71717,\ p=2957\), the word is **1220002001212**.
The first six symbols give \(c=562\bmod729\). The recovered pair
is \((-13,35)\), with squared length \(3\cdot13^2+2\cdot35^2=2957\).
At the end the point is \((205849,2079793,-3298982)\) and the
normal is \((0,-46,-29)\).

## Reading from the opposite end or an arbitrary middle block

For a suffix of length k with product B, take its first column c.
The inverse walk gives \(B^\top v_m=0\bmod3^k\), so
\[
                       b/a=c_2/c_1\bmod3^k .
\]
The components of c are units modulo three by the same rank-one
product calculation. Both a and b are units as well. Now use the
ordinary Euclidean lattice of pairs obeying the slope congruence,
of area \(3^k\). For \(3^k>p\), its shortest vectors are precisely
\(\pm(b,a)\) by the area argument. This gives a second recovery
from the last \(k=419180655\) symbols under the stated cap.

Take any window consisting of h symbols before a center and h after it.
Let P and Q be the products of the preceding and following blocks in
walk order. Every possible center normal v satisfies
\[
                P^\top v=Qv=0\bmod 3^h .
\]
Modulo three a row of \(P^\top\) is \(\pm u^\top\), and a row of Q
is \((D_i u)^\top\) where i is the first following branch. They have
a two-by-two minor invertible modulo three. Thus the common kernel of
these two rows modulo \(3^h\) is a free line, generated by their cross
product. Consider the lattice of all integer triples reducing to that
line. The cross product of any two such triples is divisible by \(3^h\)
in each component. If their squared lengths are at most p and
\(3^h>p\), the cross product has length below \(3^h\) so must vanish.
As v is primitive, the shortest vectors in this lattice are
\(\pm v\), giving p from the window alone at \(h=419180655\).

## Why a shorter middle window cannot repeat

Assume the ideal over three in \(\mathbf Q(\sqrt{-p})\) has order
\(2e\), as proved for the [new groups](grid_parallel_sqjointmarks.md#removing-inherited-primes).
No two normals \(v_j,v_\ell\) with \(j<\ell\) can agree up to sign.
Otherwise delete the intervening branches. The normal at the new
end is still \(\pm v_m\). The shortened integer sphere walk is
orthogonal to it, so its last two coordinates are integer multiples
of \((a,b)\) with a common multiplier by primitivity. This gives a
representation at exponent \(e'=e-2(\ell-j)\), with the first
coordinate still a unit modulo three. The ideal relation would force
the order to divide \(2e'<2e\), a contradiction.

By the same kernel argument at any \(h\ge1\), two centers on the same
walk with the same window have normals \(v'=cv\bmod3^h\) for a unit c.
Their common squared length p forces \(c^2=1\bmod3^h\), whence
\(c=\pm1\bmod3^h\).

The matrices \(L_i\) are the identity modulo two, so all normals
also agree modulo two. Thus \(v'\mp v\) has every component divisible
by \(2\cdot3^h\) and length at most \(2\sqrt p\). For \(3^h>\sqrt p\)
this forces exact equality up to sign, already excluded at distinct
centers. The cap permits \(h=209590328\).

There are \(m-2h+1\) distinct length-\(2h\) substrings. In a grammar
starting with single letters, each such substring must cross the join
of a binary concatenation at some rule. Descend into one child as long
as it still contains the substring to obtain that rule. A rule can
supply at most \(2h-1\) distinct substrings crossing its join. At
\(e=E\) the number of rules is therefore at least
\[
              \frac{m-2h+1}{2h-1} > 10^{96057188.69}.
\]

## Reduced checks

The replay enumerated all 6,561 length-eight prefixes. Independently,
it traversed every sphere incidence through exponent 17, taking the
gcd of the last two coordinates before testing the primitive norm for
primality. Of 9,841 incidences, 1,699 had prime primitive norm, and
42 had a long enough prefix for the sufficient bound. All 42 decoded
correctly.

A second test started with positive odd \(z,d\le129,\ 3\nmid d\),
keeping the 666 pairs giving primes. It stopped at the first exact
zero of either of the first two normal coordinates, exchanging these
coordinates and their branch indices if necessary. All hit within
364 steps. The first-hit condition itself excludes repeated normals
up to sign, since the normal determines the next branch. Replaying
each word on the original sphere verified its terminal gcd and prime.
All 604 sufficiently long prefixes, 582 suffixes and 475 centered
blocks decoded correctly. For the centered blocks the replay enumerated
positive values of one unit coordinate up to \(\lfloor\sqrt{3^h-1}\rfloor\)
and took the nearest lifts of the other two coordinates. This enumeration
is only a small-instance check. In the 576
walks long enough to contain test windows, all 16,468 windows were
distinct within their respective walks. As a control, the inherited
prime five at exponent 81 repeats 01 twenty times. Its 39 length-two
windows contain just two distinct strings.

The reduced replay used about 0.21 CPU seconds on one low-priority
thread. The large-scale inequalities used interval arithmetic.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u grid_parallel_sqjointword.py
~~~
