# Child moments on subsets of one physical norm

## Scope · 2026-12-19

Use the [two-band physical row](prime_scalar_bands.md),
either assignment, at any legal fixed slope. Write
\[
 N_i=A+i s=4x^2+3y^2,\qquad
 e=(x^2-1)/24,\qquad f=(y^2-9)/32
\]
for its positive points. The labels are \(31\bmod96\),
so \(x,y\) are odd, \(3\nmid x\) and \(y=\pm3\bmod16\).
The two coordinates satisfy \(e+f=(N_i-31)/96\).
Use the low \(b\) bits of \(x\), or equivalently for
the sign classes the low \(b-2\) bits of \(e\).

For every \(21\le b\le128\) and \(0\le p\le20\)
there is an accepted physical anchor with two disjoint
subsets of **distinct points of one label**, each of
size \(2^p\). They occupy the same parent and opposite
children, in both coordinate systems. Their parent
moments modulo \(2^{21}\) agree through degree \(p\)
in the normalized coordinates, including mixed powers
and weights \(1,i,i^2\). The child counts differ by
\(2^p\bmod2^{21}\). Taking \(i=1\) makes the child
first and second slot moments differ too.

This rules out reconstructing those child residues
from those additive summaries for arbitrary subsets
of genuine points, even with nonlinear postprocessing.
The witness label is composite. Both subsets occur
on the **same** full label. The construction gives
no pair of indistinguishable complete labels, no
frequency estimate for random rows and, when \(p>0\),
no difference in child parity alone.

## Exact one-level formulas

In an \(x\)-parent let \(r=x\bmod 2^b\) be the least
residue and \(z=(x-r)/2^b\). For \(t\ge1\),
\[
 [z\text{ odd}]=\sum_{j=1}^t(-2)^{j-1}\binom zj
                                           \pmod{2^t}.       \tag{1}
\]
Expand \((1-2)^z\) and take the integer half of its
difference from one. A parent can return the odd child
for each slot weight \(i^q\) from the corresponding
binomial moments through degree \(t\), retaining
\(t-j+1\) bits of the \(j\)-th moment. Subtraction
gives the even child. Ordinary powers of \(z\) modulo
\(2^t\) suffice too, since \(v_2(j!)\le j-1\).
Raw powers of \(x\) require care with precision when
dividing the centered \(j\)-th moment by \(2^{bj}\).
Equation (1) applies to any normalized nonnegative
integer coordinate. For \(t=21\) the examples below
make degree 21 sharp on subsets for ordinary powers.

There is also a one-bit selector on the other unary
coordinate. Put \(c=b-2,\ H_0=(A-31)/96\). For the
given parent let \(r_e=e\bmod2^c\) and
\(r_f=(H_0-r_e)\bmod2^c\), taking least residues.
The normalized coordinates \(E=(e-r_e)/2^c\) and
\(F=(f-r_f)/2^c\) satisfy
\[
         E+F=(H_0-r_e-r_f)/2^c\bmod2,                       \tag{2}
\]
since \(2^{c+1}\mid s/96\). Thus the child indicator
can be placed on \(y\), using its next bit and the
known carry. For a signed sum with character \((-1)^F\),
recovering both child sums modulo \(2^t\) by halving
requires the parent and signed sums modulo \(2^{t+1}\).
Direct indicator weighting avoids that extra bit.

For odd \(x,x'\) coprime to three,
\[
 e=e'\bmod 2^{b-2}\quad\Longleftrightarrow\quad
 x=\pm x'\bmod 2^b .
\]
Indeed the two even factors \(x-x'\) and \(x+x'\)
have one valuation exactly one, with the zero factor
interpreted as having infinite valuation. For a fixed
positive \(x\)-residue one may choose \(x_*\equiv r\bmod
2^{b+1}\) coprime to three to determine the offset.
With \(e_*=(x_*^2-1)/24\),
\[
          z=E-(e_*-r_e)/2^c\bmod2 .
\]
This follows by squaring \(x=x_*+2^b z'\), with
\(z'=z\bmod2\). Changing a common choice of sign
preserves \(e\) and may exchange the two \(x\)-child
names. Formula (2) supplies one specified extra bit
per level. Its acquisition on arbitrary subtrees
remains an additional task.

## A cube of equal norms

Let \(m_0=p+1\), \(\xi=\sqrt{-3}\), and choose odd
positive \(u_j\) as specified below. From a seed
\(\alpha_0=2x_0+y_0\xi\) with odd \(x_0,y_0\) form
\[
 \alpha(\epsilon)=\alpha_0
      \prod_{j=1}^{m_0}\big(u_j+2^b(1-2\epsilon_j)\xi\big)
            =2x(\epsilon)+y(\epsilon)\xi,\quad
 \epsilon_j\in\{0,1\}.
\]
All norms are \(C(4x_0^2+3y_0^2)\), with
\(C=\prod_j(u_j^2+3\cdot2^{2b})\). The coefficient
of \(\xi\) in the product of the seed and any subset
of factors is odd. Flipping a sign therefore changes
\(x\) by \(3\cdot2^b\) times an odd integer, up to
sign. All points are in one parent. The two sign
parities give exactly the two children.

Use multilinear polynomials in the binary variables,
reducing \(\epsilon_j^2=\epsilon_j\). The coefficient
of a nonempty support of size \(a\) in \(x(\epsilon)\)
is divisible by \(2^{(b+1)a-1}\), from the \(a\)
sign changes and division of the real part by two.
For \(Z=(x-x(\mathbf0))/2^b\) the corresponding bound
on its valuation is \((b+1)(a-1)\). The other coordinate
has
\[
 \frac{e-e(\mathbf0)}{2^{b-2}}
        =\frac{x(\mathbf0)Z+2^{b-1}Z^2}{3}.                \tag{3}
\]
In particular its child bit toggles on every flip.
Each nonempty support of size \(a\) on the right has
valuation at least \(b(a-1)\). In the square, two
different supports occur twice and their sizes sum to
at least \(a\), giving at least \(b+(b+1)(a-2)\)
for \(a\ge2\). A repeated support has size \(a\)
itself and satisfies the same required bound. Division
by three preserves the valuation.

Translating to the least-residue normalizations \(z,E\)
only changes constants. On this fixed slot \(F\) is
a constant minus \(E\). In a monomial of total degree
\(j\le p\) in these coordinates the coefficient of
the full support has valuation at least \(b(m_0-j)\).
Indeed the chosen supports must cover all \(m_0\)
variables and at most \(j\) can be nonempty.
That coefficient, up to sign, is the alternating sum
over the cube, hence the difference between the two
subset moments. It vanishes modulo \(2^{21}\).
The same proof covers products of binomial moments
through total degree \(p\) when \(b\ge39\), since
the factorial denominators cost at most
\(v_2(20!)=18\) bits. All slot weights are constant
on the cube.

## Realizing the cube on an accepted physical label

Use \(k=166096420,\ X=2^{2k},\ K=2^{k+400}\) and
\[
  m=2^{2h} W,\quad h=55535036,\qquad
  2^{55025891}\le W<2^{55025892}.
\]
The [full wheel census](prime_shared_inverse.md) gives
\(2W/\varphi(2W)<29\). Here \(W\) is squarefree,
with all odd primes through \(2^{21}\) and the inert
guards. Fix the legal slope \(s\) and any interior
slot \(i\). Put \(N_0=A_0+i s\) for this section.
It is a unit at every wheel prime, is \(31\bmod96\),
and \(X/2^{27}<N_0<N_0+mK<2X\).

### Small rotations avoiding the wheel

For \(1\le j\le m_0\) select \(u_j=1\bmod6\) in
\[
        [2^{b+1024+3j},2^{b+1025+3j})
\]
with \(u_j^2+3\cdot2^{2b}\) coprime to \(W\).
The inert primes never divide this norm, since the
imaginary coefficient is a power of two. At three
the real coefficient is a unit. Each remaining
prime excludes at most two classes in the progression.
Their reciprocal mass is below \(2\log(29/3)<5\).
The complete density exceeds \((3/29)^3\) since
\(1-2/q\ge(1-1/q)^3\) for primes \(q\ge5\).
Bonferroni through order 31 loses at most
\(5^{32}/32!<2^{-32}\) in density. The integer
endpoint error is below \(32\cdot2^{19\cdot31}\)
since there are fewer than \(2^{19}\) forbidden
classes. The interval contains more than \(2^{1024}\)
members of the progression. This proves existence
for every \(j\).

Each factor norm is below \(2^{2433}\), so
\(C<2^{52000}\) and \(C=1\bmod24\).
The absolute angles \(\arctan(\sqrt3\,2^b/u_j)\)
decrease by a factor greater than three, using
\(u_{j+1}>4u_j\) and \(3t/4<\arctan t<t\)
for \(0<t<1/2\). Their sum is below \(2^{-1024}\).
The first differing sign dominates all subsequent
angle changes. Thus the rotated points are distinct,
and all are positive when the seed coordinates are
in the square below.

### A square inside the norm interval

Set
\[
   Y=\sqrt{\frac{N_0+mK/2}{7C}},\qquad L=2^{k-100000}.
\]
Seek \(x_0,y_0\in[Y,Y+L)\). Here
\(2^{k-26015}<Y<2^k\). The increase in scaled norm
from the lower corner is bounded by
\(7C(2YL+L^2)<X/2^{47995}<mK/2\).
The seed angle is between \(\pi/6\) and \(\pi/3\),
so all the very small rotations stay in the first
quadrant. It remains to impose the congruences.

Write \(B=2^{100000}+1,\ c_0=4B\). Choose starting
residues \(x_*,y_*\) with
\[
 C(4x_*^2+3y_*^2)=N_0\bmod m .
\]
Modulo \(2^{2h}\) take \(x_*=-3B y_*\) and
\[
 y_*^2=N_0/(3C(1+12B^2))\bmod 2^{2h}.
\]
The right side is one modulo eight, so an odd root
exists. At three take \(x_*=1\bmod3\). At every
other odd wheel prime \(q\) the unit conic has
\(q-\chi_{-3}(q)\) points by the [local count](prime_cache_edges.md).
At each guard prime also impose
\(4x_*+3c_0y_*\ne0\bmod q\). A line through the
origin removes at most two points from a nonzero
level set. Combine these choices by CRT.

Now set \(x_0=x_*+W2^h U,\ y_0=y_*+W2^h V\).
The odd congruences persist. Expanding the norm
modulo \(2^{2h}\) shows it suffices to take
\[
                    V=c_0 U\bmod 2^{h-1}.
\]
Both integer intervals for \(U,V\) contain more
than \(2^{h-100000}\) consecutive integers since
\(L/(W2^h)>2^{h-99544}\). Write \(u_-,v_-\)
for their first members and \(M=2^{h-1}\). Set
\[
 j_0=\left\lceil(c_0u_--v_-)/M\right\rceil,\qquad
 U_*=\left\lceil(v_-+j_0M)/c_0\right\rceil,\qquad
 V_*=c_0 U_*-j_0M .
\]
Then \(0\le U_*-u_-<M/c_0+1\) and
\(0\le V_*-v_-<c_0\). Since
\(2^{100002}<c_0<2^{100003}\), the entire line
\[
         (U,V)=(U_*+t,V_*+c_0t),\qquad
         0\le t<T=2^{h-210000}
\]
fits in the two intervals.

### Both guard tests

Every point of this line gives an integer
\(a=(C(4x_0^2+3y_0^2)-N_0)/m\) in \([0,K)\).
At guard prime \(q=p_j\) the two guard labels
are the scaled norm plus \((l+j-i)s\) and
\((s+\sigma_j-i)s\), respectively. Both are
zero modulo \(q\) for the given assignment.
Modulo \(q^2\) their common linear coefficient
in \(t\) is
\[
        2 C W2^h(4x_*+3c_0 y_*).
\]
It has valuation exactly one by the extra line
condition and squarefreeness of \(W\). The quadratic
term is zero modulo \(q^2\). Each guard therefore
rejects one class of \(t\bmod q\), possibly the
same class twice. The rejected fraction is at most
\(2\sum_j1/p_j+2l/T<.221\). An accepted anchor
exists for the fixed slope and slot.

This is an existence proof using the physical wheel
bounds. It uses neither a prime-density model nor a
production search. Whether complete-label relations
can replace the extra child information remains open.
