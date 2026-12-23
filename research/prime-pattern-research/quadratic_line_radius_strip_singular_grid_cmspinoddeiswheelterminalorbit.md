# Terminal rotations on the actual clipped progression

## Question and controls · 2026-12-19

For the [pooled ordinary read](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md),
pair terms **at the final degree** by rational isometries of
\[
                   r^2+6z^2+2t^2=h^2.                         \tag{1}
\]
Can an involution turn most of a signed strip into fixed
points of binary forms or a short boundary sum? Compare the
full shell to the actual clipped addresses and count a return
even if only the output address is integral. Reject the proposed
pairing shortcut if almost every draw has no returning point at
all for any of the tested transformations. This calculation
uses no assumption on prime frequencies.

## Exact cancellation on the unrestricted shell

Take \(r,z>0\) odd and use the unique sign \(t=1\bmod4\).
The selector \(h^2-2t^2=1\bmod3\) is \(3\nmid r\) on (1).
There is a unique \(\epsilon=\pm1\) giving two odd coordinates
\[
                 (t',z')=((t+3\epsilon z)/2,(t-\epsilon z)/2).
\]
Indeed \(t-\epsilon z\) must be two modulo four. Normalize the
output signs as above. The pair of absolute values is independent
of the input signs. Before normalization, applying the plus
case to \((t',z')\) gives \((t,\epsilon z)\), hence the normalized
map is an involution. It preserves (1) and the selector at three.

Its fixed points have \(|t|=z\) or \(3z\), from
\(|t+3\epsilon z|=2|t|\). Thus without other masks the parity
reduces to that of the positive odd pairs
\(r^2+8z^2=h^2\) and \(r^2+24z^2=h^2\) with \(3\nmid r\).
For a subset one must also sum the two-point orbits having
exactly one selected member. The latter term is decisive here.

For example \((h,r,t,z)=(65,61,-3,9)\) goes to
\((65,61,-15,3)\). Both are centered, with norm one modulo
three and fifteen modulo sixteen. A miniature progression
of step twelve can contain both. Step twenty-four separates
them. At \((9,5,1,3)\) the companion address is five, which
already fails \(|2t'|<h\). These are hand checks independent
of the production wheel.

## No return for a large family of maps

Use \(K=166490646,\ d=111490646,\ T=2^K\) and
\[
                      Q=2^{27498000}.
\]
On at most 256 fresh starts from the pooled plan the following
exception has probability **below \(2^{-1116}\)**. At some
retained positive pair there is a rational isometry of (1)
mixing the address with another coordinate, whose last row
has denominator at most \(Q\), and whose output address lies
anywhere on a sampled progression at that same height.
This includes a return to the same slot and arbitrary choices
of maps after the starts or solutions are known. For a return
to the source progression the output need only satisfy its
congruence and \(|t'|<T\). It can be outside its clipped interval,
and neither other output coordinate needs to be integral.

Write a possible last row as
\[
 q t'=A t+B r+C z,\qquad
 1\le q\le Q,\quad J=6B^2+C^2=3(q^2-A^2)>0.                 \tag{2}
\]
The equation follows by preserving the dual form. Output sign
normalization can be absorbed in this row. All choices of input
signs are covered by the same family of integer coefficients.

### Reducing a return to a binary norm

Fix a signed difference \(\Delta=t'-t=gS_i\), using the
actual stride of slice \(i\). At given \(t\) put
\[
 L=(q-A)t+q\Delta,\quad Y=6Bz-Cr,\qquad
 F(t)=2Jt^2+6L^2.
\]
Then \(Br+Cz=L\) and
\[
        Jh^2-Y^2=F(t),\qquad
        r=(6BL-CY)/J,\quad z=(CL+BY)/J.                       \tag{3}
\]
Thus every solution injects into a pair \(h,Y\). In the
first hand example \(q=2,A=1,B=0,C=-3,\Delta=-12\);
\(J=9,L=-27,Y=183\) give both sides of (3) equal to 4,536.

At a contributing \(t\) we have \(0<F(t)\le JT^2<T^3\).
For square \(J\), the factors \(\sqrt J h\pm Y\) are positive
integers, giving at most \(\tau(F(t))\) choices. Otherwise
\(Y+h\sqrt J\) generates an ideal of norm \(F(t)\) in the
maximal order of the real quadratic field. There are at most
\(\tau(F(t))\) such ideals by the local counts. The positive
generator lies between \(1/(4QT)\) and \(4QT\) by bounding
both embeddings. Two increasing generators of the same ideal
with the same signed norm have ratio a positive unit of norm
one and trace at least three, hence ratio greater than two.
There are fewer than \(2^{29}\) possible generators per ideal.
This proof works also for \(J\) with square factors and does
not require computing the ideals.

### Uniform sum over the address

Write \(F=g_0 P\) with \(g_0\) the positive content of the
polynomial. Its leading coefficient is \(12q(q-A)\), so
\(g_0\mid12q(q-A)\). Let \(d_k(v)\) count ordered factorizations
of \(v\) into \(k\) positive integers. We use
\[
 \tau(m)\le16\sum_{\substack{v\mid m\\v\le m^{1/3}}}d_8(v).
                                                                    \tag{4}
\]
For exponents \(e\ge3\) include \(p^{\lfloor e/3\rfloor}\)
in \(v\), using \(e+1\le(1+\lfloor e/3\rfloor)^3\).
Among the \(a\) primes with exponent one include the smallest
\(\lfloor a/3\rfloor\), and among the \(b\) primes of exponent
two include the smallest \(\lfloor2b/3\rfloor\) once each.
Then \(v\le m^{1/3}\), and
\(2^a3^b\le16\cdot2^{3\lfloor a/3\rfloor+3\lfloor2b/3\rfloor}\).
Finally \(\tau(v)^3\le d_8(v)\) by assigning each prime copy
to one of eight bins according to its membership in the
three initial segments specified by the divisor exponents.

For the primitive quadratic \(P\), let \(\rho(v)\) count
its roots modulo \(v\). At odd \(p\) one has
\(\rho(p^e)\le2p^{\lfloor e/2\rfloor}\). At two use
\(4\cdot2^{\lfloor e/2\rfloor}\). If the leading term is
a nonunit, there is either no root or one simple root.
At two an odd linear term gives simple roots. In the remaining
cases complete the square and use the usual root count from
the valuation of its right hand side, including zero. This
permits repeated roots and \(\Delta=0\).

For \(v=a b^2\) with \(a\) squarefree, CRT gives
\(\rho(v)\le2\cdot2^{\omega(v)}b\). Submultiplicativity
of \(d_k\), together with \(2^{\omega(v)}d_k(v)\le d_{2k}(v)\)
and \(d_8(b^2)\le d_{36}(b)\), gives
\[
 \sum_{v\le T}\frac{d_8(v)\rho(v)}v
 \le 2\sum_{a,b\le T}\frac{d_{16}(a)d_{72}(b)}{ab}
 \le 2(1+\log T)^{88}.
\]
The doubling inequality follows by assigning each whole prime
power to one of two factors in \(d_k*d_k\). For the square
inequality, pair the sorted list of the \(2e\) bin labels of
each prime. Its \(e\) unordered pairs use 36 labels and recover
the original multiset. These estimates allow \(a,b\) to
share primes. At most \(3T/v\) integers in \((-T,T)\)
lie in one residue modulo \(v\le T\). By (4),
\[
 \sum_{\substack{|t|<T\\0<P(t)<T^3}}\tau(P(t))
 \le96T(1+\log T)^{88}<2^{K+2383}.                            \tag{5}
\]

### Summing all maps and starts

For each \(q,A\), the number of pairs \(B,C\) in (2) is at
most \(2\tau(J)\le4\tau(q-A)\tau(q+A)\) by counting ideals
and the two units in the maximal order of discriminant
\(-24\). Also \(\tau(g_0)\le6\tau(q)\tau(q-A)\).
Summing their product is bounded by
\[
 24\sum_{q\le Q,\ |A|<q}\tau(q)\tau(q-A)^2\tau(q+A)
 \le96 Q^2(1+\log(2Q))^{15}<Q^2 2^{382}.
\]
Use Hölder with four factors. Each of \(q,q-A,q+A\)
takes values through \(2Q\) at multiplicity at most \(2Q\).
As in (4), \(\tau(u)^4\le d_{16}(u)\), whose sum through
\(2Q\) is at most \(2Q(1+\log(2Q))^{15}\).

The stride is at least \(3T2^{-38}\), so \(|g|<2^{38}\).
For each draw there are fewer than \(2^{51}\) choices of
slice and difference. Any retained \(h,t\) belongs to a
single start by strip division. The [sampling population](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
is greater than \(2^{K+55000000-30}\) using
\(\delta>.1,\ C_{\rm area}>.6,\ T'>T/4,\ n\le2^{18}\).
Equations (3) to (5) and a union over 256 starts bound the
probability of a return to a source progression by
\[
 2^{8+51+29+2383+382+2(27498000)+30-55000000}=2^{-1117}.
\]
For a different draw we can even allow rotations of the
normalized sphere between **different heights**. Fix one source
point and one row of (2). The target ratio
\[
                    t'/h'=(At+Br+Cz)/(qh)
\]
is now prescribed. For each \(h'<T\) there is at most one
signed \(t'\). Even on extending each progression infinitely,
this picks at most one start in each of the two signed first
strips by reduction modulo the stride. The probability for
an independent draw is below
\(2^{-55000000+31}\). The weighted count of rows given above
also bounds their number, so including the two pure rows
\(t'/h'=\pm t/h\) costs fewer than \(Q^2 2^{383}\) rows.
The [ordinary mass upper](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlymass.md) bounds the
expected total number of source points by \(256\cdot 2^{18}\).
Sum over these points and 256 possible other draws to obtain an
additional probability below
\[
         2^{26+8+383+2(27498000)-55000000+31}=2^{-3552}.
\]
This argument uses the unconditional expectation over the
preassigned starts, even for adaptively chosen descendants.
Together the two estimates give the stated bound.

### Any preassigned list of real rotations

A different version does not require rational coefficients or
a denominator bound. Allow up to \(2^{20000000}\) real mixed
address rows in a list fixed independently of a given start,
including all intended sign choices. The list may depend on
other independent starts and on the slice index, by supplying
one list for each possible slice. The probability that any
listed row returns from any retained point back into its
source progression is below \(2^{-371000}\) over the whole
plan. This covers choices made from such a list after seeing
the actual points.

For fixed row and difference the return equation is a real
plane in \(r,z,t\). If the integer points of the plane in
\((-T,T)^3\) are collinear, they number at most \(2T+1\)
by a nonconstant coordinate. Each fixes a single positive
height. Otherwise cross two differences of three noncollinear
integer points to obtain an equation
\[
          Br+Cz=At+R,\qquad |A|,|B|,|C|<8T^2
\]
with integer coefficients, including \(R\). Again \(J=6B^2+C^2>0\).
Apply (3) with \(L=At+R\). Now \(0<F(t)<448T^6\) on a hit
and the two embeddings have magnitude below \(2^6T^3\).
Thus at most \(2^{30}\tau(F(t))\) height pairs occur at a
fixed address. The content \(g_0\) of \(F\) divides
\(2J+6A^2<2^{11}T^4\).

For \(p\ge 2^{21}\), \(e+1\le p^{e/21}\). At every smaller
prime \(e+1\le21\cdot 2^{\lfloor e/21\rfloor}\le21p^{e/21}\).
There are fewer than 560,000 smaller primes by the eight
classes prime to 30 per block, allowing also \(2,3,5\).
Consequently
\[
        \tau(g_0)\le21^{560000}g_0^{1/21}<2^{34513000}.
\]
For the primitive part use the sixth-root variant of (4),
\[
       \tau(m)\le2^{25}\sum_{v\mid m,\ v\le m^{1/6}}d_{64}(v).
\]
At exponents at least six take their floors after division by
six. For each exponent \(1\le e\le5\) occurring \(a_e\) times,
take the smallest \(\lfloor e a_e/6\rfloor\) such primes once
each. The sixfold divisor power of this chosen product loses at
most \(2^5\) per group and is at most \(d_{64}\) by the same
bin argument. Now \(v\le 3T\), with at most \(5T/v\)
representatives of each residue. The root argument in (5)
uses \(d_{128}\) and \(d_{4160}\) since there are 2,080
unordered pairs of 64 labels. It bounds the primitive-part
sum by
\[
  2^{25}\cdot10 T (1+\log(3T))^{4288}<2^{K+115805}.
\]
The list, contents, primitive parts, generators, slice and gap,
starts and population therefore cost at most
\[
 2^{20000000+34513000+115805+30+51+8+30-55000000}
     < 2^{-371000}.
\]
There is no search for the three points defining the plane
in this argument. This is a cardinality bound. A family
specified by a short description but indexed by more than the
allowed number of data-dependent choices need not satisfy it.

### Scope at the requested bit

An isometry with \(B=C=0\) only changes \(t\) to \(\pm t\).
At a prime slot the [unique positive representation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlycarry.md)
then leaves no distinct term to pair. On a composite slot,
address-preserving transformations can still pair representations.
The unrestricted Eisenstein involution has denominator two in
the mixed address row, including at fixed points. Outside the
exception every selected term is therefore an unpaired boundary
term for that involution. An implementation may still use a
long orbit through unselected points. If all matrix denominators
per step are at most \(2^b\), any composite isometry with a mixed
address after \(j\) steps and \(jb\le27498000\) falls under
the same return bound.

This is a counting estimate for exact rational rotations,
independent of the high-series matrix rank. It leaves open
nonlinear operations and implicit sums with larger
denominators. There was no timed search or candidate training.
The [23-answer price](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md) receives no measured
speedup. A remaining test is an identity that eliminates
whole unrestricted shells while
accounting for the crossing orbits without listing them.
