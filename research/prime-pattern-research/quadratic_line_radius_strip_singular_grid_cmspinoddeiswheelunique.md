# Canonical recovery from a finest slope block on both lifts

## Statement · 2026-12-19

Fix the [joint wheel sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
and the four signed charts of the [complete block sum](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgalois.md).
At the finest grouping one block gives three
parameter coordinates modulo \(2^{55745320}\).
For the [two physical lifts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md),
the coarser graph fixes the fourth at that precision.
Given the block and the start, a rank-four lattice
and one sequence of four exact rounding steps
suffice to recover its contribution or certify
absence whenever the basis passes the test below.

The unconditional probability that **any actual
integer contribution on either lift** fails this
test in any of the 386 draws is below
\[
                         2^{-1490594}.
\]
This includes multiple representations and terms
that later cancel. The same test handles both
lifts together, so outside the exception each
occupied block on one row contains just one
point. The bound concerns occupied blocks.
A failed basis test on an arbitrary proposed
block alone gives no exclusion certificate.

This transfers the [earlier isolation argument](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md)
to the full sampled distribution. It uses a
different metric for the rounding test so that
the short-vector event is invariant under the
twelve representations of each oriented point.
The block labels themselves are still required.

## From the signed chart to the integral basis

Use \(K=166490646,\ T=2^K,\ d=111490646,\ D=2^d\),
\(\ell=55745320,\ L=\ell+2=55745322,\ m=2^L\).
In a chart the physical coordinates are
\[
       Z=(u,v,c,w)=(1,2\epsilon,1,2\delta)+4z,
       \qquad \epsilon,\delta\in\{0,1\}.
\]
Their two outputs are
\[
 \begin{aligned}
  2y&=u^2+v^2+3(c^2+w^2),\\
  2x&=v^2+2uv-u^2-3(w^2+2cw-c^2).
 \end{aligned}
\]
The supported slope modulo eight distinguishes
the chart. Within that chart the finest slope
class fixes the three nonpivot entries of \(z\)
modulo \(2^\ell\) by the invertible gradient
map. Both lifts satisfy the same graph modulo
\(2^{d-3}\), so its unit pivot determines the
fourth entry modulo \(2^\ell\). This gives
\(Z\bmod m\).

Write \(\pi_2=\sqrt2,\ \eta=1+\sqrt2\),
\(\omega=(-1+\sqrt{-3})/2\),
\(F=\mathbb Q(\sqrt2)\), \(E=F(\omega)\).
Conjugation denoted by a bar fixes \(F\).
The [integral generator](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md) is
\[
 \begin{aligned}
 U&=u+v+v\pi_2,\qquad V=c-w+c\pi_2,\\
 \gamma&=(U+V\sqrt{-3})/\pi_2
      =(U+V)/\pi_2+\pi_2 V\omega,\\
 \gamma\bar\gamma&=\eta(x+y\sqrt2),\qquad
 H(\gamma)=\mathrm N_{E/\mathbb Q}\gamma=2y^2-x^2 .
 \end{aligned}
\]

There is no lost bit from dividing by \(\pi_2\).
Both lifts share \(x=x_0\bmod m^2\), since
\(m^2=D/4\) divides both \(D/2\) and the stride
\(R'\). Choose a representative of \(Z\bmod m\)
with \(x=x_0\bmod 2m\), first checking agreement
modulo \(m\). Changing \(Z\) by \(m(i,j,k,h)\)
changes \(x\) modulo \(2m\) by
\(m(i+j+k+h)\), by the two odd first coordinates.
The same parity is the constant coefficient of
the change in \(U+V\) divided by \(m\).
Hence the difference of any two such representatives
in \(U+V\) is a multiple of \(m\pi_2\).
Their \(\gamma\)'s agree modulo \(m\) in
\(\mathcal O_E=\mathbb Z[\sqrt2,\omega]\).
One can adjust the representative using just \(i\).

## One affine lift and its certificate

For integral coordinates write \(\gamma=A+\eta C\)
with \(A=a+b\omega,\ C=c_1+f\omega\).
Use the positive definite squared norm
\[
 \|\gamma\|_y^2=y(\gamma)=N_0(a,b)+N_0(c_1,f),
          \qquad N_0(a,b)=a^2-ab+b^2 .
\]
Then \(x(\gamma)=2ac_1-af-bc_1+2bf+
N_0(c_1,f)-N_0(a,b)\). Each quadratic block
of the metric has eigenvalues \(1/2,3/2\).
Put \(S=\sqrt T/m=2^{27500001}\).
For \(r_0=\gamma\bmod m\), first check both
outputs modulo \(m\). Writing \(\gamma=r_0+mt\),
the equations through \(m^2\) are exactly
\[
  \nabla x(r_0)\cdot t=(x_0-x(r_0))/m\bmod m,\qquad
  \nabla y(r_0)\cdot t=(y-y(r_0))/m\bmod m .
\]
The two gradients are independent modulo two
as in the earlier lift, since \(A,C\) are distinct
nonzero elements modulo two. An odd minor gives
one origin \(t_0\) and the homogeneous lattice
\[
   \Lambda_{r_0}=\{v:\bar r_0v+r_0\bar v=0\bmod m\},
          \qquad [\mathbb Z^4:\Lambda_{r_0}]=m^2 .
\]

Use a reduced basis \(v_1,\ldots,v_4\) of this
lattice, with orthogonalization in the \(y\)
metric and \(\|v_{i+1}^*\|_y^2\ge
\|v_i^*\|_y^2/2\). This is the ordinary LLL
inequality with the Gram matrix of \(2y\) integral.
Check membership, determinant and the inequalities.
Require
\[
                         \min_i\|v_i^*\|_y^2>4S^2 .       \tag{1}
\]
Starting at \(r_0/m+t_0\), subtract the nearest
integer multiple of \(v_i\) using the projection
onto \(v_i^*\), in order \(4,3,2,1\).
Every physical \(\gamma/m\) has squared norm
\(y/m^2<S^2\). Each orthogonal component of any
such solution must therefore be strictly inside
one half-step. Earlier basis vectors do not
affect the components already fixed. This proves
that the rounded point is the only possible one.
Recover \(U,V\) from the two coefficients of
\(\gamma\) in \(1,\omega\), and then the original
four coordinates. Check integrality, orientation,
the block, exact height, original address or
shifted address, and signed slot in the request.
All these checks can be done exactly.

Failure of (1) implies an **intrinsic** exceptional
event. There is a nonzero \(v\in\Lambda_{r_0}\)
with \(\|v\|_y^2\le32S^2\), since otherwise
\(\|v_1\|_y^2>32S^2\) and even three successive
halvings give (1). Any such vector has coordinate
sup norm at most
\[
                           R=8S .
\]
Only the larger coordinate box will be needed
for the following upper bound.

## Counting the exceptional low classes

For \(t\ge2\) the full low population modulo
\(2^t\) is
\[
     x(r)=1\bmod4,\qquad H(r)=-1\bmod 2^{t+1}.
\]
It has \(3\cdot 2^{3t}/4\) elements. At two the
two Eisenstein coordinates are distinct and
nonzero. This is equivalent to \(H=7\bmod8\).
At four, negating the first coordinate exchanges
the two signs of \(x\bmod4\). Each further bit
has eight lifts because \(g=\nabla H/2=
2y\nabla y-x\nabla x\) has an odd component.
Consequently the reduction to each shorter
precision is uniform. Also \(H(r)\bmod 2^{t+1}\)
is determined by \(r\bmod 2^t\), since all first
derivatives of \(H\) are even.

Fix a nonzero vector \(v\) in the coordinate
box, and let \(j\) be its minimum coordinate
valuation. Write \(v=2^j\pi_2^e v'\), \(e=0,1\),
with \(v'\) a unit at \(\pi_2\). This uses the
residue field \(\mathbb F_4\) at that prime.
Set \(t=L-j-1\), which is greater than three
throughout the box. Lattice membership implies
\(\operatorname{Tr}_{E/F}(r_0/v')=0\bmod2^t\).
In the basis \(1,\omega\) this trace is \(2a-b\).
Thus
\[
 r_0=v'\sqrt{-3}\,(A+B\sqrt2)\bmod 2^t,
 \qquad 9H(v')(A^2-2B^2)^2=-1\bmod 2^{t+1}.
\]
The extra norm bit follows from the even
derivatives just noted. The odd square on the
right gives at most two opposite values of
\(A^2-2B^2\bmod2^t\), by reducing the four
possible roots modulo \(2^{t+1}\). For each \(B\)
at most one of the two values is possible,
because \(A\) is odd and \(1-2B^2\bmod8\)
is fixed. Then at most four \(A\bmod2^t\)
remain. The resulting fraction for this \(v\)
is at most \((16/3)2^{-2t}\).

Count opposite vectors only once. Put
\(a_j=R/2^j\), with \(0\le j\le\log_2 R\).
Before dividing by two the count is at most
\((2a_j+1)^4\le c_j a_j^4\), with \(c_j=17\)
for \(a_j\ge64\) and \(81\) otherwise. The latter
indices are all above ten. Thus
\(\sum_j c_j 2^{-2j}<23\), by the geometric
series. The union fraction in the full low
population is bounded by
\[
 \begin{aligned}
 p_{\rm bad}
 &\le \frac{64}{3}\frac{23}{2}\,R^4\,2^{-2L}\\
 &<2^{2K-6L+20}=2^{-1490620}.                              \tag{2}
 \end{aligned}
\]
The intrinsic event is a subset of this union.
Its definition uses only the low residue.

## Transport to the two physical lifts

Take \(q=65536,\ \rho=175/1024,\ T'=M2^{K-47693}\),
\(X={T'}^2\). The actual annulus is
\(\rho T'\le y<T'\). For the two lifts the
targets of \(H\bmod2D\) are \(D-1\) and \(-1\),
respectively. The odd conditions are \(3\nmid y\)
and
\[
       (2y^2-x_\pm^2,M)=1,\qquad
                   x_+=x,\quad x_-=x-D/2 .
\]
Each allowed output gives one start of its
specified lift, by reducing \(x_\pm\) modulo
\(R'\). The two target classes are disjoint.

For each oriented contribution there are twelve
distinct integral generators of that orbit from
the six roots of unity and relative conjugation.
Indeed the displayed oriented generator is one
modulo \(\pi_2\), leaving only the units \(\pm1\)
at this residue. With conjugation these give
independent changes of sign on \(U,V\), both
nonzero. Exactly one sign choice has \(u,c=1\bmod4\).
Hence different oriented terms have disjoint
orbits. Multiplication by a root of unity or
relative conjugation preserves both outputs and
the \(y\) metric, and carries \(\Lambda_{r_0}\)
to the lattice at the transformed residue.
The intrinsic exceptional event therefore holds
on all twelve generators or none. This allows
division by twelve after bounding its mass.

For completeness use the [absolute cube majorant](quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole.md)
with parameters
\[
 B_0=2^{55745324},\qquad P_0=D/B_0,\qquad
 R_0=2^{20000000},\qquad W=3M .
\]
Tile in integral-basis coordinates by half-open
cubes of side \(WB_0R_0\). For each allowed odd
class modulo \(W\), both dyadic targets reduce
to the same low population modulo \(B_0\)
with the norm specified modulo \(2B_0\).
There are \(3B_0^3/4\) such low residues, and
the exceptional fraction is bounded by (2).
Writing a point as \(r+WB_0 w\) using the CRT
residue \(r\bmod WB_0\), the four intervals
for \(w\) have length \(R_0\). The remaining
congruence is
\[
        Wg(r)\cdot w=(H_{\rm target}-H(r))/(2B_0)
                                   \bmod P_0 ,
\]
since \(2D\mid B_0^2\). Its constant Fourier
term is exactly the expected density \(1/P_0\).

For each nonzero frequency with reduced denominator
\(Q\mid P_0\) and odd numerator \(a\), use
\(\xi=Wa g(r)\bmod Q\). If \(Q\le R_0\) an
odd component gives a zero sum. For \(Q>R_0\)
the product of the four normalized interval
bounds, summed over all \(\xi\), is at most
\((Q/R_0)^4(3+\log Q)^4\).
The trace matrix divided by two in the integral
basis has determinant 36. Thus \(\xi\) fixes
\(Wa H(r)/r\bmod Q\) to at most four possibilities.
Its norm is \((Wa)^4 H(r)^3\), giving at most
eight \(a\bmod Q\) since \(W\) and the prescribed
norm are odd. Each fixes \(r\bmod Q\). Allowing
all \((B_0/Q)^4\) lifts at the fixed odd class
therefore bounds the absolute error relative
to the **unrestricted low** main term by
\[
  \frac{128}{3}\frac{B_0}{R_0^4}
       \sum_{\substack{Q\mid P_0\\Q>R_0}}(3+\log Q)^4
                         <2^{-24000000}.
\]
There are fewer than \(2^{26}\) terms, each
below \(2^{104}\). The same bound applies after
restricting to the exceptional low subset,
because only absolute values were summed.
This charges the error once for the whole
subset, regardless of the number of short vectors.

For an upper bound take all cubes intersecting
the annulus. The diameter in the metric
\(\sqrt{y/T'}\) is below
\(8MB_0R_0/\sqrt{T'}<2^{-7450000}\).
Expanding the two bounding fourth powers at
\(1,\sqrt\rho\) increases volume by a relative
factor below \(1+2^{-7400000}\).
The original volume is \(2\pi^2(1-\rho^2)X/3\).
The dyadic density for each full target is
\(3/(4D)\). The odd densities at three and
on the wheel are exactly the ones in the
[two-lift calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md),
since the change of basis from \(Z\) to \(\gamma\)
is invertible modulo \(3M\). Dividing by twelve
and by the number of starts thus gives precisely
the two main terms \(\mu_+,\mu_-\) there.

Finally \(386(\mu_++\mu_-)<62000000<2^{26}\).
The probability of even one failure anywhere
is bounded by its expected count, at most
\[
 62000000(1+2^{-7400000})
       (2^{-1490620}+2^{-24000000}) < 2^{-1490594}.
\]
There is no additional factor for the slot
count, the two signs, the number of blocks
or the 18 descents. All descendants use subsets
of the physical terms of their root. This is
a probability over the joint draws before
conditioning on any answer. The calculation is
independent of prime-density hypotheses.

The argument supplies a decoder given a block.
It gives no cost bound for locating the occupied
blocks. The basis and rounding operations still
require production-size arithmetic. No production
timing or improvement to the 50 percent search
estimate is claimed here.
