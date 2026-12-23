# A zero-carry basis for a label two below a square

## Question and result · 2026-12-19

Take a positive \(L=3\bmod6\) and \(N=L^2-2\), so
\(N=7\bmod24\). Compare the [centered mixed product](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonpair.md)
with a basis chosen at the integer \(L\). Require a
reversible map on all positive representations, including
nonprimitive ones. In particular a prime-only map would
be insufficient for the ordinary bit. The two tests are
whether the variable list of cross terms can be replaced
by a bounded list of carries and whether this also gives
the first direction from \(L\) alone.

There is an exact bijection
\[
 \boxed{\quad a_+^2+6b_+^2=N,\ a_+,b_+>0
   \quad\longleftrightarrow\quad
   x^2+3y^2=N,\ x=-1\bmod3,\ y>0 .\quad}                     \tag{1}
\]
Each direction uses at most one planar lattice reduction
and elementary integer operations on a supplied point.
The new basis has zero carry. The original centered
basis has \(|\ell|\in\{0,1,2,3,5\}\) and at most one
admissible positive-real source per signed mixed triple,
even on composites. Locating a point on either side
of (1) remains a separate computation.

## An integral form with fixed determinant

Write \(\xi^2=-6\), \(Q(w)=|w|^2\). For a positive
source choose the real sign \(a=\pm a_+\) with
\(L-a=2\bmod4\). Exactly one sign works since both
integers are odd. Start with either imaginary sign
\(b=\pm b_+\) and \(z=a+b\xi\). The form
\[
 q_z(c,d)=\frac{LQ(w)-\Re(z\bar w^2)}2
   =\frac{L-a}2c^2-6bcd+3(L+a)d^2,\qquad w=c+d\xi
\]
has determinant \(3(L^2-N)/2=3\) and represents an
odd integer at \((1,0)\). It is positive definite.
On a reduced oriented basis its minimum is at most
\(2\sqrt{3/3}=2\). A minimum of two would require
both diagonal entries two and cross term \(\pm1\),
making every value even. The minimum is therefore
one. The cross term is integral and can be shifted
to zero. The resulting Gram matrix is
\(\operatorname{diag}(1,3)\), so the first vector
is unique up to sign and its oriented perpendicular
complement is unique as well.

Call this basis \(w_0=c+d\xi,\ v_0=e+u\xi\), with
\(cu-de=1\), and write
\[
 m=Q(w_0),\quad m'=Q(v_0),\quad
 \bar w_0v_0=h_0+\xi,\quad
 z\overline{w_0v_0}=U_0+x\xi.
\]
The perpendicularity gives \(U_0=Lh_0\) exactly.
Taking norms yields \(h_0^2+3x^2=3N\), so
\(h_0=3y\) with \(x^2+3y^2=N\).
There is no zero \(y\) since \(N\) is nonsquare.
Conjugating \(z\) replaces the basis by
\(\bar w_0,-\bar v_0\), changes the sign of \(y\)
and preserves \(x\). Choose \(y>0\).

Multiplying the mixed product by \(h_0+\xi\) and
dividing by \(m'\) gives \(z\bar w_0^2\), whose
real part is \(Lm-2\). Using \(mm'=h_0^2+6\) gives
\[
 m'=3(L+x),\qquad m=L-x,\qquad
 z\bar w_0^2=Lm-2+y\xi,\qquad
 z\bar v_0^2=Lm'-6-3y\xi .                                  \tag{2}
\]
As \(x^2=1\bmod3\), \(m\) is a unit modulo three.
Being represented by \(Q\) forces \(m=1\bmod3\),
and hence \(x=-1\bmod3\).

## Inverse on all labels

Given the right side of (1), use \(m=L-x\) and
\(h_0=3y\). The lattice
\[
                  c+h_0d=0\bmod m
\]
has index \(m\), and all \(Q\)-values are multiples
of \(m\) since \(h_0^2+6=3m(L+x)\). In this lattice
the determinant of the quadratic form is \(6m^2\).
The two-dimensional reduction bound gives a nonzero
minimum at most \(2\sqrt2\,m\). A value \(2m\)
is impossible modulo three. Thus the minimum is
exactly \(m\). This includes \(m=1\).
For a minimizing \(w_0=c+d\xi\), set
\[
 v_0=w_0(h_0+\xi)/m=e+u\xi,\qquad
 e=(ch_0-6d)/m,\qquad u=(dh_0+c)/m .
\]
Both coordinates are integral, \(3\mid e\) and
\(cu-de=1\). In particular \(w_0\) is primitive,
regardless of the content of \((x,y)\). Its multiples
by \(1,\xi\) span the lattice by index, so only its
two signs attain the minimum.

Read the original form from this basis as
\[
 (uC-eD)^2+3(-dC+cD)^2=q_z(C,D).
\]
Its coefficients give
\[
        a=L-2(u^2+3d^2),\qquad b=ue/3+dc .                  \tag{3}
\]
For the last coefficient use \(3m+m'=6L\).
The determinant gives \(a^2+6b^2=L^2-2\).
Since \(m\) is odd and \(m'=3(L+x)\) is odd
(\(x\) is even modulo two by the norm equation
modulo eight), \(c,e\) are odd. Thus \(u-d\)
is odd by orientation, giving \(L-a=2\bmod4\).
Both axes are impossible at \(N=7\bmod24\).
Taking the absolute values in (3) recovers the
positive source. The oriented diagonalization above
recovers precisely the supplied \(h_0,x\). This proves
(1) without coprimality between the two coordinates,
a primality hypothesis or a list of divisors.

By the [ordinary parity identity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonturn.md),
the number on either side of (1) modulo two is
\(\tau(N)/2\bmod2\). Each positive solution of the
second norm has exactly one real sign with
\(x=-1\bmod3\). In any proposed row of these labels,
one may therefore use positive \(x,y\) directly
before forming the prescribed binary field weights.

## The original centered basis has five absolute carries

Return to the original positive-real convention and its
reduced basis \(w,v\) for \(T=\sqrt{N+1/8}\). In this
section \(m,m'\) denote their norms, \(h+\xi=\bar w v\),
\(U+V\xi=z\overline{wv}\), \(H=h^2+6=mm'\).
Use \(f,f'\) and \(g=Th-U\) for the two diagonal
entries and cross term of \(F_T=2q_z-(L-T)Q\).
Write \(\delta=L-T=15/(8(L+T))\), \(R=\sqrt N\).
The [centered bounds](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonpair.md) give
\[
 0<f<1,\quad |2g|<f<f',\quad ff'=3/4+g^2,\quad
                  |h|<8(T+R).
\]
Because \(U^2+6V^2=N(h^2+6)\), \(U\) and \(h\)
have the same parity. Thus \(U=Lh+2\ell\).
Initially \(|2\ell|\le |g|+\delta|h|<15.5\).
The norm equation becomes
\[
             (h+L\ell)^2+3V^2=(\ell^2+3)N .                \tag{4}
\]

Set \(D=q_z(w),\ D'=q_z(v)\) on this basis.
These are positive integers for either real sign.
Its cross term for \(q_z\) is \(-\ell\), giving
\[
 DD'=\ell^2+3,\quad
 2D=f+\delta m,\quad 2D'=f'+\delta m',\quad
                     -2\ell=g+\delta h .
\]
Since \(m\le f/(T-R)<8(T+R)\), we get \(2D<16\).
Expanding \(\delta^2(mm'-h^2)=6\delta^2\) gives
\[
 \frac{51}8-3\delta^2
  =D f'+D'f+2\ell g
  =\frac{3D}{4f}+\frac fD\big((Dg/f+\ell)^2+3\big).
                                                                    \tag{5}
\]
The arithmetic-geometric mean lower bound yields
\[
                    |\ell|<D/2+15\sqrt3/8 .
\]
Thus seven is impossible. Six would require \(D\ge6\)
dividing 39, and four would require \(D\ge2\) dividing
19, both impossible with \(D\le7\). Only
\[
                        |\ell|\in\{0,1,2,3,5\}
\]
remain. This is a necessary list, without any claim
that the possible frequencies are uniform.

## The sign of the carry

The orientation \(B=\Im_\xi(z\bar w^2)>0\) sharpens
the necessary list to
\[
       \boxed{\quad\ell\in\{-5,-3,-2,-1,0,1,2\}.\quad}
\]
For a positive carry one must have \(D'=1\), so \(D\)
is four or seven respectively. Moreover \(V<-L\) for
positive carries and \(|V|<L\) otherwise.

For \(\ell=0\), (4) gives \(|V|<L\) directly. For a
nonzero carry put \(j=|\ell|\), \(\sigma=\operatorname{sign}\ell\),
\(r=-\sigma g\), and \(t=(2j-r)/\delta\). Then
\(h=-\sigma t\), and \(t>2j\) since \(|g|<1/2\) and
\(\delta<1/3\) for \(L\ge3\). The condition
\[
             m' B=U+hV=\sigma(2j-t(L+V))>0
\]
forces \(V\le-L\) for positive carries and \(V>-L\)
for negative ones.

Consider any outlying value \(|V|\ge L\). Equation
(4) gives \(t^2-2Ljt+2(j^2+3)\le0\). Multiply by
\(\delta^2\) and substitute \(2L\delta=15/8+\delta^2\)
to obtain
\[
             (2j-r)(j/8-r)+\delta^2(6+jr)\le0 .
\]
Thus \(r>j/8\), forcing \(j\le3\). The real parts
of \(z\bar w^2,z\bar v^2\) give
\[
              Dm'=3(L+V)+jt,\qquad
              D'm=3(L-V)+jt .
\]
For positive carries this yields \(Df'\ge6+jr\).
For negative carries an outlier requires \(V\ge L\),
giving \(D'f\ge6+jr\). By (5) the other term is
strictly below \(3/8+jr\). Writing \(E=D'\) for
positive carries and \(E=D\) for negative ones,
both \(f,f'>2r\) give
\[
              E<j/2+3/(16r)<(j+3/j)/2\le2.
\]
Hence \(E=1\). For positive carries \(j=3\) would
require \(D=12\), impossible. Equality \(V=-L\)
would require \(t(2Lj-t)=2(j^2+3)\). Both factors
are even, excluding \(j=2\). For \(j=1\) the factors
would be two and four, whereas \(t>9/2\).

For negative carries with an outlier, \(D=1\) and
\(D'=j^2+3\). The three remaining possibilities all
contradict reduction.

* For \(j=1\), \(f'<3/8+r<\sqrt{3/4+r^2}\), but
  \(f'>f\) and \(ff'=3/4+r^2\).
* For \(j=2\), \(f\ge(6+2r)/7>\sqrt{3/4+r^2}\).
  Squaring the last comparison gives a positive
  difference \(45(1/2-r)(r-1/30)\) after multiplying
  by 49, since \(1/4<r<1/2\).
* For \(j=3\), (5) would give
  \(51/8>f'+12f-6r>18r>18(3/8)\).

Thus only the stated positive carries can leave the
range \(|V|<L\), and each must do so.

## Constant inverse width, including shared primes

For any supplied triple passing (4) compute
\[
        m=\frac{2D H}{LH-hU+6V}                             \tag{6}
\]
for \(1\le D\le7\) dividing \(\ell^2+3\). This follows
from \(2D=Lm-(hU-6V)/m'\). Require a positive integral
height dividing \(H\), then use the primitive lattice,
integrality, real sign, positive imaginary product and
reduction checks in the [pair inverse](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonpair.md).
No other height is needed. At a fixed height that
inverse has at most one source up to simultaneous
basis negation.

In fact at most one height survives. Write
\(J=\gcd(H,N,U,V)\). Since \(J\) is coprime to six,
\[
        4\ell^2=(U-Lh)^2=-12\bmod J
             \quad\Longrightarrow\quad J\mid\ell^2+3 .
\]
The [pair multiplicity bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonpair.md)
already settles \(J=1\). The five possible right
sides are \(3,4,7,12,28\), so \(J>1\) requires
\(J=7\) and \(|\ell|=2\) or 5. Two surviving heights
must then have \(D=d,7\) with \(d=1,4\), respectively.
By (6), \(\rho=f/D=2-\delta m/D\) is common to them.
The reduction inequalities require
\[
         |g|<d\rho/2,\qquad 7\rho<\sqrt{3/4+g^2}.
\]
They force \(\rho<1/\sqrt{65}\) or \(1/\sqrt{60}\)
respectively. The right side of (5) becomes
\[
    \frac{3}{4\rho}+\rho\big((g/\rho+\ell)^2+3\big)
    \ \ge\ \frac{3}{4\rho}+\rho\big((|\ell|-d/2)^2+3\big).
\]
The last expression is decreasing up to the respective
ceiling. There it equals \(54/\sqrt{65}\) or
\(57/\sqrt{60}\), both above \(51/8\). This contradicts
(5). Shared content cannot produce two accepted
positive-real sources here. The general counterexamples
in the pair study concern other labels.

## Exact relation between the two indices

The small multiplier in (4) can be removed by finitely
many trial divisions even when it shares a prime with
\(N\). This also relates a particular source, rather
than just the two total counts.

For the original signed source write \(z=\epsilon z_0\),
where \(z_0\) uses the real sign of (1) and
\(\epsilon=\pm1\). Use the diagonal basis of \(q_{z_0}\)
with **signed** \(y\) as required by \(z_0\).
Put \(\lambda=1\) for \(\epsilon=1\) and
\(\lambda=\xi\) otherwise, \(k=|\lambda|^2\).
Then \(\lambda^2=\epsilon k\). Write
\[
 \lambda w=r w_0+s v_0,\qquad
 \lambda v=t w_0+n v_0,\qquad rn-st=k .
\]
Consequently \(\ell=-(rt+3sn)/k\). Set
\[
                P=(3sn-rt)/k,\qquad S=(rn+st)/k .
\]
These are integers. For \(k=6\), the real coordinates
of \(w_0,v_0\) are respectively a unit modulo six
and three modulo six. Divisibility of both columns
by \(\xi\) gives \(r=3s\bmod6,\ t=3n\bmod6\),
which suffices. By the diagonal form,
\[
 P^2+3S^2=(r^2+3s^2)(t^2+3n^2)/k^2=DD'=\ell^2+3 .
\]
With \(\eta^2=-3\), expansion using (2) yields
\[
 \boxed{\quad (h+L\ell)+V\eta=(P+S\eta)(x-y\eta) .\quad}       \tag{7}
\]
Indeed the real part is \(Px+3Sy\) and the imaginary
coefficient is \(Sx-Py\). Thus either use (6) or
try all factors \(P+S\eta\) in (7), divide, require
integral coordinates with the prescribed real sign,
invert (1), and check the positive-real centered basis
against the supplied triple. The largest list has
12 factors, at norm 28, from absolute pairs
\((1,3),(4,2),(5,1)\) and their signs. Division
by just one predetermined factor need not give the
source. Final checks and deduplication are essential
if using the division route. Conversely (7) and the
five absolute carries give a constant list of possible
triples per supplied point, or one can reduce the
original form directly.

## Hand controls and cost

* At \(L=3,\ N=7\) take \(z=1+\xi\). The diagonal
  basis is \(1,3+\xi\), with \(h_0=3,\ U_0=9\),
  \(x=2,\ y=1\). Here \(\operatorname{nearest}(3T)=8\).
  The centered basis is \(4+\xi,3+\xi\), giving
  \(h=18,\ U=48,\ V=-1,\ \ell=-3\) and
  \(9-\eta=(3+\eta)(2-\eta)\). Keeping only the
  original centered carry zero would miss this point.
* At \(L=39,\ N=1519=7^2\cdot31\), the three signed
  pairs \((14,21),(-34,11),(38,5)\) have
  \(m=25,73,1\). Their first vectors can be taken as
  \(-1+2\xi,7+2\xi,1\). Formula (3) gives positive
  sources \((35,7),(13,15),(37,5)\). These exhaust
  the positive sources by the split-prime count
  \((2+1)(1+1)/2=3\). The imprimitive first source
  changes the ordinary parity.

For a deterministic bound starting with \(L\) alone,
apply the [angular interval solver](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonjoint.md)
to positive \(x,y\) in (1). Replace six in the norm
and harmonic relation by three. The coefficient row
bound \(12^d\) persists since
\((1+\sqrt3)^{2j}4^{d-j}\le12^d\), and
\(N-3y^2\) has two simple roots. All translation,
rounding and exact eliminant checks therefore apply.
For \(b=\lceil\log_2 L\rceil\) and degree \(d\ge1\)
this costs at most
\[
                2^{\lceil(d+1)b/(2d+1)\rceil+8}
\]
blocks per label with polynomial bit work in \(b,d\)
per block. Choosing \(d=b\) gives \(O(\sqrt L)\)
blocks before those polynomial costs. This is below
an exhaustive linear scan of \(h\), with the same
exponent as applying the interval solver to the
original norm. At 100 million digits even its limiting
block count has a scale of about \(2^{83\,000\,000}\)
per label. Neither (1) nor (7) supplies the first
direction for free. A new method must locate or sum
the Eisenstein representations using \(L\) itself.

This is a paper derivation with hand checks. There
was no training, timing or production arithmetic.
The new sampling law needs its own prime supply,
proof, replay and end-to-end price before one can
assign a discovery probability.
