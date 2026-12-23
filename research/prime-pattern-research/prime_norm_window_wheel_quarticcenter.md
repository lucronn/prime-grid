# Seven scalar products for the cubic center

The [integer and finite-field checks](prime_norm_window_wheel_quarticcenter.py)
verify a three-point circular square in **seven base-field products
and 42 additions**. The eight-product alternative costs 40 additions
and has a shorter dependency chain. At \(2^{18}\) triples the first
formula saves 262,144 products and adds 524,288 additions per channel.
Actual throughput depends on reduction cost, live registers and the
surrounding transform.

## Input, output and scale

Use \(i^2=-1\) over a [split prime](prime_norm_window_wheel_quarticprice.md)
\(p=3k2^{33}-1\). For \(x,y,z\in\mathbb F_p[i]\) the ordered
coefficients of \((x+yZ+zZ^2)^2\bmod (Z^3-1)\) are
\[
 C_0=x^2+2yz,\qquad C_1=z^2+2xy,\qquad C_2=y^2+2xz.
\]
The center returns \(3(C_0,C_1,C_2)\), matching an unnormalized
length-three forward transform, pointwise square and unnormalized
inverse. For example, \((0,1,0)\) must give \((0,0,3)\).

For the real negacyclic square of length \(2n\), \(n=3N\) and
\(N=2^{18}\), pack the two halves as \(x_j+i x_{j+n}\).
This evaluates in the factor \(X^n=i\). Real input determines the
conjugate factor, and the real and imaginary parts recover the
two output halves. Write \(Y=X^3,\ Z=X^N\). Since \(\gcd(3,N)=1\),
each index \(j\) has unique \(0\le a<N,\ 0\le b<3\) with
\(3a+Nb=j+qn\). The coefficient of \(Y^aZ^b\) is the input
coefficient times \(i^{-q}\). Undo that phase on return. This
Good–Thomas arrangement uses \(Y^N=Z^3=i\). After the three
length-\(N\) transforms, replace the \(Z\) transform, square and
inverse with the center at each frequency.

For \(Z^3=i^h\), insert \(Z=i^{-h}Z'\) with \(Z'^3=1\).
Pre-rotate input \(j\) by \(i^{-hj}\) and post-rotate output
\(j\) by \(i^{hj}\). In particular at \(h=1\), feed
\((x,-iy,-z)\) and return \((r_0,ir_1,-r_2)\). These phases
use swaps and signs. The unnormalized full inverse has scale
\(3N\). Apply any per-frequency scaling identically to the three
inputs of the center or account explicitly for distinct scales
in every cross term.

## Five products for the nonconstant part

Put
\[
 S=(x+y+z)^2,\qquad m=x-y=a+ib,\qquad n'=y-z=c+id.
\]
Compute \(S\) with two scalar products using
\((s+it)^2=(s-t)(s+t)+i(2st)\). Keep \(l=a-b\) and \(h=a+b\)
for reuse in the five other products
\[
 A=lh,\qquad E=(l+c)(h+d),\qquad
 B=(c-d)(c+d),\qquad C=(a-d)(b+c),\qquad D=(a+d)(b-c).
\]
With \(w=C-D\), form
\[
 R=(A-B)+i(C+D),\qquad
 J=(B+w)+i\big(2(E-A)-w\big),\qquad H=R+J.
\]
The three outputs, in coefficient order, are
\[
 \boxed{S+R+H,\qquad S-R+J,\qquad S-J-H.}
\]

Indeed, \(C+D=2(ab-cd)\), \(w=2(ac-bd)\), and
\(E-A=(ac-bd)+(ad+bc)+cd\). Thus
\[
 R=m^2-(n')^2,\qquad J=2mn'+(n')^2.
\]
Let \(D_0=(y-z)^2,\ D_1=(x-y)^2,\ D_2=(x-z)^2\).
Each \(C_j=x^2+y^2+z^2-D_j\). Since
\(R=D_1-D_0,\ J=D_2-D_1,\ H=D_2-D_0\), the boxed expressions
follow from \(C_0+C_1+C_2=S\).

One route to the five products is to search for factored forms
sharing a nuisance term. The four coordinates of \(R,J\) span
a four-dimensional space of rational quadratic forms. Project
products of linear forms with coefficients \(0,\pm1\) modulo this
space. The products \(A,B,C,D,E\) have proportional projections.
Explicitly, modulo that space \(A=B,\ C=-B/2,\ D=B/2,\ E=B/2\).
Subtracting multiples of their common term recovers all four
coordinates with the displayed small coefficients.

### Scope of the product count

Seven is minimal for a single layer of products of rational linear
forms with rational linear recombination that works identically
over the integers. The six coordinate forms of the square span a
six-dimensional space. A linear combination \(\lambda(x^2)\)
vanishing identically polarizes to \(\lambda(xy)=0\), so setting
\(y=1\) forces \(\lambda=0\). The rational algebra is
\[
 \mathbb Q(i)[Z]/(Z^3-1)
 \simeq\mathbb Q(i)\times\mathbb Q(i,\sqrt{-3}).
\]
The second factor has degree four over the rationals since
\(\sqrt{3}\notin\mathbb Q(i)\). Any functional nonzero on that
factor gives a quadratic form of rank at least four. For a nonzero
\(x\) in the field, multiplication by \(x\) is bijective, so the
polarized form restricted to that field has zero radical. A product
of two scalar linear forms has rank at most two. If six such
products spanned the six output forms, each product would lie in
their span and could involve only the first factor. Its dimension
is two, a contradiction. This argument concerns universal rational
formulas. The algebra over the chosen prime fields splits further.

## Comparison and register demand

For the eight-product center use the four complex squares
\(S,D_0,D_1,D_2\). Put \(e_j=D_{j+1}-D_j\) with indices modulo
three. Emit \(S+e_j-e_{j-1}\) at index \(j\). This gives the same
scale three with two fewer scalar additions.

The conventional transform uses
\[
 s=y+z,\qquad T=x+s,\qquad A=x-s/2,\qquad
 E=i\gamma(y-z),\quad \gamma^2=3/4.
\]
It returns \((T,A+E,A-E)\). The inverse uses the same formula
with outputs one and two exchanged. The two modular halves in
each transform require a parity-dependent correction. Doubling
all three outputs instead uses \(2T,\ 2x-s,\ 2\gamma\) and gives
scale \(3\cdot2^3=24\) after the square and inverse.

| Circuit | Scale | Products | Add/sub | Halves | Dependency depth | Product depth | Peak live scalars |
|---|---:|---:|---:|---:|---:|---:|---:|
| Five products plus DC square | 3 | 7 | 42 | 0 | 9 | 1 | 11 |
| Four complex squares | 3 | 8 | 40 | 0 | 6 | 1 | 12 |
| Three-point transforms | 3 | 10 | 33 | 4 | 10 | 3 | 11 |
| Doubled transforms | 24 | 10 | 41 | 0 | 8 | 3 | 11 |

Count a doubling as one modular addition. The seven-product path
uses eight additions for the sum and differences, three for the
DC square, ten to prepare \(A\) through \(E\), nine for \(w,R,J,H\)
and twelve for the outputs. A simple additive cost model favors it
over eight products when one scalar multiplication costs more than
two additions. The graph depths count each scalar operation as one
step. The live counts use the replay's evaluation order, permit a
last-use input to be overwritten and hold all outputs until the
end. A scalar occupies two 32-bit words. Multiplication temporaries,
overflow corrections, address arithmetic, the surrounding transform,
constant caching and compiler allocation all affect real register
usage. The extra three dependency levels can outweigh the product
saving on a latency-limited device.

## Checks

The two division-free scale-three formulas passed 42 integer
coefficient checks. Evaluating at the six basis vectors and the
15 pairwise sums determines every coefficient of each homogeneous
quadratic, including mixed terms. The reference performs all nine
ordered products and reduces by \(Z^3=i^h\). The four circuits
then passed 4,224 checks over the two \(v=1\) split fields
18,446,740,500,296,761,343 and 18,446,734,934,019,145,727, including
all four phases, high residues and random inputs. All 32 directed
output-order swaps were detected. The low-priority M4 run used
0.13 CPU seconds, 0.15 wall seconds and 34,553,856 bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_wheel_quarticcenter.py
~~~
