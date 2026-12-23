# Four reflection branches on quadratic residue fields

## Protocol before checking maps or fields · December 21, 2026

Test the unresolved [degree-five case](gfn_discovery_affine_descent.md#result-and-remaining-cases)
using the Tate normal form at parameter 12. Write the source
and target cubics as
\[
 F(u)=u(u^2+25u/4-32),\qquad G(v)=v(v^2-695v/4-2).
\]
The proposed map from F to G is
\[
 R(u)=u+60+\frac{132}{u-4}+\frac{144}{(u-4)^2}
              +\frac{1872}{u-16}+\frac{20736}{(u-16)^2}.
\]
Check \(F R'^2=G(R)\) exactly. Find the reverse quintic by
factoring the equation for points of period two under doubling
on G, then applying the same pairwise sum formula. Require
degree five, coprimality, squarefree branch cubics and four
fibers of type \(221\) over the algebraic closure. Verify the
composition by independent rational multiplication by five.

At each D = 8, 16, 32 and 64 take the first two primes of
each attainable type through \(k=40\) in each family
\(q=Dk+1\), k odd, and \(q=2Dk-1\), separating \(q=1,4\)
from \(q=2,3\) modulo five. Exclude 2, 3, 5 and bad reduction.
In the quadratic extension test all primitive \(2D\)-th roots.
Record exact factor degrees and repeated fibers. Compare the
root count to direct enumeration in the smallest available
field of each family. Require a five-cycle among regular
fibers somewhere in each of the ordinary maps. Any other
regular type than \(11111,221,5\) refutes the group prediction.

Both target cubics have the form \(v(v^2+av+d)\). If
\(s^2=d\) in the prime field take the smaller positive s.
Compare the ordinary map with its output changed to
\((v-s)/(v+s)\) on trace-zero values and to \(v/s\) on
norm-one values. Both conjugate the branch permutation
\(v\mapsto d/v\) to the action of Frobenius on target
values. Predict zero regular fibers of type 221 for the
forward map there and for the reverse when \(q=\pm1\bmod5\).
For the reverse when \(q=\pm2\bmod5\), predict **all**
regular fibers have type 221. Keep counterexamples and any
unavailable classes. Require an independent review. This
uses a single offline low-priority CPU thread, no prime labels,
paid jobs or accelerators.

## Two rational maps

The [replay](gfn_discovery_dihedral_panel.py) uses
\[
 R(u)=\frac{u(u^2+10u+16)^2}{(u^2-20u+64)^2},
 \qquad
 S(v)=\frac{v(v^2-50v+20)^2}{(5v^2+25v+1)^2}.
\]
The first formula is the sum in the protocol over a common
denominator. For \(H(x)=x(x^2+ax/4+d)\) write
\[
 T(x)=\frac{(x^2-d)^2}{4H(x)} .
\]
This is doubling on the abscissa of \(w^2=H(x)\). An abscissa
of a nonzero point of order five satisfies \(T(T(x))=x\).
The linear factors on F give 4 and 16. On G the unique
quadratic factor is \(5v^2+25v+1\). The pairwise sum for
the latter two roots r gives
\[
 S(v)=\frac{1}{25}\left(v-110+
 \sum_r\left(\frac{2G'(r)}{v-r}+\frac{4G(r)}{(v-r)^2}\right)\right).
\]
The scale and shift match the two leading powers in the
target cubic. Exact checks below certify the maps independently
of how these constants were obtained.

The identities
\[
 F(u)R'(u)^2=G(R(u)),\qquad G(v)S'(v)^2=25F(S(v))
\]
hold over the rationals after clearing denominators. Each
map has coprime numerator and denominator and an affine
Jacobian numerator of degree eight with eight simple roots.
The source roots of the cubic and infinity are unramified.
Zero and infinity map to themselves, and on the nonzero
source roots R acts as \((121u+1160)/9\) and S acts as
\((9v-1160)/121\). For every other preimage of a target
root the derivative identity forces even multiplicity. The
finite poles are likewise double. Each of the four target
branch values thus has multiplicities \(2,2,1\).

For an independent description, the two identities lift
R and S to maps on the elliptic curves by sending the
ordinate w to \(wR'(u)\) and \(wS'(v)/5\), respectively.
Each takes infinity to infinity. Hence each is a homomorphism
of elliptic curves, of degree five by comparison with both
degree-two abscissa maps. Composition on both abscissa
lines gives multiplication by five. The driver verifies this
by differential addition, using
\[
 x(P+Q)x(P-Q)=\left(\frac{x(P)x(Q)-d}{x(P)-x(Q)}\right)^2
\]
on adjacent multiples \(P,2P\) and then \(2P,3P\). The
dihedral group on five letters acts on the degree-ten
cover from the source curve to the target line by the
five kernel translations and inversion. These ten distinct
automorphisms give its entire geometric group. The induced
action on the five sheets after quotienting by inversion
is faithful. This proves the asserted geometric monodromy.

## A symmetric reduction can hide every five-cycle

All selected fields have characteristic outside 2, 3, 5, 11.
The two cubics stay separable and both maps retain degree five.
On a curve \(w^2=H(x)\) translation by the two-torsion point
\(U=(0,0)\) takes x to \(d/x\). Direct substitution gives
\(R(-32/u)=-2/R(u)\) and \(S(-2/v)=-32/S(v)\).
Whenever \(s^2=d\) in the ground field, the output
\((x-s)/(x+s)\) sends this permutation to negation and
\(x/s\) sends it to inversion.

For a regular primitive target in either of these corresponding
families the original abscissa satisfies \(x^q=d/x\).
Consequently a point Q above it satisfies
\(Q^{(q)}=\pm(Q+U)\), and \(Q^{(q^2)}=Q\) because U has
order two and is rational. The five abscissas in the fiber
are in bijection with the five points above Q, since
\(Q\ne -Q\). Label the points by translation by a kernel
generator. If Frobenius acts on that generator by the
multiplier \(\lambda\), then its square acts on the five
points by \(j\mapsto\lambda^2 j+c\).

On R both nontrivial kernel abscissas are rational, giving
\(\lambda^2=1\). On S their discriminant is \(605=121\cdot5\).
They are individually rational when \(q=\pm1\bmod5\) and
interchanged when \(q=\pm2\bmod5\). This is precisely the
distinction between \(\lambda=\pm1\) and \(\lambda=\pm2\)
on the two opposite pairs. The squared multiplier is
therefore 1 or −1 respectively. With multiplier 1 the
permutation is an identity or a five-cycle. With multiplier
−1 every permutation is a reflection. Thus **all regular
fibers of the symmetric reverse map have type 221** when
\(q=\pm2\bmod5\). At \(D=16,\ q=17,\ s=6\) this holds on
every primitive target. The symmetry is imposed in the
chosen field and may depend on q.

On these dyadic levels the trace fields have \(q=1\bmod8\).
Both target d values are squares there. The norm-one
fields have \(q=7\bmod8\) and both are nonsquares, so
the two proposed norm-one transformations are unavailable.
For ordinary targets the sign in \(Q^{(q^2)}=\pm Q\) need
not be positive. The resulting multiplier is still 1 or −1
after taking account of that sign, allowing all three types.

## Enumeration and cost

For each pair of conjugate primitive roots y, the factor
of \(X^D+1\) over the prime field is \(X^2+bX+c\). If
the map is P/Q, factor \(P^2+bPQ+cQ^2\) over that field.
Every root determines y and hence has even degree. An orbit
of length \(2j\) splits into two conjugate orbits of length
j over the quadratic field, one for each target. The
driver halves every factor degree and counts the type
twice. The point at infinity has rational image in all
panels. Repeated fibers were checked for the predicted
geometric multiplicities separately.

Each line below covers 240 primitive targets in eight
panels. The columns give individual fiber counts.

| Field | Map | Output | q mod 5 | 11111 | 221 | 5 | Ramified |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: |
| Trace | R | Ordinary | ±1 | 34 | 122 | 84 | 0 |
| Trace | R | Ordinary | ±2 | 10 | 128 | 102 | 0 |
| Trace | S | Ordinary | ±1 | 24 | 138 | 78 | 0 |
| Trace | S | Ordinary | ±2 | 16 | 124 | 100 | 0 |
| Trace | R | Symmetric | ±1 | 128 | 0 | 110 | 2 |
| Trace | R | Symmetric | ±2 | 136 | 0 | 100 | 4 |
| Trace | S | Symmetric | ±1 | 132 | 0 | 106 | 2 |
| Trace | S | Symmetric | ±2 | 0 | 240 | 0 | 0 |
| Norm | R | Ordinary | ±1 | 24 | 124 | 92 | 0 |
| Norm | R | Ordinary | ±2 | 16 | 116 | 108 | 0 |
| Norm | S | Ordinary | ±1 | 20 | 132 | 88 | 0 |
| Norm | S | Ordinary | ±2 | 24 | 112 | 104 | 0 |

Direct enumeration at \(q=17,31\) checked all 5,000 source
abscissas across the selected maps and sizes against the
factor counts for 112 primitive targets. A first run stopped
when a zero element in the extension field had a true Python
truth value. The corrected run uses explicit field equality.
All 96 panels passed the predictions. These 2,880 finite
fibers are exact controls for the obstruction, with repeated
maps and fields. They supply no prime frequency estimate.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --python 3.12 python -B -u gfn_discovery_dihedral_panel.py
~~~

The final M4 run used .14 CPU / .15 elapsed seconds. Including
the kernel and derivative pilots, an API check, the interrupted
run and both completed replays, total use was .55 CPU / .72
summed elapsed seconds, peak RSS 30,949,376 bytes. No physical
prime tests, training, inference, accelerator or cloud use.
The control warrants 0% savings and 1× against the
[funded schedules](gfn_discovery_survival.md#joint-support-and-revised-50-price)
of 112,524.691365 / 113,642.000729 T4-years under the two
density assumptions with screening, retries, proof and
independent replay. A uniform screening argument still needs
an auxiliary field that avoids the reflection obstruction
for the particular map.
