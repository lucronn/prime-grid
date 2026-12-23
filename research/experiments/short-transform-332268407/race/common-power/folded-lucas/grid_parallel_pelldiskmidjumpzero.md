# A shared lift through the two runs of even sections

For the [quadratic family](grid_parallel_pelldiskmidnine.md), the first
**55,365,447 inner sections** can be applied with the low address in a
single affine lift. It covers all \(2^{27}\) labels together and only
passes surviving points to the rest of the calculation. The resulting
algorithm uses \(2^{110730954}\) low rows and at most a constant times
this many candidate triples. Its arithmetic cost per row or triple is
polynomial in the bit length.

The [coordinate scan](grid_parallel_pelldiskmidnine.md#direct-enumeration)
visits over \(2^{166096402}\) odd y values. The lift reduces this
exponent, but even its row count remains infeasible. In the
[replay](grid_parallel_pelldiskmidjumpzero.py) all intermediate
point sets matched an independent sweep. A four-label case ran
faster than that scalar control, while the eight-label cases ran slower.

## Reducing the masks to one short interval

Set \(q=166096406,\ t=2^{q/2},\ Q=t^2,\ R=Q/8,\ H=2^{27}\).
Use the [signed rectangle](grid_parallel_pelldiskmidpowers.md#a-single-rectangle-and-its-weights)
\[
 g(u)=16u^2+11u,\qquad h(v)=2v^2+v,\qquad
 -R/8\le u<R/8,\quad -R/2\le v<R/2 .
\]
The norm is \((32u+11)^2+8(4v+1)^2=129+64(g(u)+h(v))\).
Let \(B=(N_0-129)/64\) and
\[
 w_j=j(1+5j)/2,\qquad P=1+w_{H-1}=45035995669725187<2^{56}.
\]
Here \(5w_j\) equals \(\delta_j\) in the
[section formula](grid_parallel_pelldiskmidsection.md#the-two-repeated-operations).
The equation for the mark at j is
\[
              g(u)+h(v)=B+5Rw_j-Rtj.                           \tag{1}
\]

Choose a cut \(M=2^b,\ L=R/M\) with \(M^2\mid Rt,\ L\ge8,\ M\ge16L\)
and \(PL<M\). The target choice is
\[
 b=\left\lceil\frac{2(q-3)+56}{3}\right\rceil=110730954,\qquad
 L=2^{55365449}.
\]
The last term of (1) disappears modulo \(M^2\). Temporarily allow
every integer \(0\le w<P\) in place of \(w_j\). This costs a factor
in the size of the interval but removes the nonlinear condition on j
from every row.

In the earlier [midpoint lift](grid_parallel_pelldiskmidgeo.md),
all labels shared a target modulo the square of the cut, so two high
coordinates sufficed. Here the labels share an interval of targets,
requiring a third coordinate. The earlier \(2^{110730945}\) rows
and adaptive lower bound concern that other family.

## The affine equation

For \(0\le v_0<M\), solve \(g(u_0)=B-h(v_0)\bmod M\) uniquely
in \(0\le u_0<M\). The polynomial begins as \(11u\bmod16\).
Newton lifting with the odd derivative doubles the number of correct
bits at each step. Set
\[
 u=u_0+Mx,\quad v=v_0+My,\quad
 \alpha=32u_0+11,\quad \beta=4v_0+1,\quad
 c=(B-g(u_0)-h(v_0))/M .
\]
After dividing by M the congruence for the high words x and y becomes
\[
 \alpha x+\beta y=c+5Lw\bmod M,\qquad
 -L/8\le x<L/8,\quad -L/2\le y<L/2,\quad 0\le w<P.           \tag{2}
\]
The number of selected low bits beyond the address in the section
formula is \(2b-(q-3+58)=55365447\). Indeed, at that address
the subsequent selection on a series D uses \(zD(z^5)\), so each
additional zero section requires another bit of \(5i+1=0\) modulo
a power of two. This fixes one residue of i, and (1) has that residue.

When (2) returns a point, retain w only if \(1+40w=\ell^2\) with
\(\ell=1\bmod10\) positive. This recovers \(j=(\ell-1)/10\).
The remaining 27,682,697 inner selections and one outer bit together require
\[
             \frac{B+5Rw-g(u)-h(v)}{M^2}
             \quad\text{divisible by}\quad Rt/M^2=2^{27682698}.
\]
The quotient after that division must equal j, exactly the remaining
outer reading. Each success toggles the mark at j. A mask or field
weight can instead be accumulated directly there.

## Bounding the total number of returned triples

In each nonempty row choose an anchor of least y. The differences
\((a,d,s)\) of other points from that anchor are distinct and satisfy
\[
                  a=(5Ls-\beta d)/\alpha\bmod M.              \tag{3}
\]
For fixed d with \(0<d<6L\), write \(G=2^{2+\nu_2(d)}\le16L\).
As the row varies, the right side of (3) takes every residue in one
class modulo G exactly G times.

To prove this, let two low v values differ at valuation e. Their low
u values agree modulo \(2^e\), by the unique root property. Thus the
change of \(\alpha^{-1}\) vanishes modulo \(2^{e+5}\) while the
change of \(\beta\) has valuation \(e+2\). In the difference of
the right sides of (3), the term from changing \(\beta\) has valuation
\(e+2+\nu_2(d)\). The term from changing \(\alpha^{-1}\) has strictly
higher valuation, since \(\nu_2(d)\le\log_2 L+2\). These statements
are read up to the modulus M. Hence two rows agree exactly when
their low v values agree modulo \(M/G\), proving the assertion.

For points inside (2), \(d=0\) permits only the zero difference:
first \(L\mid a\) with \(|a|<L/4\), then \(M/L\mid s\) with
\(|s|<P\). At \(1\le d<L\) each s contributes at most
\(L/2+G\) incidences across all rows. Since
\(\sum_{1\le d<L}G=2L\log_2 L\), the total returned is at most
\[
 M+(2P-1)\left(L(L-1)/2+2L\log_2 L\right).
\]

## Enumerating without scanning the high words

Divide (2) by \(\alpha\) and write it as \(x=C+Dy+Ew\bmod M\).
The row is the translate by \((C,0,0)\) of the lattice with basis
\((M,0,0),(D,1,0),(E,0,1)\). Scale the three axes by \(2P,P,L/2\)
and reduce the basis. The reduced coordinate ranges are the extrema
of the dual linear forms on the translated box, rounded inward to
integers. Enumerate their Cartesian product and test the original
coordinate bounds. The enclosing product can have points even on
empty rows, so it needs its own cost bound.

Let the scaled basis be \(b_i\), with dual \(b_i^*\). The replay
verifies the squared orthogonality defect
\(\prod_i\|b_i\|^2/\det^2<8/3\) on every row. This follows for
three-dimensional LLL with parameters \(0.99,0.51\). Put
\(\rho=0.99-0.51^2\). The squared Gram–Schmidt lengths satisfy
\(s_{i+1}\ge\rho s_i\), and size reduction gives
\[
 \frac{\|b_i\|^2}{s_i}
 \le1+0.51^2\sum_{j=1}^{i-1}\rho^{-j}
 \le\rho^{1-i}.
\]
Multiplying yields the bound \(\rho^{-3}<8/3\). Each
\(\|b_i\|\|b_i^*\|\) is at most the defect.

The scaled box has diameter at most \(\sqrt{3/2}PL\). Between any
two enclosing-product points the change in coefficient i is bounded
by this diameter times \(\|b_i^*\|\). The triangle inequality gives
scaled distance below \(3\sqrt{(3/2)(8/3)}PL=6PL\). In original
coordinates this means \(|a|<3L,\ |d|<6L,\ |s|<12P\).

Use (3) again, choosing the anchor from the enclosing product.
For \(d=0\), a is one of five multiples of L and s lies in one
class modulo \(M/L>P\), giving at most 125 choices per row.
For \(0<d<6L\) every s gives at most \(6L+G\le22L\) incidences.
The total number of triples tested is at most
\[
                    125M+3168PL^2.
\]
At the chosen cut \(PL^2<M\). The calculation can stream one row
at a time, and needs only a fixed number of large coordinates in
addition to the chosen mark accumulator.

## Reduced checks

The independent sweep visits each signed u once. It lifts the
unique vertical class modulo R one bit at a time, then solves for
w modulo \(M/L\). The replay compares the complete lists before
applying the slot and outer selections. A direct triangular count
checks every final bit.

| q | Labels | b | Enclosing triples | Inside (2) | Actual slots | Through first outer bit | Exact points | Mark word |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 14 | 4 | 8 | 989 | 388 | 61 | 13 | 1 | 0x8 |
| 22 | 4 | 13 | 97,936 | 25,524 | 4,119 | 272 | 4 | 0x9 |
| 22 | 8 | 14 | 120,091 | 32,654 | 2,034 | 522 | 5 | 0x49 |
| 22 | 8 | 15 | 25,473 | 8,227 | 522 | 522 | 5 | 0x49 |

One low-priority run spent 4.26, 172.43, 307.75 and 510.65 CPU ms
respectively on the joint lift. The scalar sweep took 0.52, 289.82,
271.30 and 284.65 ms. These measure generation of the lists through
(2), excluding the subsequent comparison and final filters. They
compare two scalar algorithms on the same interval of slots. The
[vectorized scan and direct FLINT tests](grid_parallel_pelldiskmidnine.md#direct-enumeration)
address a different task at reduced size and remain substantially faster.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmidjumpzero.py
~~~
