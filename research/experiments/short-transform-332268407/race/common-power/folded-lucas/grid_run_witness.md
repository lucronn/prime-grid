# Can neighboring grid entries describe a high-order point?

For any prime among the 33,824 [square-class candidates](grid_fold_curve.md),
consider a doubling path on that curve ending at \(R=(0,0)\). Allow a
different polynomial description at every step and any starting point.
With degree at most 3,500 and 512-bit coefficient components, **at least
one state in every 14,072 consecutive states escapes all such descriptions**.
With degree one the corresponding window is 52 states. These bounds leave
open a method that jumps directly to an isolated modular witness.

## Adjacent entries

In the [32 layers](grid_divisor_runs.md) write
\(n_{A,t}=1+4^tY/A\), where \(A=6j+5<2^{26}\) and \(0\le t<32\).
At any prime \(p=n_{A,t}>2^{332192815}\),
\[
 n_{A',t'}\equiv 1-4^{t'-t}A/A'\pmod p .
\]
The numerator and denominator after clearing powers of four are below
\(2^{89}\) in magnitude. The next and previous layers at the same label
give \(-3\) and \(3/4\). On an adjacent run \(A'=4A-3q\), the next residue
is \(-3q/A'\). Thus a neighboring value itself gives a small linear
relation. Combinations are covered whenever their resulting relations
fit the bounds below.

Take \(A=5r^2\), \(F=\mathbf Q(w)\), \(w=\sqrt5\), \(B=18-8w\). Use
\[
 E:y^2=x(x^2+12x+B),\qquad
 x(2P)=G(x)/J(x),\quad G=(x^2-B)^2,\quad J=4x(x^2+12x+B).
\]
Choose either embedding of \(w\) modulo \(p\), possible since
\(p=1+10S^2\). The argument applies to abscissas over the algebraic
closure of the residue field. All states up to the endpoint \(R\) are
finite.

## Exact preimage degree

For every \(s\ge1\), the abscissa of **any** characteristic-zero solution
of \([2^s]P=R\) has degree \(2^{2s-1}\) over \(F\). This is
\(2^{95484327}\) at the [shorter certificate depth](grid_layers_norm.md)
and \(2^{186964199}\) at depth 93,482,100.

The [curve parameters](grid_fold_curve.md) give the maximal CM order
\(\mathcal O=\mathbf Z[\omega]\), \(\omega=\sqrt{-10}\), and the horizontal
2-isogeny through \(R\). All CM maps are defined over \(K=F(\omega)\).
For \(\mathfrak l=(2,\omega)\), \(\mathfrak l^2=(2)\) and
\(E[\mathfrak l]=\{O,R\}\). The rank-one CM torsion module at 2
(equivalently the complex lattice viewed locally at \(\mathfrak l\))
gives \(P\) annihilator \(\mathfrak l^{2s+1}\). The \(4^s\) preimages
give \(2^{2s-1}\) abscissas by pairing signs.

The prime 11 splits completely in \(K\). At each prime above 11 the
curve has ordinary good reduction. Frobenius commutes with the CM
order and has norm 11, so acts on 2-power torsion as
\(\pm(1+\omega)\) or \(\pm(1-\omega)\). Conjugation over \(F\) exchanges
the two orientations. Their signs disappear on abscissas.

The generated subgroup modulo signs contains \(a=-11\) and
\(b=-(1+\omega)^2=9-2\omega\). With \(v=v_{\mathfrak l}\) and \(v(2)=2\),
\[
 v(a^i-1)=4+2v_2(i),\qquad v(b^j-1)=3+2v_2(j)
\]
for nonzero integers \(i,j\), by successive squaring. These valuations
have different parity so cancellation is impossible. Both units are
1 modulo \(\mathfrak l^3\), excluding a product congruent to \(-1\)
modulo \(\mathfrak l^{2s+1}\). Each has order \(2^{s-1}\) there and
together they give \(4^{s-1}\) classes. Both choices of sign for
\(1+\omega\) differ from 1 by valuation one, giving a second coset.
This fills the whole set of abscissas already over \(K\), proving the
degree claim over \(F\).

## Lifting a block of modular descriptions

A description is a nonzero polynomial in \(\mathbf Z[w][X]\) of degree
at most \(D\) vanishing at the observed abscissa modulo the chosen prime
of \(F\). Each coefficient \(a+bw\) has \(|a|,|b|<2^{512}\).
Set \(h=512+\lceil\log_2(D+1)\rceil+2\). Use \(D=3500\) or \(D=1\).
The coefficient sum in absolute values at either embedding is below
\(2^h\). A nonzero coefficient has absolute norm smaller than \(p\).

Since \(F\) has class number one by the Minkowski bound \(\sqrt5/2<2\),
factor over its integers and take an irreducible factor \(g\) vanishing
at the given residue. The product of its two Mahler measures satisfies
\(\prod_\sigma M(g^\sigma)\le 2^{2h}\) by multiplicativity and integrality
of every factor's leading coefficient. Thus the leading coefficient
is a unit at the selected prime. All roots are integral there and at
least one reduces to the desired value. Every root has absolute
logarithmic Weil height in bits at most \(h\), by the Mahler formula.

For consecutive factors \(g_0,g_1\) of degrees \(d,e\), the resultant
of \(g_0\) and \(J^e g_1(G/J)\) vanishes modulo the selected prime.
At any complex root \(\alpha\) of the first factor,
\(\max(|G|,|J|)\le2^{11}\max(1,|\alpha|)^4\) in either embedding.
The coefficient sum of \(g_1^\sigma\) is at most \(2^e M(g_1^\sigma)\).
The resultant product formula over the \(d\) roots therefore bounds
its absolute norm by
\[
 2^{24de}\Big(\prod_\sigma M(g_0^\sigma)\Big)^{4e}
 \Big(\prod_\sigma M(g_1^\sigma)\Big)^d
 \le 2^{24D^2+10Dh}\le2^{312410000}<p.
\]
The resultant must be zero. Irreducibility then maps every root of the
first polynomial to a root of the second, since \(G,J\) have no common
root. The entire block lifts to a characteristic-zero orbit. Choosing
\(X\) at \(R\) proves the last seven doublings already force some
description outside the larger bounds, since \(2^{13}>3500\).

## A bound for any interior block

Suppose a block begins \(s\ge7\) doublings before \(R\). Lift its first
abscissa to a matching root and choose a point \(P\) above that root.
If \(P\) is torsion, strip its \(p\)-component by multiplying by an odd
power of \(p\) sufficient to kill that component. Its remaining order is
\(2^{s+1}\) by injectivity of reduction on prime-to-\(p\) torsion.
After \(s\) doublings its reduction equals \(R\), so the lifted endpoint
is \(R\) by the same injectivity. Integer multiplication acts rationally
on the abscissa over \(F\). This contradicts the preimage degree since
\([F(x(P)):F]\le D\). Thus \(P\) has infinite order.

Write \(h_x\) for the absolute logarithmic height in bits of the
projective abscissa. Homogenize \(G,J\) to degree four. Their resultant
is \(4^4 B^4(4B-144)^2\) up to sign, of absolute norm \(2^{36}\).
At every archimedean embedding each cofactor of the Sylvester matrix
has absolute value at most \(7!\,2^{77}<2^{90}\). For inputs of maximum
norm one, the adjugate applied to the eight cubic monomial multiples
of the forms recovers the resultant times each degree-seven monomial.
Thus the output maximum is at least the local absolute value of the
resultant divided by \(2^{93}\). At finite places integrality gives the
same inequality with divisor one. The product formula gives
\[
 4h_x(P)-93\le h_x(2P)\le4h_x(P)+11,\qquad
 h_x(P)-31\le H(P)=\lim_j4^{-j}h_x(2^jP)\le h_x(P)+4 .
\]
The degree-\(m^2\) multiplication maps imply \(H(mP)=m^2H(P)\).

At each place over 3 in \(F(x(P))\) the residue field has size \(9^{f_v}\),
since 3 is inert in \(F\), and \(\sum_v f_v\le D\).
The curve has good reduction. The reduction of \(P\) is rational over
the residue field on the curve or a quadratic twist, because its
abscissa is rational there. Its order divides the corresponding group
order, at most \((3^{f_v}+1)^2\le16^{f_v}\). Multiplying the applicable
orders over all these places gives \(m\le2^{4D}\) sending \(P\) into the
formal group everywhere over 3. The two possible signs of the ordinate
give equal orders.

After adjoining the ordinate the absolute ramification index at 3 is
at most \(2D\). With \(v(3)=1\), the formal parameter of \(mP\) has
valuation at least \(1/(2D)\). The integral series \([3]z=3z+O(z^2)\)
raises the valuation from \(v\) to at least \(\min(1+v,2v)\).
After \(c=\lceil\log_2(2D)\rceil+20\) triplings it is at least 21.
The abscissa has a double pole there. Hence \(h_x(3^c mP)\ge42\log_2 3>63\),
giving \(H(P)>2^{-8D-4c}\).

For \(\ell=4D+2c+5\), \(H(2^\ell P)>2^{10}>h+4\), contradicting the
height bound on the last root of a described block. Disjoint windows
give these minimum counts of states outside the bounds.

| Degree | Window in states | 47,742,164 doublings | 93,482,100 doublings |
|---:|---:|---:|---:|
| 3,500 | 14,072 | 3,392 | 6,643 |
| 1 | 52 | 918,118 | 1,797,732 |

## Scaled checks

The [replay](grid_run_witness.py) obtained trace 2 at both reductions
over 11 and enumerated orbit sizes 2, 8, 32, 128, 512, 2,048, 8,192,
32,768 at depths one through eight. All 640 nonzero abscissas modulo
641 gave exactly 2, 8, 32 preimages at depths one through three in
each orientation. On 256 scaled candidates across 32 layers, nine
primes gave 2,295 successful neighboring-label congruences. The checks
took 0.13 seconds elapsed and 40,402,944 bytes peak resident memory.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_run_witness.py
~~~
