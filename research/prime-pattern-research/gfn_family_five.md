# Five shared planes on ten or more generalized Fermat candidates

## Result · December 22, 2026

Fix at least ten [generalized Fermat candidates](gfn_family_power.md#exact-common-instructions)
with the same product S of five variable primes. The distinct
multipliers d can have arbitrary spacing on the production grid. Suppose one
anchor is a prime passing the sign and all side tests. In the common
literal-three power, **at most ten consecutive updates** can share
all five variable planes at both input and output across the group,
in a common digit orientation. This includes fresh legal re-encodings
at the joins. The ten-lane progression case uses the grid's carry
constraint. For eleven or more lanes the digit bounds alone suffice.

The earlier [six-update bound](gfn_family_triples.md) needs six matching
planes but permits independent rotations. Here the five-plane condition
means that the digits agree modulo S, after undoing the invertible
field scaling and ordering. Use one orientation throughout, so the
same modular update holds in each lane and each restored value represents
the preceding output. The proof permits different digit representatives
across lanes. It requires the same fixed set of lanes throughout a run.

The candidates here come from the arithmetic test grid. The visual
grid's thirteen ordinary primes motivated that choice of family.
The bound concerns reuse of intermediate arithmetic, with no change
to the estimated prime probability. It applies to the common power
in these groups. Any scheme that uses fewer planes, changes partners,
mixes orientations or shares instructions on different data needs
a separate analysis.

## Matching modulo S

Use the [physical notation and order restriction](gfn_family_triples.md#three-carry-equations).
Write \(J^N=-1,\ N=2^{21},\ R=\mathbb Z[J]\), with J a primitive
\(2N\)-th root. Put \(P_\ell=C_\ell^N+1,\ C_\ell=d_\ell S\)
and \(D_\ell=J-C_\ell\). The kernel of evaluation at \(C_\ell\)
modulo \(P_\ell\) is \((D_\ell)\). Use
\(458\le d_\ell\le638,\ 3\nmid C_\ell,\ 2^{158}<C_\ell<2^{159}\),
and \(S>2^{149}\) a product of five distinct odd primes.

At each transition the common bit determines \(a=1\) or 3.
Write \(X,Z\) for the anchor j's input and output, each encoding
the physical value by multiplication by \(d_j\) on evaluation.
The digit bound in each lane is \(C_\ell\).
By the shared-plane hypothesis,

\[
 X_\ell=X+S U_\ell,\quad Z_\ell=Z+S F_\ell,\qquad
 S Z_\ell-aJ X_\ell^2=D_\ell Q_\ell .
\]

All arrays are integral and \(\|U_\ell\|_\infty,\|F_\ell\|_\infty
\le1276\). Since J is a unit modulo S,
\(L_\ell=(Q_\ell-Q_j)/S\) is integral. With
\(\delta_\ell=d_\ell-d_j\), subtraction gives

\[
 \delta_\ell Q_j-2aJ U_\ell X
 =D_\ell L_\ell-S F_\ell+aJS U_\ell^2 . \tag{1}
\]

Call the inputs affine if \(U_\ell\) depends linearly on
\(\delta_\ell\), over the rational span of R. The analogous
condition on F defines affine outputs. The following two cases
each give a small fraction \(W/H\) representing the anchor
**input** modulo \(P_j\).

### Inputs are non-affine

Choose i and k for which
\(H=2aJ(\delta_i U_k-\delta_k U_i)\ne0\).
Eliminate \(Q_j\) between the two instances of (1). Then

\[
 H X=A+S B,\qquad
 A=J(\delta_k L_i-\delta_i L_k),\qquad
 B\in R,\qquad W=d_j A+JB.
\]

At the anchor, W is congruent to \(d_j H X\).
Write \(\langle |Y|\rangle\) for the mean absolute value over
all N complex embeddings. Parseval gives mean square at most
\(N\|Y\|_\infty^2\). In particular,

\[
 \frac{\langle|Q_\ell|\rangle}{S}
 \le \frac{C_\ell}{C_\ell-1}(\sqrt N+3N d_\ell)<2^{32}.
\]

Thus \(\langle|A|\rangle<360\cdot2^{33}<2^{42}\).
Also \(\|H\|_\infty\le6\cdot360\cdot1276<2^{22}\), hence
\(\langle|H|\rangle<2^{33}\). Cauchy-Schwarz gives
\(\langle|HX|\rangle/S\le N 2^{22}\cdot638<2^{53}\).
Substituting \(B=(HX-A)/S\) gives the joint bound

\[
 \langle |W|+|H|\rangle
 <638\cdot 2^{42}+2^{53}+2^{42}/S+2^{33}<2^{54}.
\]

### Both inputs and outputs are affine

Choose any peer i and write \(t=\delta_i,\ u=U_i,\ f=F_i\).
The arrays \(Y=t X_\ell+D_\ell u\) and
\(Z^*=t Z_\ell+D_\ell f\) are independent of the lane.
Therefore \(t S Z^*-aJ Y^2\) is divisible by every \(D_\ell\).
Its coefficients are bounded by
\(180 S\,2^{170}+3N 2^{340}\), since both arrays have sup
norm below \(2^{170}\). Three such ideals are pairwise comaximal
and a nonzero common multiple has sup norm above this bound by
the [product argument](gfn_family_triples.md#aligned-equations).
It follows that \(t S Z^*=aJ Y^2\). Each field of S gives a
reduced quotient ring, so \(Y=S A\) with \(A\in R\).
Use \(W=JA,\ H=t\). These satisfy the same mean bounds above.

## At most eight consecutive transitions of those two types

In both cases the small nonzero H evaluates to a unit at the
prime anchor, since a nonzero multiple of \(D_j\) has sup norm
at least \(C_j-1\). Put \(\alpha=W/H\). Its absolute logarithmic
height in bits is below 54, by integral projective coordinates
and the arithmetic-geometric mean inequality. Its residue is
the actual power \(3^t\) at the input prefix t.

For consecutive input fractions, reduction modulo \(D_j\)
annihilates \(B_0=W'H^2-aW^2H'\). A nonzero such element has
absolute norm at least \(P_j\). For each conjugate set
\(G=|W|+2^{21}|H|\), and define \(G'\) similarly. Pointwise
\(|B_0|\le 3\cdot2^{-21}G'G^2\). Both G means are below
\(2^{55}\). Hence the absolute norm is bounded by
\((3\cdot2^{144})^N<2^{146N}<P_j\). This forces
\(\alpha'=a\alpha^2\) in characteristic zero.

Nine consecutive fractions would imply
\(\beta=3^e\alpha^M\) for the last fraction, where \(M=256\)
and \(0\le e<M\). Set \(y=\alpha\) or \(3\alpha\) so that
\(\beta=3^b y^M\), \(|b|\le M/2\).

The order of 3 modulo \(2N=2^{22}\) is \(N/2\). In this
cyclotomic field there are two unramified places over 3,
each with weight one half. At either place a nonzero normalized
valuation of y would contribute at least
\(M\log_2(3)/4>54\) to the height of \(\beta\) or its inverse.
Thus y is a unit at both places. Inverting y and \(\beta\)
together if necessary gives a nonnegative exponent b.
The positive logarithms at infinity can then only increase
relative to \(y^M\), and those at finite places are unchanged.
Consequently \(M h(y)\le h(\beta)<54\).

Every nonzero element y of a power-of-two cyclotomic field
which is not a root of unity has \(h(y)\ge1/4\) bit. To see this,
let \(\tau(J)=-J\) in a field of degree at least two. At the
unique place above two use the normalization \(|2|_2=1/2\).
For a local integer y, both \(y-\tau y\) and \(y+\tau y\)
belong to \(2\mathbb Z_2[J]\) by the integral power basis.
For \(|y|_2>1\) apply this to the inverse. In either case

\[
 |y^2-(\tau y)^2|_2\le
 \tfrac14\max(1,|y|_2)^2\max(1,|\tau y|_2)^2.
\]

At other finite places use the same inequality with constant one,
and at infinity use two. For a nonzero difference the product
formula gives \(0\le4h(y)-2+1\), using height invariance under
\(\tau\). If the difference vanishes, either y or \(y/J\) belongs
to \(\mathbb Q(J^2)\) with unchanged height and torsion status.
Descend until this inequality applies or reach a rational number,
where the height of a nonzero nontorsion element is at least one bit.

Since \(256/4>54\), y must be a root of unity. The roots of unity here
are the powers of J. Evaluation would identify \(3^t\) or
\(3^{t+1}\) with a radix rotation, excluded by the
[order bound](gfn_family_power.md#how-much-can-a-branching-exponent-plan-save)
since each input prefix has \(1\le t<t+1\le T\le E_j\).

## The exceptional transition on arbitrary sites

Take \(h=\gcd_\ell(d_\ell-d_{\min})\), so that \(h\ge2\).
Write \(d_\ell=d_{\min}+hn_\ell\). The distinct sites are integers
between 0 and 90 with gcd one. View U, F, Q and L as functions of n with
values in R. If the input U is a polynomial of degree at
most \(k\in\{1,2,4\}\), then L has degree at most k too.
Indeed (1) gives

\[
 J L(n)\equiv\delta(n) Q_j-2aJ U(n)X\pmod S.
\]

On any \(k+2\) sites take the signed row minors of the matrix
with columns \(1,n,\ldots,n^k\). Their linear combination
annihilates U and \(\delta\) exactly, even for rational polynomial
coefficients. It therefore annihilates L modulo S. Each Vandermonde
minor has absolute value at most \(90^{k(k+1)/2}\). By Fourier
inversion \(\|Q_\ell\|_\infty\le\langle|Q_\ell|\rangle\), so
\(\|L_\ell\|_\infty<2^{33}\). The combination has coefficient
bound \(6\cdot90^{10}2^{33}<2^{149}<S\). Thus it vanishes
over the integers. Fixing any \(k+1\) sites and varying the last
proves that the same degree-k interpolant works on all sites.

From (1),

\[
 F(n)=aJ U(n)^2-d(n)L(n)
   +\frac{J L(n)-\delta(n)Q_j+2aJ U(n)X}{S}.
\]

An affine input with non-affine output therefore gives a
quadratic. Its leading coefficient is integral, since the
slopes u and p of U and L are integral by Bézout's identity on
the normalized site differences, and the
coefficient equals \(aJ u^2-hp\). If k is two or four and
the degree is exactly k, only the first term contributes to
degree \(2k\). Its leading coefficient is nonzero since R
is a domain.

These degrees and leading coefficients persist across a legal
redraw. The next input differs from the previous output in
lane \(\ell\) by \(D_\ell R_\ell\), with
\(\|R_\ell\|_\infty\le2C_\ell/(C_\ell-1)<3\).
The shared-plane condition gives \(J(R_\ell-R_j)=0\bmod S\),
hence all \(R_\ell=R_j\). The resulting change to the relative
array is just \(-\delta_\ell R_j\).

## Interpolation limits

Two more shared transitions after an affine-to-quadratic
transition would give degree eight with a nonzero integral
leading coefficient in R. For any nine sites I, interpolation
of \(Z(n)/S=Z/S+F(n)\) bounds every digit of that leading
coefficient in absolute value by

\[
 \sum_{n\in I} d(n)w_n,\qquad
 w_n=\frac{1}{\prod_{m\in I,\ m\ne n}|n-m|}.
\]

**Eleven or more sites.** In any ordered eleven choose the ordinal
positions \(0,\pm2,\pm3,\pm4,\pm5\) relative to the middle.
All distances are at least the corresponding ordinal distances,
so the bound is at most \(638\cdot17/30240<1\).

**Ten sites with a gap.** Keep one gap of size at least two.
Shrink it to two and all other gaps to one. This can only increase
the weights for any nine chosen indices. For the nine possible
positions of the gap, minimizing \(\sum w_n\) over the ten possible
omissions gives a worst minimum of \(1/756\). The exact bound is
at most \(638/756=319/378<1\).

**Ten equally spaced sites.** Here \(n=0,\ldots,9\) and \(6\mid h\)
because even d must avoid zero modulo three. Omitting site five gives
\(\sum w_n=1/576\) and \(\sum n w_n=4/576\), so the bound is
\(d(4)/576\). Use the [grid constraints](gfn_discovery_parity_grid.py)
\(\mathrm{LOW}\le d_{\min}S\) and
\(5450 d_{\max}^2 S\le T_{\rm fixed}\), where the latter product
uses the six fixed primes. Since \(T_{\rm fixed}<664\cdot5450\cdot
\mathrm{LOW}\), writing \(b=d_{\max}\) gives
\(b^2<664d_{\min}\le664(b-54)\). This fails at 606 and
\(b^2-664(b-54)\) is increasing thereafter. Hence \(b\le604\),
\(d(4)\le574\), and \(d(4)/576\le287/288<1\).

All three bounds exclude a nonzero integral lead. In a run of
length L every transition except possibly the final two must
give a small input fraction. Thus **\(L-2\le8\)**. In any eleven
consecutive transitions at least one of the five planes separates
somewhere in the fixed group. The argument assigns no elapsed cost
to that separation.

### Stronger limits on the original thirteen-site line

For the equally spaced thirteen lanes recenter at \(d_*\le602\).
Take \(I=\{0,\pm2,\pm4,\pm5,\pm6\}\). The bound becomes

\[
 \sum_{n\in I}\frac{d_*+hn}{\prod_{m\in I,\ m\ne n}|n-m|}
 =d_*\frac{191}{1,900,800}\le\frac{57,491}{950,400}<1/16 .
\]

Even a half-integral quadratic lead would have sufficed. If the split
multiplier is 3 then the quadratic lead lies in \(3R\). The
next quartic lead would be in \(9R\), already impossible by
the nodes \(0,\pm4,\pm6\) with bound \(602/160<9\).

### An actual split in the digit model

On the [physical progression](gfn_family_power.py) \(d=502+6n\)
put \(X_n=-1+3SnJ^{-1}\) and \(Z_n=502+9Sn^2 J^{-1}\).
All digit caps hold and \(S Z_n-J X_n^2=-D_n\). Both ends
share the five variable planes. A further aligned shared step
would need a quartic leading coefficient of magnitude 81,
violating the bound above. The example tests the carry equations.
Reachability from the initial witness remains open.

## Why the affine input case needs separate treatment

A three-member example on the physical S rules out extending
the 54-bit input height bound to arbitrary affine inputs.
Use \(d=466\), peers 472 and 478,
\(A=958922753\cdot976224257\), \(B=S/A\),
\(k=146833307264495851=2B^{-1}\bmod A\) and \(r=Bk-1\).
Then \(r^2=1\bmod S\) and \(0<2r<S\). Put

\[
 X_\ell=r+S d J^{-1},\qquad
 Z_\ell=J(r^2-1)/S + 2d(r+1)+S(d_\ell-d)^2 J^{-1}.
\]

These obey the digit caps and the shared-plane equations with
\(a=1\). The anchor input is represented by \(kJ/A\), of
height \(\log_2 A>59\) since k and A are coprime. A second
representative \(\gamma\) of height at most 54 would make
\(kJ-A\gamma\) vanish modulo \(D_j\). For any such nonzero
difference, the norm of its numerator ideal is at least \(P_j\),
whereas its height is bounded by \(61+h(\gamma)<158\).
This is impossible. Here evaluation of a fraction requires
integrality locally at all primes over the modulus.

The [two exact certificates](gfn_family_five.py) likewise exclude
an output representative of height at most 64. The output reduces
to \(k^2J^2/A^2\). For two triples \((u,v,q)\) in the script,
\(H=uJ+v\) and \(W=J^2(k^2H-qD_j)/A^2\) are integral with
coefficient sums below \(2^{93}\) in absolute norm (sum of
absolute coefficients). For a purported lift \(\gamma\),
\(W-\gamma H\) must vanish modulo \(D_j\). Its height is
strictly below \(94+h(\gamma)\le158\), forcing exact equality.
But the two fractions differ since \(q_1u_2\ne q_2u_1\).
These are examples of legal transitions in isolation.

## Which groups can actually be scheduled?

The [nominal policy](gfn_discovery_fingerprint_price.py) uses
1,582,313 jobs. It explicitly replaces the last calculated cutoff
with the previously sampled rank 3,418,894. Rebuilding the
42-bit inventory at this rank gives 812,599 distinct products S.
Combinatorial ranks and direct integer products give the same
frequency distribution. Exactly 51,166 products have at least
ten eligible jobs, covering 607,110 positions and 47,046 distinct
multiplier sets. Of their 79,988,344 ten-member subsets, only
475 are arithmetic progressions, spanning 347 products. The
ten-transition limit covers all these subsets conditional on
the passing anchor and shared-plane hypotheses.

For capacities \(k_i\) define
\(A_r=\sum_i\min(k_i,r)\). The replay gives
\(A_1=812599,\ A_2=1481130,\ A_3=2011817,\ A_9=3272278\).
Thus a full list of J jobs can avoid every group of ten in the
capacity model. Even granting all 607,110 positions in the large
families covers at most 38.37% of the jobs. Later screening and
admission deadlines would impose additional constraints.

For any full list with occupancies \(m_i\le k_i\), the count of
disjoint groups of size r in individual families satisfies

\[
 \sum_i\left\lfloor\frac{m_i}{r}\right\rfloor
 \ \ge\ \left\lceil\frac{J-A_{r-1}}r\right\rceil .
\]

Indeed the remainder is at most \(\min(k_i,r-1)\). This guarantees
384,857 disjoint pairs or, separately, 33,728 disjoint triples.
For a mixture of pairs and triples, place at most one job in
each family first. The \(J-A_1=769714\) additional jobs must
use at least 78,403 families, even filling the largest \(k_i-1\)
first. Those families each contribute the initial job as well.
Every integer occupancy from two up is a sum of twos and threes.
Thus at least **848,117 jobs** can be grouped in pairs and triples,
before requiring simultaneous dispatch.

Using the [private power allowance](gfn_family_power.md#required-arithmetic-improvement)
and the [current bill](gfn_discovery_fingerprint.md), charge
3,488,576 extra products per participating job at twice the mixed
step time. Keep the other costs fixed. For a 1% total saving,
the required fractional reduction on the first 312,013,152
common steps is \((954.11991247+2B)/A\), with A and B in T4-years.

| Grouping considered separately | Jobs | Common exposure A | Private cost B at unit price | Required common discount |
| --- | ---: | ---: | ---: | ---: |
| Pairs | 769,714 | 40,990.199768 | 458.305768 | 4.563851% |
| Triples | 101,184 | 5,388.433072 | 60.247327 | 19.942988% |
| Pairs and triples | 848,117 | 45,165.457893 | 504.988753 | 4.348672% |

These are sensitivities assuming the stated participation, the
same per-job discount and zero added overhead. The small change
from adding triples favors timing pairs with independent data
first. In particular even the ten-step bound gives no time credit
for an array that has to be computed separately.

## Replays

Run `python -B gfn_family_five.py` and
`python -B gfn_family_line_bound.py` in the pinned offline environment.
The small controls use \(N=2,S=5,d=(2,4,8)\). They enumerate
every aligned triple matching modulo S at both ends with nonzero
anchor evaluation. Cases with vanishing denominator at the toy
modulus are retained. Their presence tests the need for the
large-radix size argument.

| Multiplier | Non-affine inputs | Three different inputs among those | Vanishing H among those non-affine | Affine inputs | Distinct affine arrays |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,053,232 | 1,024,936 | 8,052 | 2,532 | 2,424 |
| 3 | 980,204 | 958,040 | 7,704 | 1,612 | 1,540 |

The [interpolation check](gfn_family_line_bound.py) compares
all 715 nine-site subsets and 1,287 five-site subsets, all 50
admissible progressions in the multiplier interval before the
product filter, and exact residuals for the physical quadratic
example. It also checks signed minors for each degree, 90
gap and omission choices, and the 32 ten-site progressions
meeting the combined endpoint constraint. The price-prefix
census compares direct progression containment against bit shifts.
Final checks including the census took 14.39 and 10.82 M4 CPU
seconds, peak 518,012,928 bytes on one low-priority thread.
The replays used the published shallow mask and zero GPU time.
The first constant check used an
incorrect order N for 3. The corrected order \(N/2=1,048,576\)
was checked by modular powering before the complete replays.
