# A short linear test for a whole family of vertical words

## Protocol · December 20, 2026

On the [high wheel](prime_norm_window_wheel_highfilter.md) take
\(v=110730941,\ V=2^v,\ R=2^b,\ U=V/R\), 13 panels and 483,584
ranks as in the [coarse basis](prime_norm_window_wheel_coarsebasis.md).
Try to remove the remaining \(R\) sibling tests per low word.
Retain the entire actual draw, high affine inputs, wheel and
proof schedule. No re-ranking or candidate labels.

* Solve the conic at \(U^2\) for every panel using one common
  reduced basis per low vertical class. In determinant coordinates
  split each offset at \(g=\gcd(U,M/U)\). Predict one shared
  integer quadratic modulo \(g^2\) after division, from which
  the exact residual modulo \(R^2 2^p\) can be computed using
  only \(2\log_2(U/g)+2b+p\) bits per panel. Check both sides
  of \(U^2=M\), signed centers and wrapped panel offsets.
* Lift the two spatial variables, their squares and product to
  independent coordinates as in the [earlier five-coordinate
  calculation](prime_norm_window_blocks.md). Add rank and the
  cropped remainder as two more unknowns. Test a pair of linear
  congruences on these seven variables, retaining the entire
  modulus before clearing the crop denominator. Check for false
  affine lifts, including deletion of the low congruence.
  Require exact agreement after nonlinear and final equality
  tests. Use a fixed-dimensional feasibility search in the work
  bound. Explicit miniature enumeration may check its output.
* Predict an expected count below \(U2^{-101}\) for the full
  relaxed lists at \(p=10b+136\), without assuming independence
  across the panels. Charge an abort at probability \(2^{-32}\)
  and every setup, feasibility call, branching node, short
  coefficient and long check, including all exceptional slopes.
  When the shortest vector is below \(W/R^2,\ W=128T/V\), try
  a single full integer quadratic per rank with the actual
  unranking cost included. Price \(b=8,32,64,128,512,960\)
  and the largest allowed by the direct bits. Reject a claim
  of physical savings from operation-count ratios alone.
* Use exhaustive signed lifts and independent positive-square
  checks on miniature \(V=128,512\), \(R=2,4\), lift widths 8
  and 16, two or three ranks, both direct and cropped bits,
  repeated panel words and negative coordinates. Test finite
  marginal laws of the coarse carry and crop separately.
  Exercise a skew exceptional lattice and an ordinary thin case.
  Demand failures for the wrong sign, missing mixed term,
  incorrect offset and admitting modular aliases. Use less than
  one CPU second on a single low-priority local M4 thread.
  No GPU, cloud, fitting or production labels.

### Scaled controls before replay

Choose \((V,R,W,V^2/M)=(128,2,8,16),(512,4,16,16)\)
and \((512,2,8,2)\) to include both an ordinary thin case
and a genuinely exceptional slope. Use a tiny wheel at five
with three suffix bits, one or two direct bits and stride
\(V^2 2^{3+p}\). Test the full ordinary signed box by its
coarse lifting coordinates and exhaustive relaxed monomials
on smaller subboxes. Include the original 62,327,716 direct
bits and, as a sensitivity only, 110,729,060 available bits.

### Extra controls after the first replay

The first three grids matched 32 true sites but all four
exceptional words had no hits. Plant a true point on a zero
slope, compare the full univariate root set with a direct
integer search and require an in-box hit. Exhaust every
expanded monomial over several complete ordinary boxes with
both caps between one and two at \(V=512,R=2,W=8\), and
compare all surviving dependent tuples to literal spatial
enumeration. Check the neighboring cutoff in each bit budget.

## Result

One bounded integer feasibility query per panel and coarse word
can replace a scan over **all \(R\) sibling words**. The query
uses seven coordinates, plus two integer quotients if the solver
requires inequalities only. The work is polynomial in the short
bit lengths per query and per reported tuple. This uses the
five spatial variables of the [earlier lift](prime_norm_window_blocks.md)
and includes the unknown rank and the discarded seed bits in the
same linear system.

At \(R=2^{64}\) the coefficient preparation uses 4,486-bit
residues, the direct comparison uses 776 bits, and the number
of initial panel queries falls by \(2^{64}\) at the same coarse
setup count. The largest certified setting on the original
wheel has \(2^{104498183}\) coarse setups. A feasibility query
is more involved than a sibling test. The reductions compare
counts and provide no measured saving in discovery time.

### Shared family and lift box

Keep the [high-wheel draw](prime_norm_window_wheel_highfilter.md)
at \(v=110730941,\ V=2^v,\ r=166096404,\ T=2^r\),
\(W=128T/V,\ W^2=V/2,\ L=T^2/64\). Write
\[
 B=2^{110730963},\quad M=B2^{110729000},\quad
 F_0=(T^2+12B-16)/72,\quad F_*=F_0+Bv_0,\quad F_c=F_*+Mc.
\]
Here \(v_0\) is uniform on the indicated 110,729,000 shared
bits, and \(c\) is uniform on the next 1,919 bits per panel.
Thus \(F_c\) is marginally uniform on the progression from
\(F_0\) of step \(B\) and length \(V^2/B\). Use \(G=13\)
panels and \(H=483584\) ranks. The exact sites satisfy
\[
 F(n,z)=2n^2+n+9z^2-2z=F_c+iL+V^2t_i,\quad 0\le i<H .
\]
The associated positive norm is \(17+72F=|12n+3|^2+
2|18z-2|^2\). Each positive representation occurs once,
as in the [block calculation](prime_norm_window_wheel_skipblocks.md).
The original box is \([-64T,64T)\times[-32T,32T)\).

Take \(R=2^b,\ U=V/R,\ B\mid U^2\), with \(b\) in the
range below. For \(0\le z_0<U\) solve \(F(n_0,z_0)=F_*\bmod U\)
for the unique \(0\le n_0<U\). The horizontal difference
quotient is odd, and \(U\mid B\). Set \(d=(4n_0+1)^{-1}\bmod U\),
\(\lambda=(2-18z_0)d\bmod U\),
\(a=d(F_*-F(n_0,z_0))/U\bmod U\). A lift
\((n,z)=(n_0,z_0)+U(u,w)\) passes modulo \(U^2\) precisely when
\[
                  u=\lambda w+a+(M/U)dc\bmod U .
\]
Gauss reduce the common homogeneous basis to \(b_1=(p_1,q_1)\),
\(b_2=(p_2,q_2)\) with determinant \(U\), increasing lengths
\(\ell_1,\ell_2\) and sine at least \(\sqrt3/2\). In determinant
coordinates take \(A_c,C_c\) to be the centered residues
of \(q_2(a+(M/U)dc),-q_1(a+(M/U)dc)\bmod U\). Every solution
of the lower congruence occurs exactly once in
\[
 P_c=(n_0,z_0)+A_c b_1+C_c b_2,\qquad
 (n,z)=P_c+U(X b_1+Y b_2).                                \tag{1}
\]

The distance from \((n_0,z_0)\) to any site in the box is
less than \(72T\) at the physical parameters. Projection
perpendicular to the other basis vector gives
\(|X+A_c/U|\le 2(72T)/(\sqrt3 U\ell_1)\) and the analogous
second bound. For \(X\ne0\), \(|X|\le2|X+A_c/U|\).
Consequently it suffices to impose
\[
 |X|\le H_1,\quad |Y|\le H_2,\qquad
 H_j=\lfloor2RW/\ell_j\rfloor,\qquad H_1H_2\le 2R^3.
\]
Here \(\ell_1\ell_2\ge U\). The scaled replay also has
\(\|(n,z)-(n_0,z_0)\|<(\sqrt3/2)URW\), sufficient for
these same caps.

If \(\ell_1<W/R^2\), then \(\ell_2>2RW\) and \(H_2=0\).
On this exception use the full high-wheel map for every panel
and rank and solve the one remaining integer quadratic from
(1) by its discriminant, checking integral roots, box and
exact energy. The quadratic coefficient is positive. Charge
unranking even for misses. The [short-vector count](prime_norm_window_wheel_skipblocks.md)
applies at \(U\) since \(U\mid B\) and the slopes still cover
every even residue twice. There are at most
\[
             6W^2/R^4=3U/R^3
\]
exceptional classes. On every ordinary class \(H_1\le2R^3\),
including the ordinary thin cases \(H_2=0\).

### Short coefficients for every panel

Let \(g=\gcd(U,M/U),\ D_0=U/g,\ J_0=M/(Ug)\). Use
\(A_0=[q_2a]_g,\ C_0=[-q_1a]_g\) and
\(P_\star=(n_0,z_0)+A_0b_1+C_0b_2\). Write
\(A_c=A_0+g x_c,\ C_c=C_0+g y_c\).
For \(D_0>1\), take the centered residues modulo \(D_0\) of
\[
 \left\lfloor q_2a/g\right\rfloor+q_2dJ_0c,\qquad
 \left\lfloor -q_1a/g\right\rfloor-q_1dJ_0c .
\]
For \(D_0=1\) use zero or minus one to center each of
\(A_0,C_0\) at modulus \(U=g\). All large coefficient
reductions in these formulas are shared.

Compile the common quadratic
\[
 \Phi(x,y)=\frac{F(P_\star+g(xb_1+yb_2))-F_*}{g^2}.
\]
It has integer coefficients. Indeed \(P_c\) satisfies the
conic modulo \(U^2\) and \(\nabla F(P_c)\cdot b_j=0\bmod U\)
by (1). Shift back by \(g(x_cb_1+y_cb_2)\) and use \(g^2\mid M\).
This proves the constant divisibility and the two required
gradient divisibilities even if \(P_\star\) itself is not in
the \(U^2\) class.

The panel-specific residual is
\[
 Q(X,Y)=
 \frac{\Phi(x_c+D_0 X,y_c+D_0 Y)-cM/g^2}{D_0^2}
 =\frac{F(P_c+U(Xb_1+Yb_2))-F_c}{U^2}.                   \tag{2}
\]
The constant and both first derivatives at \(P_c\) give
coefficientwise divisibility here too. For the \(p\)-bit test
below, store the six coefficients of \(\Phi\) only modulo
\(D_0^2R^2 2^p\). Expand on the small words, divide by \(D_0^2\)
and retain \(Q\bmod R^2 2^p\). Thus the coefficient ring uses
\[
                 2\max(0,1919-2b)+2b+p
\]
bits. The initial long coordinate multiplications, exact
divisions and basis setup are still charged once per low word.

### One integer system instead of the sibling loop

The high-wheel word has \(n_f=110730916\) bits. The first
\(n_f-48403200=62327716\) are taken directly from the affine
seed, after dropping \(k=18\) bits. For \(p\) within that
budget write
\[
 t_i=\left\lfloor (A+iD')/2^k\right\rfloor\bmod 2^p
                         \quad\text{in the low \(p\) bits}.
\]
Here \(A,D'\) are the independent high-wheel seeds, with
only the first \(p+k\) bits needed. Since \(L/V^2=2^{n_f+4}\),
the rank term \(iL\) vanishes in this test.

Replace \(X^2,XY,Y^2\) in (2) by independent integers
\(S_1,S_{12},S_2\) with respective absolute bounds
\(H_1^2,H_1H_2,H_2^2\), obtaining an affine \(\widetilde Q\).
Add \(0\le i<H,\ 0\le e<2^k\). Require **both**
\[
 \begin{aligned}
   \widetilde Q&=0\bmod R^2,\\
   2^k\widetilde Q-R^2(A+iD'-e)&=0\bmod R^2 2^{p+k}.
 \end{aligned}                                            \tag{3}
\]
The first condition permits division by \(R^2\). The second
then fixes \(e=[A+iD']_{2^k}\) and
\(\widetilde Q/R^2=t_i\bmod2^p\). Clearing the crop denominator
alone loses the first condition. Every genuine site occurs in
this list. For each output retest all three monomials, the
actual signed box, and the complete high-wheel construction
and rank equation before toggling the output word. A genuine
pair has only one lift and one cropped remainder at that rank.

Use one integer quotient per congruence for a bounded system in
at most nine integer variables. The quotients have polynomial
bit length by the variable and coefficient bounds. The
fixed-dimensional integer-programming theorem of Lenstra
gives a polynomial bit bound on each feasibility decision.
Bisect an unfixed one of the seven original variables only
at feasible nodes. If a query has \(Z\) outputs the number
of decisions is at most \(1+2d_{\rm tree}Z\), where
\(d_{\rm tree}\) is the sum of ceiling binary logarithms of
the seven interval lengths, \(O(b+19)\). Each feasible
nonleaf is an ancestor of at least one output. In particular
no initial loop over the ranks, remainders or sibling digits
is needed in an ordinary block. This is an existence and
complexity bound. The replay uses finite boxes, not a timed
implementation of the nine-variable solver.

### Probability of a nonempty relaxation

When \(H_2\ge1\), the number of spatial tuples prior to
the test is at most
\[
  3^5(H_1H_2)^4\le 3888R^{12}<2^{12}R^{12}.
\]
When \(H_2=0\) the count is at most
\(9\max(1,H_1)^3\le72R^9\).

For one panel condition only on \(F_c\bmod U^2\), not its
whole prefix through \(V^2\). This fixes \(P_c\), the basis,
the variable ranges and all nonconstant coefficients of (2).
It also fixes the deterministic choice of centered representatives.
Since \(B\mid U^2\mid V^2\), the next \(2b\) bits of the
marginal progression are uniform. Its upper quotient ranges
over \(R^2\) consecutive values, including any initial carry.
For a fixed relaxed tuple the first condition therefore has
probability \(1/R^2\). Given that condition and \(D'\),
the second fixes the low \(p+k\) bits of the independent
seed \(A\). Its probability is \(2^{-p-k}\). Counting all
remainders cancels \(2^{-k}\).

For \(G H<2^{23}\) the expected number \(Z_{\rm all}\) across
all ordinary blocks, panels and ranks satisfies
\[
 E Z_{\rm all}< U 2^{35+10b-p}.
\]
At \(p=10b+136\) this is below \(U2^{-101}\). Abort if
the count exceeds \(U2^{-69}\), at loss below \(2^{-32}\)
by Markov. No independence over sibling words, ranks or
panels is needed. The conditioning argument uses the
original marginal digit law and independent affine seeds.
Any changed rejection or selection law must preserve those
properties or pay separately for the change.

### Cost and limits

| \(b\) | \(\log_2 U\) | \(p\) | Coefficient bits |
|---:|---:|---:|---:|
| 8 | 110730933 | 216 | 4038 |
| 32 | 110730909 | 456 | 4230 |
| 64 | 110730877 | 776 | 4486 |
| 128 | 110730813 | 1416 | 4998 |
| 512 | 110730429 | 5256 | 8070 |
| 960 | 110729981 | 9736 | 11656 |
| 6232758 | 104498183 | 62327716 | 74793232 |
| 11072892 | 99658049 | 110729056 | 132874840 |

The penultimate row exhausts the original direct bits. The
last row uses the [short rejection suffix](prime_norm_window_wheel_smallsuffix.md)
with 110,729,060 direct bits. The direct-word seed stays
independent of the low class in that draw. Rejection applies
only to the suffix. Charge the extra trial lists, any
exhaustion and the changed tape as in that note.
The next integer \(b\) fails
each stated bit budget. When \(R\) is polynomial in the
operand bit length, \(b=O(\log r)\). For fixed panel-digit
width the ordinary per-block arithmetic then uses polynomial
work in \(\log r\), plus shared full-width setup and actual
outputs. At the largest numerical cutoffs the coefficient
width and integer-programming cost are themselves substantial.

Let \(C_s\) price one long shared setup, \(C_p\) one panel's
short coefficient preparation, \(C_f\) an integer feasibility
decision including traversal overhead, \(C_z\) an output
including the worst complete comparison, and \(C_e\) one
exceptional panel/rank solve including its full CRT unranking
and both possible roots. A sufficient acquisition budget is
\[
 U\left(C_s+G(C_p+C_f)
       +2^{-69}(2d_{\rm tree} C_f+C_z)
       +3GH R^{-3}C_e\right).
\]
Thus even the fallback is charged without relying on a rare
draw. At \(b=64\) its multiplier is below \(2^{-167}\).
Relative to \(G V\) sibling tests the initial query count
is lower by \(1-2^{-64}\) at this setting. A net speedup
requires the displayed price to beat the full comparable
setup, sibling tests and corrections. In particular the
new feasibility decision has no demonstrated small constant.

Retain 13 panels, 6,286,592 positions, 373,720,195 tape bytes,
the wheel through \(2^{25}\), all guard, false-mark, weight
and execution losses, the 39-bit replies, deterministic
base-3 proof and independent base-6 replay, 75 days reserve
and the [high-wheel calendar](prime_norm_window_wheel_highfilter.md).
The proof and replay charge is 4,999,095.757407 projected
T4 seconds plus one M4 second. The remaining time is about
19,940,446 seconds for all acquisition, transfers and retries
beyond the stock charges. Using the earlier two \(2^{-32}\)
reserves covers the one abort above. The conditional floor
is at least .50000049386 under Dirichlet GRH and timely
acquisition, since decreasing \(v\) from 110730954 only
increases the free word length in the conditional prime cap.
Even a nanosecond per remaining shared setup on the original
wheel costs over \(2^{104498128}\) years on a single stream.
No physical search-time reduction follows.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_liftrelax.py
~~~

The [replay](prime_norm_window_wheel_liftrelax.py) matched
32 direct positive sites across three grids and 9,475 coarse
lifts. All 29,160 relaxed tuples and 630 conditional marginal
laws passed. Dropping the first congruence admitted 972 wrong
tuples and 786 passing tuples had false monomials. The mixed
term and sign controls changed 3,566 and 7,024 low codes.
There were 549 modular aliases. The first grids exercised
four exceptions without true hits. A separate zero-slope
example gave one correctly recovered exceptional root.
On five complete ordinary boxes, 16,686 expanded rank tuples
gave the same six dependent low hits as a direct spatial scan.
Two local low-priority M4 runs took .24 CPU and .31 wall
seconds total, peak RSS 20,152,320 bytes. No production
integers, training, GPU or cloud. An independent production
solver and matched timings remain open.
