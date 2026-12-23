# An affine full-width wheel with a shared unit

## Protocol · December 20, 2026

The [high wheel](prime_norm_window_wheel_highfilter.md)
reserves more than 48 million high bits for mixed-radix
unranking. The [short suffix](prime_norm_window_wheel_smallsuffix.md)
aims to reserve 1,856. Test a **zero-bit suffix** on the
identical wheel through \(2^{25}\) using one random unit per
panel, or one for each of 2, 4, 8 and 16 interleaved rank
classes. Keep the entire digit band, proof and replay law,
low-word support and common prefix of the high-wheel test.
Use \(v=110730941,\ n=110730916,\ K=1919\).

1. Make the number \(J\) of whole periods equal to one
   modulo \(3P\), as close as possible below \(2^n/P\).
   Select by a wrapped affine draw modulo \(2^{18}J\)
   cropped by 18 bits, times \(P\), plus an affine shift
   prescribing the wheel unit. Check marginal uniformity,
   pairwise independence conditional on the selected units,
   ties, even gaps, missing odd factors and wrap direction.
   Price finite binary seeds, the omitted tail, prime supply,
   and all false marks. Check all rank pairs in small laws
   with zero and nonzero slopes. Compare shared units to
   independent units. Require failure when treating the
   shared-unit output as independent before conditioning.
2. Use the [lift relaxation](prime_norm_window_wheel_liftrelax.md)
   with a full equality, including both extra integer
   variables for the crop and final wrap. Require uniqueness
   for each spatial five-tuple including spurious tuples.
   Prove an unconditional relaxed list bound by an odd
   pivot, disjoint rank intervals and a separate skew-case
   estimate. Target \(b=\lfloor(n-136)/10\rfloor\)
   and price the neighboring value, the original direct
   bits and the 1,856-bit comparison. Include the per-class
   arithmetic of the extra coordinates, all nonlinear
   checks and overrun risk. Exhaust miniature integer
   witnesses at the wrap endpoints and near misses.
3. Use interval Brun–Titchmarsh on the fixed unit and
   averaged laws. Check proportional pair charges against
   explicit probabilities with unequal rates. Search 1 to
   512 panels at all five class counts. Require .50 net
   with all previous losses and predecessor checks. Show
   the minimum feasible panels, best remaining seconds per
   rank, conditional time savings at equal prices and the
   extra CRT expense at 9,400 seconds per unit. Compare
   one and four units first. Report negative outcomes.
   One offline low-priority M4 thread below one CPU second.
   No production search, accelerator, fitting or cloud.

## Result

The full rank law has a linear test with **eight integer
coordinates** including the five relaxed spatial coordinates.
Each panel can use one wheel unit. Four interleaved units
recover a 13-panel calendar at 518,783 ranks per panel.
The number of low vertical classes is \(2^{99657863}\),
a factor \(2^{186}\) below the 1,856-bit suffix comparison.
Four separate feasibility calls per low class and panel then
leave a factor \(2^{184}\) in the initial call count. The
coefficient widths, dimension and downstream work differ.
The [older five-coordinate population](prime_norm_window_blocks.md)
already reaches \(2^{99657852}\) classes. No physical
time reduction has been established.

### One whole-period draw

Use the [binary line](prime_norm_window_wheel_binaryline.md)
and the [shared prefix](prime_norm_window_wheel_prefix.md),
\(T=2^{166096404},\ L=T^2/64,\ B=2^{110730963}\),
\(M=B2^{110729000}\) and \(V=2^{110730941}\). Draw a
common uniform \(110729000\)-bit word \(v_0\) and one
independent uniform \(K=1919\)-bit word \(c\) per panel.
Put
\[
 F_c=(T^2+12B-16)/72+Bv_0+Mc,\quad
 N_i=17+72(F_c+iL+V^2t_i),\quad V^2 2^n=L/16 .
\]
There are \(n=110730916\) high bits. Keep all ranks
\(0\le i<H\le524287\). The digit band is 100,000,000
through 100,000,006. The positive norm at a true site
satisfies \(0\le F_c+V^2t_i<L\).

Let \(P\) be the product of primes from five through
\(2^{25}\). The [wheel census](prime_norm_window_wheel_conditional.md)
and [product size](quadratic_heath.md) give
\(2^{48397931}<P<2^{48402919}\). Write
\(G=P/\varphi(P)\) and use the high wheel's bounds
\(10.288011288666<G<10.288011653244\).
Take
\[
 J=1+3P\left\lfloor(2^n-P)/(3P^2)\right\rfloor,\qquad C=2^{18}.
\]
The omitted fraction \(1-PJ/2^n<3P^2/2^n<2^{-13925076}\).
Every odd prime dividing a nonzero rank gap divides \(3P\),
so is coprime to \(J\).

For \(m\) interleaved classes take independent uniform
units \(r_l\bmod P\) for each panel, \(0\le l<m\).
For \(i=l\bmod m\) use
\[
 h_l=[(r_l-17-72F_c)(72V^2)^{-1}]_P,\qquad
 d=[-72L(72V^2)^{-1}]_P .
\]
Here \([x]_k\) is the Euclidean residue in \([0,k)\).
Take two independent uniform integers \(A,D<CJ\) per
panel. Set
\[
 t_i=[h_l+di+P\lfloor(A+iD)/C\rfloor]_{PJ}.
\]
This enforces \(N_i=r_l\bmod P\) even across a wrap.
No later strikes are applied. Construct each unit once
by decomposing a uniform integer below \(\varphi(P)\)
in radices \(p-1\), adding one and applying CRT.

Given \([A+iD]_{CJ}\), the slope remains uniform. For
another rank \(k\), the uncropped word occupies one coset
of the multiples of \(\gcd(k-i,CJ)\). This gcd divides
\(C\), including when \(J\) is even, because all odd
factors of the gap are excluded and its two-part is at
most \(2^{18}\). Each crop bucket has identical occupancy.
Hence any two cropped words modulo \(J\) are independent.
Given all units and the low data the selected high words
are pairwise independent, each uniform on the \(J\)
representatives of its prescribed residue. Averaging one
unit makes every passing high word in the complete
periods equiprobable. For two ranks sharing a unit,
their labels have identical residues modulo \(P\).
Their dependence must be charged.

Use 62,333,131 random bits reduced modulo \(CJ\) per
seed and 48,403,047 bits reduced modulo \(\varphi(P)\)
per unit. Each reduction costs at most \(2^{-128}\)
in total variation. Coupling all \(512(16+2)\) or
fewer draws to the ideal law costs below \(2^{-110}\),
charged once for all probability and work events.
Thus the ideal estimates below suffice. The complete
periods assign relative weight at most
\(G(1+2^{-120})\) compared to uniform high words.
The original full-band prime count minus the omitted
tail still leaves over \(2^{221461835-27}\) distinct
prime lifts per rank under Dirichlet GRH. All retained
words are reachable and different ranks are disjoint.
Repeated panel draws remain allowed.

### Two prime caps

For fixed \(v_0,c\) the interval Brun–Titchmarsh bound
from the [high wheel](prime_norm_window_wheel_highfilter.md)
gives the averaged and prescribed-unit caps
\[
 Q_0=\frac{6G_{\rm hi}(1+2^{-120})}{n\log 2},\qquad
 Q_1=\frac{6G_{\rm hi}}{(n-48402919-1)\log 2}.
\]
For the former, count primes in all \(2^n\) positions
at step \(72V^2\) and divide by \(J\varphi(P)\).
For the latter, count the \(J\) positions at step
\(72V^2P\) in a reduced class. This step has totient
ratio \(3G\) and \(\log J>(n-48402919-1)\log2\).
Numerically the caps are \(8.042451421\cdot10^{-7}\)
and \(1.428808659\cdot10^{-6}\), respectively.

Let \(p_i\) be the conditional prime rate averaged over
the unit. For different classes the joint rate is at
most \(Q_0(p_i+p_j)/2\) by independence. In the same
class first use \(Q_1\) at a fixed unit, then average,
giving \(Q_1(p_i+p_j)/2\). Each rank has at most
\(a=\lfloor(H-1)/m\rfloor\) same-class partners.
For \(j\) prime hits, the conditional mean of
\(j-\binom j2\) is therefore at least
\[
 \left(1-\tfrac12((H-1)Q_0+a(Q_1-Q_0))\right)\sum_i p_i .
\]
The multiplier is positive. Average \(c\) before invoking
the low-prefix Parseval estimate. Replace the sum by
\(Hp_*\), where the high-wheel lower rate
\(p_*=1.3404078850344\ldots\cdot10^{-7}\) includes
the omitted-interval loss. Call the resulting score \(S\).
The summed expected deficit costs below \(2^{-800}\).
Keep the [39-bit reply](prime_norm_window_wheel_rowword.md)
and its continuation through \(2/3\). A prime pair succeeds,
a triple continues and four or more can spoil the draw.
All composite odd marks have square root factor above
\(2^{25}\). Charge their full union, the proof guard
and Hamming tail at \(d_*<4.003722\cdot10^{-15}\)
per position as on the high wheel. For \(g\) independent
panels conditional on \(v_0\), the net floor is
\[
 \min(2/3,1-(1-S)^g)-.002002-2\cdot2^{-32}
      -2^{-800}-2^{-110}-gHd_* .
\]
The two existing work reserves cover the list abort below
and a spare \(2^{-32}\). Before the gross probability
reaches .55, increasing \(H\) earns at least
\(.45g p_*(1-HQ_1)\), exceeding the linear debit.
Here \(HQ_1<.76\), including class-count jumps.
Above .55 the total debit stays below .003, so the
grid can bisect at the first passing value.

### Exact linear test and uniqueness

Take \(R=2^b,\ U=V/R,\ b=11073078\). Then \(U^2\mid M\).
Use the signed norm \(F(x,z)=2x^2+x+9z^2-2z\).
At each \(z_0\bmod U\) the [coarse calculation](prime_norm_window_wheel_liftrelax.md)
solves \(F(x_0,z_0)=F_c\bmod U\). The common lattice of
the two lifts has determinant \(U\), defined by
\(\alpha u+\beta w=0\bmod U\) with
\(\alpha=4x_0+1,\ \beta=18z_0-2\). Use a centered
representative of the translated lattice solving
\(F=F_c\bmod U^2\) and a Gauss basis \((p,q),(s,t)\).
Write the two coefficients as \(X,Y\). The residual
\((F-F_c)/U^2\) is an integer quadratic. Replace
\(X^2,XY,Y^2\) by three independent integer coordinates
in their bounding boxes and write \(E\) for this resulting
linear expression, including its constant. The boxes can
be fixed before selecting the units or affine seeds.

Run one feasibility search per class \(l\) setting
\(i=l+mj,\ 0\le i<H\). Introduce two integers \(z',k\)
and impose
\[
 \begin{aligned}
 E-iL/U^2&=R^2(h_l+di+Pz'),\\
 0&\le h_l+di+Pz'<PJ,\\
 0&\le A+iD-C(z'+Jk)<C .
 \end{aligned}
\]
All bounds are integer and linear. The last row says
\(z'+Jk=\lfloor(A+iD)/C\rfloor\). The middle row
performs the wrap. Even for spurious monomials, \(E\)
fixes \(i=\lfloor(F_c+U^2 E)/L\rfloor\) since
\(0<F_c+V^2PJ<L\). This fixes \(l,j\). The first row
then fixes \(z'\) uniquely, and the last fixes \(k\).
Use \(-H\le z'<J,\ 0\le k\le H\), since \(J>H\).
A failed integrality or range check rejects the tuple.
No extra multiplicity is charged for classes, rank,
negative carry, floor or wrap. Require all three monomial
identities, signed spatial clips, the exact norm and
the regenerated label before toggling a rank tag.

### Counting all relaxed outputs

Put \(W=128T/V,\ A_*=WR,\ W^2=V/2\). Let \(l_1,l_2\)
be the basis lengths in increasing order. If
\(l_1<U/A_*\), the second determinant coordinate
lies in an interval of length at most
\(\sqrt5 A_* l_1/(2U)<2\). For each of at most two lines
solve the exact positive-leading quadratic on the first
coordinate for every rank. Charge unranking and both
possible roots. By the [slope census](prime_norm_window_wheel_skipblocks.md)
there are at most \(6(U/A_*)^2=12U/R^3\) such words.
The same census applies at modulus \(U\) since \(U\mid B\).

Otherwise put \(x=A_*/l_1,\ y=A_* l_1/U\).
Here \(xy=R^3/2,\ y\ge1,\ x\ge .65R^{3/2}\).
Projection, the centered shift and \(l_1l_2\le2U/\sqrt3\)
give \(|X|\le\lceil2x\rceil,\ |Y|\le\lceil2y\rceil\).
Use their squared bounds for the two squares starting
at zero and their product as the signed mixed bound.
The product of the five interval sizes is at most
\((7x)(7y)(10x^2)(19xy)(10y^2)<2^{13}R^{12}\).

The first row requires \(E=0\bmod R^2\). If \(q\) is
odd, \(2p^2+9q^2\) on the first square is odd. Otherwise
\(p\) is also even and \((\alpha p+\beta q)/U\) is odd,
since halving the shortest vector would otherwise stay
in the lattice. The translated linear coefficient of
\(X\) adds only even terms. Choose it if \(x\ge R^2\).
For smaller \(x\), \(y>R/2\) and \(t\) is odd because
\(\gcd(q,t)=1\) by the unrestricted vertical projection.
Use \(2s^2+9t^2\) on the second square. Each selected
interval has at least \(R^2\) integers. The unique residue
therefore leaves fewer than \(2^{14}R^{10}\) tuples.

For each remaining tuple the unique rank has a prescribed
high word, hit with probability at most \(11/2^n\) over
the unit and seeds. With \(g\le512\) the mean output count
is below \(U2^{27+10b-n}\). At \(n-10b=136\) abort
above \(U2^{-77}\) with loss below \(2^{-32}\).
At \(b+1\) the margin is 126 bits, so the same sufficient
cap no longer follows. No independence across words or
panels enters this work bound.

| High test | Available bits | \(b\) at 136-bit margin | \(\log_2 U\) |
|---|---:|---:|---:|
| Original direct slice | 62,327,716 | 6,232,758 | 104,498,183 |
| Rejection suffix | 110,729,060 | 11,072,892 | 99,658,049 |
| Shared unit | 110,730,916 | 11,073,078 | 99,657,863 |

### Full work and prices

For the ordinary bounds \(l_2\le2A_*/\sqrt3\), so the
centered lift coefficients and basis entries are at
most \(2A_*\) in magnitude. The unshifted spatial
coordinates of the translated origin are at most
\(3UA_*\). The quadratic coefficients, linear terms
and constant of \(E\) are bounded by \(2^8 A_*^2\)
using the norm formula. The same bound covers
\(m L/U^2\), the panel constant, \(R^2 P\) and \(CJ\).
Thus input coefficients need at most 132,877,106 bits
including sign. This excludes solver temporaries.
The two extra coordinate intervals need at most
62,332,986 and 20 bits of bisection. Using
\(x,y\le R^3\), a conservative depth for all eight
coordinates is \(d=24b+62333100\). Fixed-dimensional
integer feasibility and coordinate bisection require
one initial decision per class, then at most \(2d\)
more decisions per returned tuple.

Let \(C_s\) price each shared root, reduction and common
coefficients, \(C_p\) each panel's residual setup, \(C_f\)
a full eight-coordinate decision with class arithmetic
and branching, \(C_z\) an output including nonlinear
checks, rank and transfers, and \(C_e\) a one-line
exact solve with label regeneration. A sufficient
acquisition price including exceptional cases is
\[
 U(C_s+gC_p+gmC_f+2^{-77}(2d C_f+C_z)
                 +24gH R^{-3}C_e).
\]
All memory, I/O and retries beyond fixed charges must
fit the remaining time. A nanosecond for each shared
root alone exceeds \(2^{99657808}\) years on one stream.

Use one T4 and a concurrent M4 thread. Charge 75 days
reserve, 4,999,095.757407 projected seconds for the
base-3 proof and independent base-6 replay, one further
M4 second, 9,411 seconds per panel including setup and
the final screens, 9,400 seconds for the wheel, and
**another 9,400 seconds per unit** for mixed-radix
conversion, CRT and affine offsets. These setup prices
are assumptions. Pay .0010043 seconds per rank, the
whole random tape at 1 GB/s and tape plus eight bytes
per rank and reply at 320 GB/s.

| Units per panel | First \(g\) | First \(H\) | Peak s/rank at \(g,H\) | s/rank |
|---:|---:|---:|---:|---:|
| 1 | 16 | 488726 | 64, 86126 | 3.421525 |
| 2 | 14 | 504495 | 46, 120294 | 3.391300 |
| 4 | 13 | 518783 | 33, 169801 | 3.303709 |
| 8 | 13 | 499706 | 24, 238740 | 3.147197 |
| 16 | 13 | 491334 | 18, 329090 | 2.901360 |

At one unit the first 16-panel crossing is .499999998696
to .500000335278, 7,819,616 ranks, tape 359,983,581 bytes
and 19,760,273.640941 seconds remaining. At four units
the 13-panel crossing is .499999784712 to .500000281206,
6,744,179 ranks, tape 531,046,725 bytes and
19,451,186.530749 seconds remaining. The earlier 483,584
ranks give only .483023367928 there. The best per-rank
price across all cells has 5,512,064 ranks, tape
1,398,410,949 bytes and 18,859,662.073799 seconds
remaining. It costs 3.74036% more at the original
high-wheel best price, a speed ratio of .963945.
Four units at the first crossing cost 6.14965% more
at the original first-cell price, or .942066×.
A measured price for an eight-coordinate feasibility
decision would be needed to turn the lower class count
into a search-wide projection.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_sharedunit.py
~~~

The [replay](prime_norm_window_wheel_sharedunit.py)
checked 34 complete conditional pair laws. The uncropped
control had 128 of 256 pairs. The first run expected
a missing pair at an odd common factor. All nine pairs
occurred, with multiplicities 15 and 18 instead of 16.
The revised check tests uniformity as well as support.
Sharing the unit gave four possible residue pairs
instead of 16 modulo five, and six instead of 36 modulo
seven. The integer gate matched 92,772 residuals,
including 73 wraps, 54 negative carries and 56 last
crop values. Reversing the wrap sign lost all 73 wraps.
There were 2,187 nonuniform pair-score checks. Independent
quadratic inversion confirmed the first and best cells
of all five grids, tape, prices and crossings. Two M4
runs used .34 CPU and .37 wall seconds, peak RSS
23,789,568 bytes. No production search, GPU, cloud or
fitting. The next test is the cost of a complete empty
feasibility decision at increasing coefficient widths.
