# Checking the grouped radial grid

Extending the [original walk](grid_radial_walk.md) through 1,048,576
ruled out **996,095** additional positions. A new choice of integers
preserves these divisibility flags and groups the **8,979,609** survivors
into 6,944 windows. The grouped calculation on 420 small integers took
10.847 ms for the coefficients alone. FLINT determined primality in
0.064 ms. Computing even one window at prize size remains infeasible
with this algorithm.

| Saved positions | Through 262,144 | Newly excluded | Through 1,048,576 |
|---|---:|---:|---:|
| First 55 rows | 8,932,682 | 891,917 | 8,040,765 |
| All 62 rows | 9,975,704 | 996,095 | 8,979,609 |

These counts apply to the original walk and the grouped integers below.
The [earlier binary grid](grid_radial_theta.md) shares their flags only
through the earlier cutoff by construction. Each grid has its own
primality questions. The [direct Mersenne schedule](grid_census.md)
uses a different candidate population.

## Independent reconstruction

The [primary scan](grid_radial_chi8_screen.py) projected the shared
walk onto 59,025 more primes, checking full multipliers for rows 0,
31 and 61. The [second scan](grid_radial_chi8_verify.py) re-read the
draw, reconstructed all 62 coordinates modulo the new prime product
one move at a time and reduced the results with GMP in blocks of 256.
For a move \(t/v\bmod M\), choose \(w=-t/M\bmod v\), so the actual
increment is \((t+wM)/v\). The verifier tracks the fractional coordinate
in units of \(2^{-128}\), charging two units of error per move and
checking that every wrap is unambiguous. Both methods reproduced the
same 3,659,550 remainders.

The [native verifier](grid_radial_chi8_verify.cpp) split scales on
\(2,3,5,11\) and checked all 6,008,179 divisor incidences by direct
multiplication before intersecting with the old mask. Several incidences
can involve one position or an already discarded position. The net
reduction was 9.9852%. The [saved mask](grid_radial_chi8_screen.mask)
contains one little-endian 64-bit word per increasing scale, with bit i
for zero-based row i.

| Data | SHA-256 |
|---|---|
| Prime and 62 residues per row of the projection table | 5e31c1d5777d00209d6215a569f6e11e7f82b6664111a451229b3452ca75ee13 |
| Final mask | 66ae58533db2bb7b40e8286f1653874fe3fabf2385e41eaae091a51448c5b5a2 |
| Window centers modulo \(2^{64}\) in generation order | be058055ab8299961c8fbd61696cce3bf80501b20926f6a8cd3c698829a4689e |

## Putting many indices near one center

Use \(N=332192810,\ X=2^N,\ H=2^{N+44},\ x=2^{20}\).
Let \(P=\prod_{3\le p\le x}p\) over primes, with 1,510,927 bits.
Take \(W=\operatorname{lcm}(1,\ldots,70)\), \(W_o=W/64<2^{90}\).
The [walk](grid_radial_walk.md) supplies q and k. Each row also uses
the [saved U and z](grid_radial_theta.draw). In a fresh draw, conditional
on q, choose U uniformly modulo \(4W\) with \(U=2\bmod4\) and
\(\gcd(1+2qU,W_o)=1\). Independently choose z uniformly in
\([0,2^{64})\). Refresh both choices for each row.

For each of the 920,562 scales \(a\mid W,\ a\le2^{35}\), write
\(a=2^egh\), with g the largest prime divisor at least 11, or 1 if
absent. Then h is odd and coprime to g. Begin with
\((g',h')=(g,h)\). When \(g>1\) and
\(1+2qh(1+2qU)=0\bmod g\), use \((g',h')=(1,gh)\) instead.

Put \(G=2^e g',\ D=P/g',\ \lambda=68e+g'\). Choose \(0\le t<4G\)
so that
\[
 F=Gk+Dt+4GP\lambda z,\qquad
 F=U\bmod(4\cdot 2^e),\qquad F=1+2qU\bmod g'.
\]
The two congruences determine t since D is coprime to \(4G\).
The [grouped label](grid_radial_chi8.py) is \(n=1+2qh'F\).

* Every label is \(5\bmod8\) and \(1\bmod q\). At each odd prime
  through x other than \(g'\), the residue agrees with \(1+2qak\).
  At \(g'>1\), the original residue was 1 and the replacement is
  nonzero by the group choice. Thus both gcds with P agree.
* In k units \(0\le h'F/a-k<4P(1+512z)\). The [walk size bounds](grid_radial_theta.md)
  give \(X<n<H<q^3\), or 100,000,001 through 100,000,014 digits.
  The perturbation in \(ak\) is below \(2^{1511037}\), well below
  the \(2^{221339740}\) allowance in the [saved spacing check](grid_radial_theta_spacing.py).
* Within each row and group \((e,g')\), use \(b=W_o/(g'h')\). Then
  \(bn=T+b\), with one shared center \(T=2q(W_o/g')F\) divisible by b.
  Every b is odd and below \(2^{90}\). All \(7\cdot16=112\) groups
  in each row are nonempty. The common \(g'=1\) family accounts for
  173,541 surviving positions, including scales with \(g=1\) originally.

For smaller offsets choose an odd \(L\mid W_o\), put \(c=\gcd(h',L)\)
and split the group by \(v=h'/c\). Now \(b=L/c\) and \(T=2qLvF\).
The layout check recovered the exact survivor mask with no overlaps.

| L | Nonempty windows | Upper bound on dense cells |
|---:|---:|---:|
| 33,075 | 2,854,251 | 94,404,351,825 |
| 4,729,725 | 1,208,971 | 5,718,100,362,975 |
| 80,405,325 | 793,665 | 63,814,892,266,125 |

Four full-size controls checked the center identity and the gcd against
the original walk. The last two positions were newly rejected.

| Row | Scale | Reassigned | Bits | gcd with P |
|---:|---:|:---:|---:|---:|
| 0 | 62 | No | 332,192,819 | 1 |
| 18 | 88 | Yes | 332,192,825 | 1 |
| 36 | 290 | No | 332,192,826 | 999,727 |
| 54 | 6,552 | Yes | 332,192,829 | 967,019 |

## What the coefficient detects

Let \(\chi(d)=(2/d)\) for odd d, zero for even d, and write
\(S(m)=\sum_{d\mid m}\chi(d)d,\ D(m)=\sum_{d\mid m}\chi(m/d)d\).
For \(\theta(Z)=\sum_{j\in\mathbb Z}Z^{j^2}\) and \(m>0\),
\[
 [Z^m]\theta(Z)^3\theta(Z^2)=-2S(m)+8D(m).
\]
Indeed the quaternary theta series and the corresponding Eisenstein
series lie in \(M_2(\Gamma_0(8),\chi)\). The Eisenstein constants
are \(-1/2,0\) since \(B_{2,\chi}=(1-9-25+49)/8=2\).
The index is 12 and the Sturm bound is 2. Both sides with their
constants start with \(1+6Z+14Z^2\).

For each surviving label, \(\gcd(b,n)=1\), \(\chi(n)=-1\), and
\(D(bn)=\chi(bn)S(bn)\). Hence
\[
 [Z^{T+b}]\theta(Z)^3\theta(Z^2)
 =-2(1+4\chi(b))S(b)S(n).
\]
Each integer Euler factor of \(S(b)\) is nonzero. The absolute
normalization is at most \(10b(1+\log b)<2^{101}\), invertible
modulo any 512-bit prime \(r\mid q\). At a prime n,
\(S(n)=1-n=0\bmod r\). A nonzero coefficient excludes a candidate.
A zero requires a primality proof. With exact inputs the
[field product and derivatives](grid_radial_eisenstein.md) detect
and locate a unique zero. Multiple zeros can be isolated by halving.

For the measured calculation, pair each divisor with its complement.
The label cannot be a square, and \(n=1\bmod r\). This gives
\[
 S(n)=\sum_{d\mid n,\ d<\sqrt n}\chi(d)(d-d^{-1})\pmod r .
\]
Each relevant d is coprime to b, so the matching offsets satisfy
\(b=-T\bmod d\). The [small benchmark](grid_radial_chi8_read.py)
and [two native loops](grid_radial_chi8_read.cpp) evaluated the same
scores directly. A polynomial multiplication separately checked 65,536
positive-index theta coefficients and 15,887 scaled identities.

| One thread, 420 distinct labels in 24 groups | Primary remainders | Median of five |
|---|---:|---:|
| Separate coefficient scans | 27,875,233 | 17.889 ms |
| Grouped coefficient scans | 4,287,242 | 10.847 ms |
| FLINT primality decisions | | 0.064 ms |

The largest label was 7,873,893,170,053. Preparing the shared list
of 545,317 terms took an additional 7.851 ms. Grouping saved a factor
of 1.65 in the coefficient loop. The grouped loop alone took about
169 times the direct primality time. In the small field \(r=47\),
89 scores vanished. The order and discriminant checks certified all
77 primes and rejected the 12 composite zeros. The locator found
19 multiple blocks, three singleton blocks and one empty block.
The coefficient timings exclude location and proof costs.

### Cost at prize size

Even the smallest label requires the explicit loop to reach
\(Y=2^{166096405}\). The period \(2Pq<2^{112459792}\) has unit
density above \(1/26\) by the finite sieve product and the bound on
\(q/\varphi(q)\). Discard one incomplete period and the two residues
\(\pm1\bmod r\) with zero weights. This still leaves more than
\[
 (Y-2^{112459792})/26-2(Y/2^{511}+1)-1>2^{166096400}
\]
trial terms per group. This rules out the measured traversal. A
[separate rank bound](grid_radial_chi8_sections.md) limits exact linear
methods that split the digits across a single middle cut for all
compatible starts. The cost of a different sparse extraction method
remains open. No prize-size coefficient has been evaluated here.

## What the percentages cover

The [interval arithmetic](grid_radial_chi8_odds.py) concerns a fresh
draw of the step, row residues, walk, U and z. The success column
assumes exact coefficients and a subsequent independent proof base.
It gives no time budget or probability for the recorded integers.

| Rows | Expected survivors, upper bound | Success with exact coefficients, lower bound |
|---:|---:|---:|
| 55 | 7,990,308 | 50.39827% |
| 62 | 9,007,257 | 54.63281% |

**Marginal probability.** Fix q, z and k modulo four, then write
\(k=k_0+4j,\ 0\le j<L,\ L>2^{221243949}\) as in the
[earlier row argument](grid_radial_theta.md#fresh-draw-probability).
For a fixed scale use the original g and h. The effective multiplier
\(h'F/h\) is F or \(gF\) after reassignment. For \(g>1\) the primary
residue \(1+2qU\bmod g\) is uniform over the nonzero residues.
Reassignment replaces the one forbidden value by zero, giving precisely
the \(g-1\) allowed residues. The independent dyadic coordinate of U
is multiplied by an odd g on reassignment, permuting its allowed values.
Consequently n is uniform across the \(2^e\varphi(g)\) reduced classes
modulo \(8qa\) congruent to 5 modulo 8 and 1 modulo \(qh\).
The replay checks 23,792 scalar and primary-residue combinations.

Put \(A_0=1+2qak_0\). Every branch covers its class throughout
\([A_0+8qaP(1+512z),A_0+8qaL)\). The common left trim accounts for
the branch dependence of \(\lambda\) and costs less than
\(2^{-100000000}\) of the interval. Apply the [step discrepancy
estimate](grid_radial_seed.md#discrepancy-on-the-920562-scales)
at \(m=8h=2(4h)\). The scale \(4h\) divides W and lies within the
cap since \(h\le1094496975\). The character triangle bound is uniform
in the reduced class. The same endpoint ratio bound 1.01 and relative
discrepancy bound \(2^{-60}\) apply. Use the small-modulus prime-log
estimate at both ends. [Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/pdf/1802.00085#page=4)

With \(C(a)=2a/\varphi(2a)\), \(w=(N-1)\log 2\), \(v=\log H\),
the exact error weight is
\(B=\sum_a8a/(2^e\varphi(g))=860510509944945395453/2731365\).
For the prime count Y in a row with a good step,
\[
 E Y\ge\frac{1-2^{-100000000}}{v}
 \left((1-2^{-60})\sum_a C(a)-\frac{1.01B}{160w}\right)
 >0.01554174023976 .
\]

**Pairs.** For two scales a and b, fix U and the residue of k
modulo four. After removing the common slope
factor, the determinant is
\[
 b-a+2q(bh'_aD_at_a-ah'_bD_bt_b)
       +8qPab(\lambda_a-\lambda_b)z .
\]
Within one group this is \(b-a\). Across groups the code difference
has magnitude between 1 and 511, invertible at primes above x.
The determinant is nonzero modulo q and below \(2^{2^{27}}\) in
absolute value. All small-prime forbidden sets agree with the original
walk. The [pair argument](grid_radial_theta.md#two-scales-in-one-row)
therefore bounds the additional mean collision factor by
\(\exp(1/x)(1+2^{-64}(1+2^{27}\log2))\), using one shared z.
The [ordered pair sum](grid_radial_common_density.md#bounding-all-pairs-without-a-quadratic-scan)
and sieve level \(L^{0.49999}\) give
\(E[Y(Y-1)]<0.00574914212833\).
Thus \(h_0=E Y-E[Y(Y-1)]/2>0.01266716917560\) bounds the one-row
hit probability from below.

**Walk and proof.** With freshly sampled row coordinates and the
[walk norm](grid_radial_walk_bounds.py) \(\rho<8.109\cdot10^{-10}\),
the miss probability conditional on a good step is at most
\((1-h_0)(1-(1-\rho)h_0)^{s-1}\) for s rows. The calculation
includes the step failure probability. The expected survivor bound
uses \(s\sum_a C(a)/\prod_{p\le x}(p/(p-1))\) with an extra allowance
for one incomplete period of k.

For the [composite-zero bound](grid_radial_chi8_bound.md), charge
every survivor of the older screen through \(2^{18}\). With the
moves, wraps, U, z and old screen residues fixed, t depends on k
only modulo four. The labels still advance by \(8qaP_{18}\) per
lift, where \(P_{18}\) is the old odd primorial. All new survivors
are in the charged set. The bound \(2^{-482}\) therefore applies to
the grouped labels over fresh draws. Subtract this and a proof-base
loss below \(2^{-492}\) from the presence bound. The
[order certificate](grid_radial_order_tree.md) has a budget of
1,510,882,765 modular products for one selected label, with gcds,
preparation and independent verification additional.

## Replay

Run from this directory with one low-priority thread. The two screen
programs verify the saved mask independently. The layout program also
constructs four full labels. The remaining programs use small controls
and numerical bounds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_chi8_verify.py
~~~

Use the same command with [primary screen](grid_radial_chi8_screen.py),
[layout](grid_radial_chi8.py), [odds](grid_radial_chi8_odds.py),
[detector bound](grid_radial_chi8_bound.py), [middle cut](grid_radial_chi8_sections.py)
or [benchmark](grid_radial_chi8_read.py) as the final filename.
