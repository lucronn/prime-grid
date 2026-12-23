# Projecting the section pairs directly into the 216 bits

I tested whether the [fifth power](grid_parallel_pelldiskmiddenseimplicit.md)
becomes a low-rank matrix of section pairs once only the final answer
is retained. For **every nonzero binary linear combination of the 216
bits**, the projected matrix at the cut below has rank greater than
\(2^{55365430}\). This includes each individual output bit. The
[previous bound](grid_parallel_pelldiskmiddensetransfer.md) required an
intermediate series and a different cut.

The desired answer is the **trace** of this matrix plus a known
correction. The rank bound applies to factoring the matrix, including
evaluating it on arbitrary independent row and column masks by a sum
of separated products. A trace algorithm can bypass the matrix.
For instance, four bits of the index are redundant once both sides
have already been matched. On three smaller grids every truncation
beyond the redundant bits produced a wrong result.

[Replay](grid_parallel_pelldiskmiddenseproject.py) ·
[Independent representation sweep](grid_parallel_pelldiskmiddense.cpp)

## The final matrix

Write \(q=332192812,\ m=q/2,\ Z=2^m,\ d=m+20,\ D=2^d,\)
\(H=2^{27},\ K=1+30(H-1)\). Put
\[
 \tau=Z^2/(8D)=2^{d-43},\qquad L_j=\tau(1+30j).
\]
For positive \(x,y=\pm1\bmod10\), put
\(u=(x^2-1)/40,\ v=(y^2-1)/40\). Keep the two unary lists
through \(u,4v\le DL_{H-1}\), omitting u or v divisible by
\(2^{q/4+5}\) from its list. These are the two low factors.
The omitted contribution is the known set of
[square multipliers](grid_parallel_pelldiskmiddensebelow.md).
Positive absolute values represent the signed roots uniquely.

For \(0<i<D/4\) match
\[
 u=Da_i+D-4i,\qquad 4v=Db_i+4i .
\]
Every residue class on each side has at most one root. Indeed
\(x\le\sqrt{5Z^2K+1}<D/7\) and \(y<D/14\).
Equal u residues imply \(x'=\pm x\bmod4D\) by taking the difference
of odd squares. Equal v residues modulo \(D/4\) imply
\(y'=\pm y\bmod D\). Index zero is absent by the low cutoff.
Retain the set I where both roots exist and
\(L_0\le a_i+b_i+1\le L_{H-1}\).

Let \(\lambda_j\) be the chosen bit functional on the
[216-bit answer](grid_parallel_pelldiskmiddense.md#the-216-coefficients)
for a single mark at j. The matrix on \(I\times I\) is
\[
 M_{is}=\sum_{j<H}\lambda_j[\,a_i+b_s+1=L_j\,].
\]
The trace is exactly the low contribution to that bit. For a nonzero
functional there is some \(j_*<216\) with \(\lambda_{j_*}=1\).
The first 216 monomials give a basis modulo R, and converting from
the remainder to the requested tail is invertible.

More generally, the proof needs only **one** nonzero weight at
\(j_*<H-1\). It also works with the upper cutoff shortened to
\(H=5\cdot2^{24}\) for the [104-bit read](grid_parallel_pelldiskmiddenseprobe.md#four-classes-on-a-shorter-prefix).
Every nonzero combination of those bits qualifies. In each of the
four classes, \(t=0\) and the 25 distinct powers of two through
\(2^{24}\) give a basis for its 26 bits, all before the last label.
For the 162-bit design the test applies to each fixed set of tickets
and bit functional with at least one nonzero weight before the last
label. This covers the matrix restricted by the two diagonal size
limits. Extra tests on individual diagonal levels can change its rank.

If two matched indices agree modulo \(2^{d-6}\), their u values agree
modulo \(D/16\). Their roots satisfy \(x'=\pm x\bmod D/4\).
A nonzero sum or absolute difference is below \(2D/7\), so the only
possible nonzero multiple is \(D/4\). But \(D/4=6\bmod10\), excluded
by the two root classes. Thus keeping \(d-6=166096420\) of the
\(d-2\) bits suffices. This uses the prior matching, which itself
requires finding the occupied sections.

## A permutation of two short progressions

Use the branch \(x=81+160t,\ y=11+40w\).
Here \(u=4\bmod8,\ v=1\bmod2\), so the low cutoff always passes.
The congruence \(D\mid u+4v\) is
\[
 22+81t+80t^2+11w+20w^2=0\bmod P,\qquad P=D/8=2^n.
\]
Each variable determines the other by a permutation modulo P,
since the difference of values is an odd multiple of the input
difference. Write f for either direction.

Put \(A=2^{\lfloor d/3\rfloor}\).
For **either** A or \(A/64\) consecutive inputs and any interval J modulo P,
the fraction mapped into J differs from \(|J|/P\) by less than
\(2^{-70}\). The estimates below only need the prize dimensions.

Split inputs into classes modulo \(2^r\), \(r=\lceil n/5\rceil\).
On each progression \(t=t_0+2^r l\) the output is a quartic in l
modulo P. To see this, denote the input and output quadratic
coefficients by B and C, their respective derivatives at the base
point by b and c. Expand the output displacement as
\(\sum_{i=1}^4 e_i(2^r l)^i\). Substitution gives
\[
 -c(e_1,e_2,e_3,e_4)=
 (b,\ B+Ce_1^2,\ 2Ce_1e_2,\ C(e_2^2+2e_1e_3)).
\]
All higher terms vanish modulo P. Both derivatives are odd.
For \((B,C)=(80,20),(20,80)\) the valuations of the four
coefficients are respectively \((0,2,5,6),(0,2,7,8)\).

Consider a nonzero Fourier harmonic h with \(v_2(h)<100\).
Let S be the sum of \(\exp(2\pi i h f/P)\) on one progression
of length N. Its quartic phase has leading coefficient
\(\alpha=h e_4 2^{4r}/P\).
The denominator B' of \(24\alpha\) in lowest terms satisfies
\[
 2^{33219173}\le B'\le 2^{33219274}<N^3,\qquad N\ge2^{22146184}.
\]
Three applications of differencing and Cauchy–Schwarz give
\[
 |S|^8\le (2N)^4
 \sum_{|u|,|v|,|w|<N}
 \min\left(N,\frac{1}{2\|24\alpha uvw\|}\right)
\]
using distance to the nearest integer and value N at zero.
Indeed each squaring replaces an interval sum by sums over pairs
at fixed difference. After three differences the phase is linear.

The zero products contribute at most \(12N^3\) inside the sum.
For positive products up to \(N^3\), the multiplicity is at most
the ordered triple divisor count \(d_3(l)\). Its sum of squares
is at most \(N^3(1+\log N^3)^8\) since \(d_3(l)^2\le d_9(l)\)
by comparing successive prime-power ratios and summing over
the first eight divisors. The sum of squares of the displayed
minimum over one period is at most \(N^2+4B'N\), by summing the
decreasing inverse-square bound from both ends. At most
\(2N^3/B'\) periods suffice. Cauchy–Schwarz including all signs gives
\[
 |S/N|^8\le16\left(12/N+
   8(1+\log N^3)^4\sqrt{2/B'+8/N}\right)<2^{-1600}.
\]
Here \(1+3n<2^{29}\). Combining progressions keeps the normalized
bound \(2^{-200}\). For the normalized Fourier coefficients of the
indicator of J, the nonconstant absolute sum is at most
\(1+\log P<2^{28}\) by the geometric sum bound. The terms at
nonzero multiples of \(2^{100}\) sum to at most
\(2^{-100}(1+\log P)\) in absolute value. Bounding those harmonics
trivially gives the claimed discrepancy.

## A diagonal minor after the final weights

The partner intervals \(2Z\le y\le4Z\) and \(4Z\le x\le8Z\)
each occupy more than \(2^{-24}\) of the w or t residues modulo P.
Thus more than a \(2^{-25}\) fraction of the inputs in either length
have partners in the specified interval.

* For each \(0\le a<A\), take \(40Da+1\le x^2<40D(a+1)+1\).
  The x interval has length at least \(40D/(2\sqrt{40DA+1})>3A\)
  since \(A^3\le D\). Thus it contains \(A/64\) consecutive t.
  Matching to the y partner interval supplies a row with this a.
* Take \(L_{j_*}-A\le b<L_{j_*}\) and
  \(10Db+1\le y^2<10D(b+1)+1\). The union has
  \(Z<y<2^{17}Z\) by \(j_*<H-1\). Each b spans more than
  \(10D/(2^{18}Z)=40\) and at most \(10D/(2Z)\) units in y.
  The union therefore contains A consecutive w and each b occurs
  at most \(2^{20}\) times. Matching to the x partner interval
  gives more than \(A/2^{45}\) distinct b.

Both kinds of partners give diagonal levels between \(L_0\) and
\(L_{H-1}\). For the lower bound either the partner x or twice
the partner y is at least \(4Z\). For the upper bound each partner
adds at most \(13\tau\) to the corresponding quotient before the carry,
since \((8Z)^2/(40D)=(4Z)^2/(10D)=12.8\tau\).
There is room for the carry in both cases since the level spacing is
\(30\tau\) and \(j_*<H-1\).

For each selected b choose the row \(a=L_{j_*}-1-b\).
The sums \(a+b'+1\) on this minor differ from \(L_{j_*}\) by less
than A, whereas consecutive levels differ by \(30\tau>A\). Therefore
the minor is the identity when columns are put in complementary order.

## Reduced checks

The [replay](grid_parallel_pelldiskmiddenseproject.py) verified 2,048
quartic values in both directions against Newton lifting. On smaller
grids with \(d=q/2+8\) and high cutoff \(q/4+4\), the complete trace
plus the explicitly counted excluded pairs matched an independent
\(5x^2+12y^2\) sweep at every position. At \(q=28\) the excluded
contribution also agreed with the square indicator.

| q | Width | Matched indices | Cross pairs at label levels | Ranks for tail bits 0, 107, 215 |
|---:|---:|---:|---:|---:|
| 24 | 256 | 9,496 | 1,363,304 | 1,805 / 4,548 / 5,733 |
| 28 | 256 | 38,403 | 5,569,874 | 7,191 / 18,261 / 23,040 |
| 28 | 320 | 48,020 | 8,714,622 | 15,996 / 24,971 / 29,152 |

For each width c from zero through \(d-2\), the replay XORed all
matrix entries with \(i=s\bmod 2^c\) and compared the 216-bit
result with the trace. Only \(c=d-4,d-3,d-2\) worked. In these
controls \(x<D\) and \(D=4,6\bmod10\), so equality modulo
\(2^{d-4}\) already forces equal x by the same argument as above.
These controls give no claim about accidental cancellations for
shorter indices on the full grid.
