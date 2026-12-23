# Recovering a whole high window on a signed line

## Protocol · 2026-12-20

Use the [two TF25 rows](prime_norm_cyclic_guards.md)
and the [secant reduction](prime_norm_half_batch.md).
Allow all values of the top 25 anchor bits at once.
Group the terms by the quotient on the final integer
equality and keep their slot addresses. Compare one
fixed query, one full window and a sequence of adjacent
queries. Keep the power of two and the odd wheel in
the final check. Include setup, output and the cost of
accessing retained terms. Do not charge a line solve
for every point on a long line.

* When the slot changes, test the real norm bound
  for two points in the same narrow band. Require at
  most two integers in the band on the entire clip,
  and find them by integer square roots and divisions.
  Include pure slot motion and both signs. Compare a
  width outside the bound. When only spatial coordinates
  change, test the prime-researcher's primitive secant
  prediction of one or two simple dyadic branches.
  Include even steps, nonprimitive controls, odd and
  even low carries, negative roots, very long intervals
  and changes of origin. Find a width up to which the
  conclusion holds uniformly. Also price an amortized
  version for 55 million bits.
* Bound the probability of multiple deeper matches on
  an entire low class, allowing different slots and
  either row, at the 25-bit cut. Target failure below
  \(2^{-200000}\) without a prime model. Count both
  equal-slot differences using the isometry at the
  physical low depth and distinct-slot differences
  using the common random slope. Test both methods on
  complete small dyadic graphs and all short slope
  words. Include a degenerate slope, an incorrect
  independence control and a high-valuation difference.
  Measure the expected number of fresh marked
  addresses between adjacent completions and changes
  of a fixed scalar. Use prime moments with the
  same-slot gap debit, never independent labels.
* Replay the signed equations using reduced bases on
  powers of two with precision 4 through 9, lift
  lengths 2 through 16, slot capacities two and four
  and several window lengths. Use a direct rectangle
  table and independent positive counts when the box
  fits. Include planted interior hits, misses,
  repeated residues, nontrivial odd wheel factors,
  a pure slot, an omitted final remainder and a
  missing secant bit. Also exhaust short abstract
  quadratics for the band and parity-root routines.
  Require equality of every hit and every parity.
  If the real width condition fails on toy inputs
  use explicit interval enumeration only as a control.
  Use one low-priority M4 thread and small offline
  labels. No inference from small prime frequencies.

### Trial supply before replay

Compare to turning the windows into the actual
search. Use one anchor with its leading 19 bits
taking **all** values, 64 separated slots with
one common random slope and an ordinary parity
bitmap. Shrink the physical interval to
\((X/2^{33},X/2^{32})\) to reduce the spatial
box. Try the same comparison at 32 slots and
vary the window width at fixed slot count. Check
the finite second-moment envelope at adjacent
integers, fixed-slot sieve, cross-slot GRH bound,
distance, cofactor tail, supply, proof schedule,
physical offsets and real band condition. Require
a net floor above .50 with zero prior exclusions
and a deterministic reduction in the leading
class count over the paired calculation. Check
all small bitmap patterns and both boundaries of
the moment bound. Compare with the prime-researcher's
one-progression proposal using a varying low
word. Price a complete materialization separately
from the one-candidate output. Retire any explicit
reader whose obligatory class count exceeds the
annual budget, regardless of modeled odds.

### Singularity correction before the first parent replay

The prime-researcher's miniature and a direct
valuation check disprove the initial claim for
every primitive spatial line. When both steps
are twice odd numbers the secant correction can
cancel the next derivative bit. Test a compressed
square congruence with one or two residue classes
and charge every visited member. Subdivide only
as needed. Require an actual singular example
with more than two unrestricted roots, then
agreement on all signed clips. Check the bound
on the total number of subdivisions independently
of the collision calculation. Also compare fixed
independent windows at 16, 17, 18, 19 and 22 bits
using factorial moments through four suggested by
the other prime-researcher. Treat bitmap answers
and the cost of their acquisition separately.

### Boundary adjustment after the first replay

All geometric and adjacency checks passed. The
first forecast that 18 window bits would miss the
target at 64 slots was wrong. The computed net
bound there is .5221880. Keep the original 19-bit
case, require the crossover between 17 and 18,
and price both widths. Test the fewest slots
at each width from 17 to 23 under the same
second-moment certificate.

## Result

A single secant scan recovers **all \(2^{25}\) high
completions** for each of the two rows. The low
setups, projections and line clips are exactly those
for one specified completion. The final calculation
changes. It uses an integer band for a moving slot
and at most two dyadic progressions for a fixed slot.
The latter can require many checks on an individual
line. The deterministic total extra work is small
relative to an already enormous scan.

Making the completions themselves the search gives
a different test. With 64 separated slots and
\(2^{18}\) completions, a correct bitmap delivered
on schedule gives a **.52218801** conditional floor.
It needs \(2^{110730938}\) initial classes in the
explicit construction. The bitmap occupies 2 MiB.
Writing even one bit per initial class at 320 GB/s
would take more than \(2^{110730871}\) years.

### The common scan

Use \(k=166096420,\ H=2k,\ X=2^H,\ K=2^{k+400}\),
\(n=2^{22}-1,\ J=2^{k+368}\), the repeated
[TF25 wheel](prime_norm_cyclic_guards.md)
\(m=2^{d+1}W'\), and \(h=d-4\) between 110944625
and 111817598. Choose the shared slope and
independent low anchor words as in the
[omitted-window calculation](prime_norm_hidden_window.md).
For \(P=2^w,\ B=K/P\), write \(a=a_0+Bx\),
\(0\le a_0<B,\ 0\le x<P\). Initially \(w=25\).
For a row define
\[
 A=(A_0+ma_0-31)/32,\quad D=m(\Delta_0+b)/32,
 \quad Q=mB/32=2^E W',\quad E=h+k+400-w.
\]
Use \(G(r)=2r^2+r,\ F(s)=24s^2+9s\). Every
required site lies in the [signed box](prime_norm_half_curve.md)
of centered lengths \(2^{k-2},2^{k-3}\). At
equality its positive norm is
\[
 32(G(r)+F(s))+31=4(4r+1)^2+3(16s+3)^2 .
\]
At labels \(31\bmod96\) the signs in this chart
count every positive representation once. In
particular changing the maximum endpoint of the
two rows as the completions change requires no
new truncation of the equality calculation.

Set \(p=110730954,\ T=2^p,\ U_0=2^{k-2-p}\),
\(V_0=U_0/2\). For each \(0\le r_*<T\) solve
\(G(r_*)+F(s_*)=A\bmod T\). The same \(s_*\)
works on both rows. Write \(r=r_*+Tu,\ s=s_*+Tv\).
The [secant congruence](prime_norm_half_batch.md)
through \(4T^2\) is
\[
 (4r_*+1+2T)u+(48s_*+9)v-(D/T)i
            =(A-G(r_*)-F(s_*))/T\bmod 4T .
\]
No \(x\) appears since \(E\ge2p+2\). Apply the
same scaled basis and two projections at slot
capacity \(2^{22}\), clipping to the true \(n\).
The determinant is 128. The proof bounding extra
clips applies with \(h-p-1\ge213670\) replacing
6790840 in its high-valuation sum. In fact
\[
 2^{24}(2^{-213670}+2^{13-213670/2})<2^{-106000}.
\]
This fits the saved \(4U_0V_0\) in that count.
There are \(T\) setups and fewer than \(2.5T\)
line clips, empties included. The [uniform bound](prime_norm_half_uniform.md)
gives fewer than \(2^{110730948}\) affine members
in total, using the two missing positions at
capacity and relative error below \(2^{-864955}\).

On any nonempty line take the primitive lattice
step and let
\[
 (r,s,i)=(r_0,s_0,i_0)+t(Ta,Tb_1,c),\qquad
 R(t)=G(r)+F(s)-A-Di=R_2 t^2+R_1 t+R_0 .
\]
Here and below write \(R_j\) for the three
coefficients, so \(R_2=2T^2(a^2+12b_1^2)\).
One clipped point can be evaluated directly.
The last test for each surviving argument is
\[
                 0\le R(t)<PQ,\qquad Q\mid R(t).
\]
Its contribution goes to exactly \(x=R(t)/Q\)
at the indicated slot. Toggle that slot or XOR
its [field tag](prime_norm_shared_phase.md) at
index \(x\). Different sites at a slot must cancel
in pairs. The two arrays can be combined for
arbitrary choices of the two high words.

### A moving slot needs at most two real-band arguments

Suppose \(c\ne0\). Put \(L_0=PQ=mK/32<X/2^{61}\).
For a candidate in the band
\[
 S(t)=G(r)+F(s)+31/32=2(r+1/4)^2+24(s+3/16)^2
                                   <X/32.
\]
At two such integers \(t,t'\) the absolute
difference of \(S\) is at least
\(|t-t'|(D-L_0)\). By the reverse triangle
inequality applied to the two real norm vectors,
\[
 D-L_0\le 2\sqrt{(X/32)R_2}.
\]
As \(D-L_0>X/2^{28}\), two hits force
\(R_2>X/2^{53}>L_0\). Three ordered hits
would put the middle value below the chord
of the outer ones by \(R_2(t_2-t_1)(t_3-t_2)\),
an impossibility inside this band. Pure slot
motion gives at most one. This argument already
holds before testing divisibility.

For \(R_2>0\) set \(d_0=R_1^2-4R_2R_0\).
Intersect the clip with the two signs of
\[
   d_0\le(2R_2t+R_1)^2\le d_0+4R_2(L_0-1).
\]
Use integer square roots with directed rounding
and include a zero only once. In the linear
case use signed integer division. Thus no scan
of the slot indices is hidden in this step.

### A fixed slot and the singular exception

When \(c=0\) and the clip has length at least two,
both nonzero spatial steps have the same two-adic
valuation \(j\) in lift units. This follows from
the odd coefficients modulo \(4T\) and the widths
below \(T\). Call the secant coefficients
\(\alpha,\beta\) and write \(z=(\alpha a+\beta b_1)/(4T)\).
For \(j\ge1\), \(z\) is odd, since otherwise
halving the vector would preserve the lattice.
For \(r_0=r_*+Tu_0,\ s_0=s_*+Tv_0\),
\[
 R_1/(4T^2)=z-a/2+u_0a+12v_0 b_1,\qquad
 \nu_2(R_2)=2p+1+2j .
\]
Consequently \(\min(\nu_2 R_1,\nu_2 R_2)\)
equals \(2p+1\) at \(j=0\), \(2p+2\) at
\(j\ge2\), and **\(2p+3\)** at \(j=1\).
In the last case the term \(-a/2\) cancels the
odd \(z\). This corrects the initial simple-root
prediction. For \(j=0\) and \(j\ge2\) the reduced
derivative is odd.

Check the constant against the common power, divide,
and solve \(a't^2+b't+c'=0\bmod2^q\) where
\(q\ge E-2p-3\). If \(b'\) is odd, lift the at
most two parity roots by precision doubling. Else
\(a'\) is odd and it suffices to solve
\[
             (a't+b'/2)^2=(b'/2)^2-a'c'\bmod2^q .
\]
A zero right side gives one class modulo
\(2^{\lceil q/2\rceil}\). A nonzero right side
needs even valuation \(2f\). For residual precision
\(q-2f=1,2\), check the odd unit is one modulo
that power and use one class modulo \(2^{f+1}\).
For \(q-2f\ge3\), require the unit to be one
modulo eight. An odd square root \(1+4z'\) is
obtained by lifting \(z'+2z'^2=(\mathrm{unit}-1)/8\).
Take both signs modulo \(2^{q-f-1}\) after
restoring the factor \(2^f\). The omitted high
bit in each sign gives the other two odd roots.
Invert the affine map on these classes.

There are at most two progressions of spacing
at least \(2^\lambda\), \(\lambda=\lceil(E-2p-3)/2\rceil\).
Intersect by integer division. On a clip of
length \(l\) the number of remaining checks
is at most \(2+2l/2^\lambda\). Equivalently,
split into chunks of length \(2^\lambda\)
before the check. At 25 bits \(\lambda\ge27789755\).
Even for \(w=55000000\), \(\lambda\ge289767\).
The total extra chunks are fewer than
\(2^{110730948-\lambda}\), deterministically.
The unbounded part of the work is the number
of initial classes, even if all but one of the
output words are discarded.

### Why the extra checks must be counted

The independent prime-researcher constructed an
example on the physical low graph. At slot zero
solve
\[
       312s_0^2+117s_0+10=(A_0-31)/32\bmod 2^h
\]
in \([0,2^h)\), possible by the odd difference
quotient. Set \(r_0=12s_0+2\). The left side
is \(G(r_0)+F(s_0)\). Choose the unique \(a_0<B\)
matching this value modulo \(2^E\), since the odd
wheel is a unit there after removing \(2^h\).
The step \((2,-2,0)\) is primitive on the secant
lattice. A half step changes the value by
\(26T^2\), failing the modulus \(4T^2\). The
full residual satisfies
\[
                    R(t)=104T^2 t^2\bmod 2^E .
\]
Thus every multiple of \(2^\lambda\) passes the
dyadic test. For \(0\le t\le 2^{k-p-7}\) both
coordinates fit. The norm starts below the band
and ends above it, since the increase is
\(104X/2^{14}\) and the upper endpoint is below
\(X/2^{31}\). The derivative is below
\(2^{k+p+1}\). As \(L_0>X/2^{63}\), the real
preimage has length greater than \(2^{k-p-64}\).
Even using the largest \(h\) leaves more than
\(2^{27139150}\) dyadic roots in this band.
The odd wheel test is still outstanding on them.
This example concerns a chosen low anchor.

### Almost sure uniqueness after the deep dyadic test

For \(w=25\), with probability greater than
\(1-2^{-214051}\), **no two** distinct triples
\((r,s,\text{row and slot})\) passing the test
through \(2^E\) even have the same \(r\bmod T\).
This uses no prime hypothesis. It does not provide
a way of identifying which low classes have a hit.

Write \(l=k+375,\ E=h+l\). At equal low \(r\),
the low \(s\) also agrees. First compare the same
slot of the same row. Differences take the form
\(T(a,b_1)\), with \(|a|<U_0,\ |b_1|<V_0\).
They have the same finite valuation \(j\) in lift
units since both univariate difference quotients
are odd. Put \(a'=a/2^j,\ b'=b_1/2^j,\ e=E-p-j\).
The first point lies on the fixed low graph modulo
\(2^h\), and
\[
  (4r+1)a'+(48s+9)b'+2T2^j(a'^2+12b'^2)=0\bmod 2^e.
\]
Here \(e\ge h+2\). Modulo \(2^{h+2}\) at most one
\(r\bmod2^h\) works. Indeed subtract two equations.
The graph preserves dyadic distances, so the second
difference has valuation two above the first
whenever the two \(r\)'s differ modulo \(2^h\).
There are \(2^{k-3-h}\) choices for \(s\) in its
fixed residue, then at most \(2^{\max(0,k-e)}\le2^j\)
choices for \(r\) by the full linear condition.
There are \(U_0V_0/2^{2j}\) signed differences at
this \(j\). Each first point requires one value of
the uniform \(l\)-bit low anchor at any fixed slope.
Sum the geometric series and multiply by fewer
than \(2^{23}\) slots. The result is below
\[
       2^{2k-2p-h-359}\le2^{-214052}.
\]

For distinct slots the first point has
\(2^{2k-5-h}\) possibilities on the common low
graph. The second has at most \(U_0V_0\) lifts
with both low coordinates fixed. On different
rows the probability is \(2^{-2l}\) at fixed
slope. In one row fix the difference equation
in the slope word. The slot gap has valuation
at most 21, and this word has \(l-7\) bits.
There are at most \(2^{21}\) compatible words,
then one low anchor per slope. Thus
\(2^{-2l+28}\) covers both cases. Fewer than
\(2^{46}\) ordered slot pairs cost less than
\(2^{-214379}\) in all. The estimate allows
pure slot directions and equal label values.
It refers to the original paired draw only.

### How much changes one position later?

Assume Dirichlet GRH for the rate calculations.
Let \(u=.2811038975/2^{21},\quad
v=.2811039304/2^{21},\ C=.0790194197/2^{42}\),
\(e_0=8.4\cdot10^{-9}/2^{21}\).
For any fixed high words the [translated bounds](prime_norm_wheel_carries.md)
apply on the remaining \(2^{k+375}\) low anchors.
Distinct slots, even under two different translations,
have prime pair upper \(C\) after averaging over
the slope. The frozen first index has fewer than
\(B+nJ\) values, giving endpoint error at most
\(2^{k+29}(B+nJ)/(BJ)<2^{-322}\).
The same-slot pair upper for two different
completions is \(\eta=5.801\cdot10^{-13}\)
by the [gap sieve](prime_norm_prefix_message.md).
All prime factors of the difference of the
two indices are on the wheel.

In each adjacent transition of a row the expected
number of newly marked slots is at least
\(n(u-\eta-e_0)>.56220521\). Credit a prime on
the new side and charge a prime or a false mark
on the old side when the same address persists.
The reverse direction gives at least **1.12441042**
total bit changes in expectation. There are more
than 18,864,475 expected additions over a full row
of transitions. For a fixed nonzero scalar functional
of the field word, use the [live slot count](prime_norm_hidden_window.md)
\(2050800\le I\le2143504\). Credit a prime
singleton on one side, subtract any cross pair
and couple both sides to actual marks. This gives
\[
 \Pr(\text{scalar changes})\ge
    2(Iu-2I(I-1)C-I\eta-Ie_0)>.24442735.
\]
The concave bound attains its minimum at an endpoint.
No independence between neighboring completions
is used.

One specified completion needs one integer quadratic
solve per nonempty line. The whole window uses the
same setup and projection counts, one band or
dyadic solve per nonempty line and all surviving
divisibility tests above. Both solves have polynomial
bit cost in \(k\), with different constants.
An explicit array of both sets of 44-bit replies
takes 369,098,752 bytes. A single query can accumulate
into one word per row. A dense visit to every
slot of every completion at .001 seconds costs
over 8,925 years on its own. The grouped calculation
scatters contributions directly. It does not imply
a cheap recurrence for the next reply.

## Using the completions as candidates

Make the following separate draw, using the same
wheel, \(d,m,c_0,K,J,X\), zero prior exclusions,
and a single low word \(a_0<B\) independent of
\(b<J\). For \(M\le128,\ P=2^w,\ 17\le w\le23\)
take
\[
 \begin{aligned}
 A_*&=m\lceil X/(2^{33}m)\rceil+2^dc_0-1,\\
 s_*&=m(\lfloor X/(2^{34}Mm)\rfloor+b),\\
 N_{ix}&=A_*+m(a_0+Bx)+i s_*,\quad 0\le i<M,\ 0\le x<P.
 \end{aligned}
\]
Every label lies strictly between \(X/2^{33}\)
and \(X/2^{32}\), since \(mK<X/2^{56}\) and
\(MmJ<X/2^{81}\) for all \(M\le128\). The lower endpoint exceeds
\(10^{99999999}\). The step exceeds the full
anchor spread, so all labels are distinct. All
are 31 modulo 96, two at five, three at seven,
and units throughout the wheel. Use the 64-slot
case for the price comparison.

For \(k'=k-16,\ p'=110730938\),
\(3p'=2k'+6\). The centered lengths are now
\(2^{k'-2},2^{k'-3}\). The determinant is again
128 at capacity 64 and the high-valuation
remainder still fits. There are \(T'=2^{p'}\)
setups and fewer than \(1.25T'\) clips. In
the moving-slot proof replace \(X/32\) by
\(X/2^{37}\) and use \(s_*/32-L_0>X/2^{47}\).
Two hits force \(R_2>X/2^{59}>L_0\).
The uniform affine census is at most
\((1+2^{-864900})T'/128\) at 64 slots. To stay
inside the proven precision range, refine each
congruence through \(2^{2p'+2}\) into \(2^{16}\)
congruences modulo \(2^{2\cdot110730947}\) and
sum the uniform errors for the shorter rectangle.
The same dyadic chunk bound applies with \(p'\).
There are **65,536** times fewer initial classes
than the paired pass. Part of this comes from
the shorter real interval. This is a count of
classes, with no measured time ratio.

### Marginals and second moments

Apply the [two-endpoint GRH bound](quadratic_line_radius_strip_grh.md)
as in the [fixed wheel](prime_norm_prefix.md).
For each fixed completion and slope we retain \(B\)
consecutive anchor indices. The single count error
is at most \(2^{k+29}/B\le2^{-348}\).
For \(i\ne j\), freeze the first translated index.
There are at most \(B+MJ\) choices, and the second
step \(m(j-i)\) has just the same prime support.
The second error is at most
\(2^{k+29}(B+MJ)/(BJ)<2^{-338}\).
With \(v_*=(.03240017066179(H-33)\log 2)^{-1}\),
the [wheel bounds](prime_norm_split.md) give
single lower \(u\) and cross-slot pair upper
\(C_*=v_*^2+2^{-180}\). For the same slot and
different completions the sieve at \(2^{83048000}\)
gives
\[
 \eta_*=\frac{2(1+2^{-700})}
 {(.03240017066179\cdot83048000\log 2)^2}.
\]
Use \(Q_{\rm sieve}^2/B\le2^{-797}\) and the
fact that every nonzero completion gap has prime
support contained in the wheel.

For the [ordinary norm mark](prime_row_lambert.md)
a false positive requires \(pf^2,\ f>2^{25}\).
The usual split at \(2^{128}\) gives per-position
upper \(e_*=v_*(H-33)/((H-289)2^{25})+2^{-127}<e_0\).
Indeed the small-cofactor endpoint errors sum
to at most \(2^{k+29}(1+128\log 2)/B\).
The larger tail costs at most \(2^{-128}+2^k/B\).
For fixed slope and completion the odd cofactor
\((N+1)/2^d\) is uniform modulo \(2^d\) on the
odd residues. The [distance screen](prime_cube_certificate.md)
at \(2^{H-2d}\) therefore costs below \(2^{-60}\)
even over \(2^{30}\) positions, since
\(3d-H\ge641047\). There are more than
\(2^{k+377-w}\) proof-eligible prime low words
per slot, completion and slope under Dirichlet GRH.

Let \(Z\) count prime positions. With \(N=MP\)
put
\[
 \mu=Nu,\qquad F_2=N((P-1)\eta_*+(N-P)C_*).
\]
These bound \(E Z\) below and \(E[Z(Z-1)]\)
above respectively. For any integer \(r\ge1\)
the pointwise minorant \(Z(2r+1-Z)/(r(r+1))\)
of occupancy is exact at \(0,r,r+1\), because
two consecutive integers have nonnegative product.
The best integer here has
\(r-1\le F_2/\mu\le r\). Select the first set
bit of the completed parity bitmap. Charging
every false mark, distance and .002002 execution
loss gives
\[
     \Pr(\text{success})\ge
     \frac{2r\mu-F_2}{r(r+1)}-Ne_*-2^{-60}-.002002
\]
conditional on correct acquisition within the
available schedule. The empirical reader error
and its calendar cost are open.

| Slots | Window bits | \(\mu\) | \(F_2\) upper rounded up | \(r\) | Net floor |
|---:|---:|---:|---:|---:|---:|
| 32 | 20 | 4.49766236 | 39.825868 | 9 | .45502069 |
| 64 | 17 | 1.12441559 | 1.876710 | 2 | .43482343 |
| 64 | 18 | 2.24883118 | 7.506848 | 4 | .52218801 |
| 64 | 19 | 4.49766236 | 30.027411 | 7 | .58620969 |
| 64 | 20 | 8.99532472 | 120.109681 | 14 | .62542350 |
| 64 | 21 | 17.99064944 | 480.438798 | 27 | .64754279 |

At widths 17 through 23 the first slot counts
certified by this formula are 88, 60, 46, 39,
35, 34 and 33 respectively. For the original
64-slot test, reducing the window by one bit
from 19 still clears .50. An extra .002 reader
loss leaves .52018801 and .58420969 respectively
at 18 and 19 bits.

### Two competing laws

The independent prime-researcher proposed using
a full \(2^{23}\) window with a different low
word at every index. Take \(B=K/2^{23}\),
\(a_0<B,\ b<B/(2\cdot2^{23})\) independently
uniform. Use \(a_0+j(B+\sigma b)\) as the raw
anchor, with sign positive below the midpoint
of \(a_0\), negative above. Every index has
high bits \(j\). The low part stays in \([0,B)\).
At each sign, the first word covers \(B/2\)
anchors and freezing a first index leaves at
most \(B\) possible values across the slope draw.
The second step \(m(j-i)\) retains full wheel
support, and the second error is below \(2^{-322}\).
With the original \(X/2^{27}\) origin, the
[one-progression moments](prime_norm_half_lottery_window.md)
give the minorant \(Z(4-Z)/4\) for counts one
through three, yielding gross
\((12\cdot.2811038975-16\cdot.0790194197)/4
>.52723401\). Three odd power sums at exponents
1, 3 and 5 in the binary field of degree 23,
plus parity, distinguish supports through three,
including address zero. Indeed two such supports
with equal answers give at most six nonzero
coefficients on distinct field points after
taking the symmetric difference. Squaring supplies
moments two and four, so the first six moments
vanish, contradicting the Vandermonde determinant
unless the difference is empty. Here the random
slope enters the low secants. The common-window
saving does not follow for this progression.

For truly fixed high completions with **independent**
low anchors, remove the slot coordinate entirely.
Keep the shorter interval and the same wheel.
With \(Z\) the count per window, put
\(\beta=30.865/(83048000\cdot.69314718)\).
For \(s=2,3,4\) the [additive sieve](prime_norm_hidden_window.md)
gives \(E\binom Zs\le B_s=(1+2^{-700})(P)_s\beta^s\),
where the falling factorial includes exactly \(s\)
factors. Each tuple has \(s\) distinct forbidden
residues outside the wheel. The unrestricted
harmonic sum over \(s\) factors of product at
most the sieve level gives \(\log^s(Q_{\rm sieve})/s!\)
by integration, and removing wheel primes costs
at most \(30.865^s\). Group by radical and use
\((p/(p-1))^s-1\le s/(p-s)\). This proves the
bound at the shorter interval as well.

For \(t\ge s-1\) the consecutive difference of
\(z-\binom zs/\binom t{s-1}\) changes sign at
\(t\), with maximum \((t+1)(s-1)/s\).
Thus the per-window occupancy lower and net
bound for \(b_0\) independent windows are
\[
 a=\frac{s(Pu-B_s/\binom t{s-1})}{(t+1)(s-1)},\qquad
 1-(1-a)^{b_0}-b_0P e_0-.002002-2^{-60}.
\]
Deterministic shared geometry does not correlate
independently sampled low words. Accidental equality
of the words is included. Use the first marked
position on the first nonempty bitmap.

| Bits | \(s,t\) | Windows | Positions | Net floor |
|---:|---:|---:|---:|---:|
| 16 | 2,1 | 92 | 6,029,312 | .50002654 |
| 17 | 2,1 | 55 | 7,208,960 | .50095218 |
| 18 | 2,2 | 42 | 11,010,048 | .50797402 |
| 19 | 3,2 | 29 | 15,204,352 | .50408553 |
| 22 | 4,12 | 15 | 62,914,560 | .50252594 |

At each displayed order and pivot one fewer
window misses .50 under this certificate. These
rows assume exact bitmaps with no additional
per-bitmap loss. Use \(p''=110730934\), so
\(3p''>2k'-7\). Each low class now has just
two spatial lift coordinates. The rectangle
area is below the lattice determinant, so a
nondegenerate triangle is impossible. Use
[endpoint counts](prime_norm_lines.md) and
bisection to find the first two distinct members
if they exist. Their difference is primitive
**in the congruence lattice** by consecutiveness.
Use the fixed-slot calculation above. There are
\(2^{p''}\) shared low inversions, with a separate
offset and endpoint search for every independent
window. For the chunk bound the same uniform
census applies by refining through
\(2^{2\cdot110730947}\). A shorter first scan
still leaves the offset work for every window.

## Costs, replay and decision

For the 64-slot, 18- and 19-bit designs use
40 seconds for the two input words, 4 seconds for
handoffs, three setup hours, 75 reserve days and
four actions per position at .001 seconds each
for preparation, visits, bitmap output and scan.
The bitmap sizes are 2 and 4 MiB. A [trace-three
proof and independent signed replay](prime_cube_compact.md)
each use \(2b+z\) squares and \(3b+z\) linear
steps at \(b=H-32-d-1,\ z=d-2\), hence at most
553,440,983 and 774,689,161 respectively.
At .0066899224 seconds per T4 square and zero
to .001 per linear step this leaves **16,023,714–
17,573,092 seconds** at 18 bits, **15,956,605–
17,505,983** at 19. The 15 independent 22-bit
windows at 20 seconds per input and two per
handoff leave 15,838,878–17,388,257 seconds
with the same four-action charge. These are
deadlines for everything else including wheel
generation, class construction, reductions,
all line and remainder checks, communication,
bitmap updates and retries. They assume the
extrapolated rates. No described evaluator fits.

For the original two rows queried at just the
sampled completions, the [previous schedule](prime_norm_cyclic_guards.md)
retains .57910896 with exact timely replies and
16,082,413–17,631,792 seconds available. That
schedule pays for the original two rows of visits.
A full hypothetical window would need its own
output charges. The [direct estimate](prime_near_stream_order.md)
is still 138,830–159,129 years at 50% under
independence, or [150,971–173,427 years](prime_near_affine_trials.md)
under global density with arbitrary clustering.
No approach here proves an actual qualifying
integer under the [EFF rules](https://www.eff.org/awards/coop/rules).

Run [the replay](prime_norm_window_batch.py) with
the [offline single-thread command](prime_near_stream_order.md)
using this filename and no arguments. The final
replay used 7,600 shared reductions, 1,412 clips,
825 nonempty lines and 1,015 affine members.
All 120 hits including 71 at positive window
indices and 18 interior hits agreed with the
direct table. All 280 masks and 48 applicable
positive counts passed. Adjacent miniature
masks changed 43 bits in total. Omitting the
remainder admitted 501 wrong hits. Dropping
the secant bit would lose 66 actual hits.
There were 214 pure slot lines. The deliberately
wide toy bands required over two checks on
30 lines. Separately 380 cases with one hit
and 36 with two passed the narrow real bound.

All 4,800 band and 4,680 primitive dyadic checks
passed. There were 240 cases with more than two
dyadic arguments. The independent prime-researcher
found 585 primitive valuation-one panels violating
the originally proposed unchunked bound, with
all 3,900 shortened intervals passing. The local
collision tests covered 108 displacements, 24
even and four occupied, plus 82,880 slope residues.
Independence failed in 103 of the 105 slope
panels. The 510 bitmap selections, seven slot
thresholds and five independent counts passed.
Three low-priority M4 runs including the failed
18-bit threshold prediction used .92 CPU seconds,
1.02 summed wall seconds and 74,645,504 bytes
peak RSS. Agent checks separate. No GPU, cloud,
target labels or primality runs were needed.
