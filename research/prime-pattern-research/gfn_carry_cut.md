# Spatial transfer for the tripling permutation

## Protocol · December 21, 2026

In the [rotation trace](gfn_rotation_trace.md) a direct
diagonal uses only ten low bits of a powered cycle length.
Try to obtain it by composing the digit transfer for
tripling, compressing each resulting permutation before
the next product. A single update needs three carry
values. Could a choice of how to group the digits keep
the intermediate ranks small?

* Use \(N=B^L+1\), even B coprime to three, L dyadic.
  Represent both x and its image by the L digits of the
  least positive representative minus one. Study exact
  tensor cuts over any field, including binary. Allow
  arbitrary B-rotations, inverses and composition of
  any two previous steps. Prove an exact formula or
  lower bound at a paired half cut. Include a separate
  arithmetic bound for any input and output digit sets
  with between one and two thirds of the inputs on
  each side. Allow layouts to vary at every step.
  Require a rank beyond \(2^{600}\) at some intermediate
  for the actual physical powers. Distinguish retaining
  intermediate permutations from computing only a trace.
* Before testing, predict a paired rank \((m+n-1)^2\)
  for multiplication by \(m/n\) with positive coprime
  \(mn\le B^{L/2}\), both units. For all units at
  half-radix X from 2 through 32, verify the exact
  common-residue count and the bound
  \(X^2/\lceil X/\lambda\rceil^2\) from shortest
  lattice length. Test the proposed stronger bound
  \(\lambda^2\) known to fail at X=8 and multiplier 18.
  Reproduce ranks by binary elimination through X=12.
  Check the aligned power bound at every rotation on
  small dyadic powers.
* Verify the arbitrary-cut argument by ranks of the
  literal maps for B=2 at L=4 and 8, B=4 at L=4, all
  eligible cuts and all powers of three with
  \(1\le\lfloor\log_B m\rfloor\le L/2-1\). Compare
  actual high and low window injection. For channels
  through a single digit test all residues modulo
  \(B^2\) coprime to B at even B through 128, including
  the two near-zero cases, both allowed carries and
  a deliberately wrong input pair. Check multi-channel
  injections directly on smaller words, including
  noncontiguous cuts, and physical numerical margins.
  One low-priority local thread. No ranking, sieving,
  target-sized powering, cloud or accelerator work.

### Refinement before the first run

A second argument uses one multiplier in the interval
\([B^{52}, B^{104})\). Try the stronger **\(2^{1026}\)**
floor on the physical grid. Take all cyclic changes of
side in the input subset. For many changes, try allowing
channels in both directions in a single permutation minor,
as suggested by a prime-researcher. For few changes, compare
the longest runs with translated windows. Use B at least
four when testing two interior carries. At B two test the
window count alone. For the longer channel controls fix
B=4, 8 and 10, L=32, with every multiplier \(3^n\) of
one through four high radix digits. Use alternating,
period-four and two-block inputs and four differently
aligned output sets. Check all crossings of a proposed
minor by direct multiplication modulo the actual N,
and complementary rotations by individual digits.

### Masked calculation before the additional checks

The full map passed the first complete run. Test the
stronger claim that **any subset** of at least \(2^{-26}\)
of the inputs at a gate with \(B^{38}\le m<B^{76}\)
still forces rank above \(2^{725}\) across every balanced
cut, even with arbitrary nonzero weights. This includes
the short prefix used to calculate the trace. Compare two
choices per active digit spaced by half a radix, fixing its
lower residue uniformly. Test the sufficient carry interval
and its measure for B from 4 through 32, all powers of three
at least B and below \(B^3\) with B coprime to three.
Exhaust all word contexts for \(B=4,L=8,m=9\) at a
crossing in each direction. Test arbitrary deletions by
counting total admissible entries of the resulting permutation
minors. Include blocks crossing a wrap. Check exact physical
inequalities at both endpoints and all intervening t.
No credit for a full-map obstruction against a method
which uses only diagonal entries.

## Results for the actual grid

Use \(L=2^{23},\ 16\cdot52097788600\le B<2^{40}\) from
the [shift-four inventory](gfn_shift_four.md). Let \(T\)
denote tripling on the nonzero residues modulo \(N=1+B^L\).
A transfer for \(T^n\) is its zero-one graph in the input
and output digits, one digit of radix B per coordinate.
The rank across a partition means ordinary matrix rank
when the coordinates on the first side index rows and
the others index columns. Any sum of separated products
across this cut needs at least that many products.

* In a composition chain from T to the powers used in the
  [trace](gfn_rotation_trace.md#the-certificate), there
  is an intermediate of rank at least **\(2^{1026}\)**
  across every cut balancing the inputs between a third
  and two thirds. The output partition is arbitrary.
  A gate may have its own new layout, including rotations.
* At a possibly different gate even retaining **any
  \(2^{-26}\) fraction** of graph entries, with arbitrary
  nonzero values, requires rank above **\(2^{725}\)**.
  The short prefix has at least this density. So does
  one representative per rotation orbit.
* With paired contiguous halves, even free realignment
  by any rotation admits a stronger bound of
  \(B^{L/2}>2^{163577856}\) on the full graph at a later
  intermediate.

These are exact lower bounds over every field, with no
assumption on primality or order at the candidate. A tree
of degree at most three connecting the digit indices has
an edge with a balanced input partition. Walk toward a
branch with more than half the input leaves until none
exists. The heaviest remaining branch has at least a third.
Consequently even changing the tree at each gate cannot
keep every internal index small. These results concern
explicit intermediate permutation tensors with whole
radix digits. They leave open a circuit manipulating a
compact multiplier or contracting the scalar directly.

### Selecting an intermediate

Allow signed exponents, addition or subtraction of any
two available exponents, inversion and free multiplication
by \(B^j\). Track the formal exponent of three. At the
first step with \(3^{|n|}\ge B^g\), the multiplier
\(m=3^{|n|}\) satisfies \(B^g\le m<B^{2g}\). Indeed both
operands were smaller than the threshold in absolute
exponent. The target exponents \(P/(Ae)\) and \(P/e\)
from the trace exceed every crossing used here. A rotation
permutes digit positions and complements some digits.
Inversion transposes the graph. We can prove the result
for the positive m and allow the corresponding arbitrary
digit relabelings.

Write S and U for the sets of input and output digits
on the row side. A bijective graph with all entries
present has rank at least \(B^{||S|-|U||}\). Indeed, fix
the input digits on one side. The \(B^{|S|}\) row inputs
with the column inputs fixed give at least
\(B^{|S|-|U|}\) different column outputs by injectivity.
Keeping one per output gives a permutation minor since
the combined input decides the entire output. Interchange
the two sides for the other inequality. With an arbitrary
retained density \(\eta\), choose fixed digits for which
at least that density remains. This gives the same lower
bound times \(\eta\), also with weights. Thus after
transposition it suffices to allow the smaller of S and
its complement to have at least \(L/3-26\) digits. Any
larger imbalance between input and output counts already
gives the asserted bounds.

## Few changes of side

Let \(t=\lfloor\log_B m\rfloor\). For a cyclic interval I
of h consecutive digits, \(1\le h\le L/2\), write
\(s(I)=|S\cap I|\) and \(a(I)=|U\cap I|\).
For the full graph the rank r satisfies
\[
 r\ge B^{|s(I)-a(I)|},\qquad
 r\ge B^{|s(I)-a(I+t)|-1}.
\]
Rotate I to the low end and fix all other input digits of
\(x-1\) to zero. There is no wrap since \(h+t+1\le L\).
The low h digits of \(mx-1\) determine the input since
m is coprime to B. The h+1 digits starting at t also
determine it since \(B^t\le m<B^{t+1}\). In the shifted
h digits without the extra position at most B choices
can coincide.

For either observation keep the input on the column
side fixed and vary the \(s(I)\) row-side input digits.
If the observed output has a row-side digits, at least
\(B^{s(I)-a}\) distinct column words occur for the low
observation. For the high one lose at most a factor B.
Swapping row and column sides proves both inequalities
by the same minor construction as above.

For an arbitrary retained set of density \(\eta\) multiply
each lower bound by \(\eta/2\). Fix exterior digits and
the opposite input digits by averaging. Across the varying
low interval, \(\lfloor mx/N\rfloor\) takes at most two
values since \(mB^h<N\). Keep the larger class. With
this wrap fixed, the low observation is still injective.
The high h+1 digits are injective too. The floors after
division by \(B^t\) increase by at least one at each
successive low input. Across the entire interval their
spread is at most
\(\lceil m(B^h-1)/B^t\rceil<B^{h+1}\).
The minor argument needs only one distinct output per
retained input and is unaffected by the values of the
nonzero entries.

Consider two t-windows starting h apart, choosing the
shorter direction on the circle. Their count difference
is \(s(I)-s(I+t)\) where I runs between the starts. This
follows by subtracting the counts on the two overlapping
or disjoint unions. Comparing both counts with \(a(I+t)\)
shows that a discrepancy of g forces an integer exponent
at least \(\lceil(g-1)/2\rceil\) in one rank bound.

Let b count cyclic changes of membership in S. There are
\(b/2\) runs of each color. At \(g=52,\ 52\le t\le103\),
if \(b<2L/154\) each longest run exceeds 51 and their
lengths add to more than 154, by averaging the two colors
separately. Two t-windows covering as much as possible
of these respective runs differ in count by at least
\(\min(t,52,155-t)=52\). Thus \(r\ge B^{26}>2^{1029}\).

At \(g=38,\ 38\le t\le75\), if \(b<2L/112\) the
corresponding lengths are at least 38 and sum to at
least 113. The same reasoning gives
\(r\ge\eta B^{19}/2>2^{725}\) when \(\eta\ge2^{-26}\).

## Many changes of side

For each change between positions \(p-1,p\) in S, select
output digit p and one input digit on the opposite side
of the cut. Use input p if possible, otherwise \(p-1\).
Only positions from \(p-t-2\) through p will be used
for this choice. Discard a short initial and final strip
and select positions greedily in increasing order with
disjoint windows. Each selection consumes at most \(t+3\)
available positions including itself.

### A permutation minor in either direction

First take all inputs and \(g=52\). Use
\(t+2\le p\le L-t-2\), fixing the top \(t+1\) input digits
to zero so \(mx<N\). Multiplication of the digits of
\(x-1\) by m starts with carry \(m-1\) and every carry
is between zero and \(m-1\). For a source at p use
input 0 or 1. The output digit changes by m modulo B.

For a source at \(p-1\), fix digit p and use the preceding
\(t+1\) digits as a guard. With \(D=B^{t+1}\), choose
their word value
\[
                 v=\lceil (B/2-1)D/m\rceil .
\]
The carry into \(p-1\) is \(\lfloor(mv+c)/D\rfloor\),
where \(0\le c<m<D\). Thus it is \(B/2-1\) or \(B/2\),
both interior at B at least four. Write this carry as z.
If \(\lfloor m/B\rfloor\bmod B\) is neither zero nor
\(B-1\), the source choices 0 and 1 change the next
digit since the quotient changes by \(\lfloor m/B\rfloor\)
or one more. Otherwise \(m=\pm h\bmod B^2\) with
\(1\le h<B\). Use 0 and \(B-1\). For the positive
case the change modulo B is
\(h+\lfloor(z-h)/B\rfloor\), between one and \(B-1\).
For the negative case it is
\(-h+\lfloor(z+h)/B\rfloor\), between \(1-B\) and −1.

Each binary choice changes an input digit and a designated
opposite output. All choices together yield a permutation
minor even with mixed directions. For two assignments take
the earliest differing choice. Earlier inputs agree, so
its two output responses differ. Both rows and columns
therefore differ. In a crossed entry the source digit and
the required output come from opposite assignments. The
earlier inputs agree and later inputs cannot affect this
digit. Hence neither crossed entry is possible. This
last observation permits using every chosen position.

Since \(b\ge2L/154\), at least
\[
        \left\lceil\frac{b-2t-3}{t+3}\right\rceil
             \ \ge\ 1026
\]
independent choices survive. This proves the full-map
bound across all the cuts.

### An arbitrary mask of retained entries

At \(g=38\), use \(t+2\le p\le L-t-3\), so there are
at least \(\lceil(b-2t-4)/(t+3)\rceil\ge1919\) positions
if \(b\ge2L/112\). Draw a uniform input word. Leave only
the upper-half choice free at each selected source,
fixing the residue modulo \(B/2\). The rest of the word,
including all \(t+2\) high digits, stays fixed. All
completions are equiprobable.

The high digits alone fix \(\lfloor mx/N\rfloor\) except
on input blocks of total probability at most \(m/B^{t+2}
<1/B\). There are fewer than m wrap boundaries and each
lies in at most one block interior. For the other contexts
start multiplication with the fixed carry \(m-1-\lfloor
mx/N\rfloor\) in the legal range. A source at p always
changes its own output, since m is odd.

For an earlier source with lower choice z, changing the
digit from z to \(z+B/2\) shifts the next digit by
\[
        \lfloor m/2\rfloor+
        [(mz+c_{\rm in})\bmod B\ge B/2]\pmod B .
\]
At most one of the two values vanishes. A guard value v
gives incoming carry \(\lfloor mv/D\rfloor\) or one more.
For every z there is a circular interval of at least
\(B/2-1\) residues of \(\lfloor mv/D\rfloor\bmod B\)
guaranteeing a nonzero response at both carries. Among the
m possible integer carry values at least
\(\lfloor m/B\rfloor-1\) complete intervals of this
length occur. Thus a uniform guard succeeds with probability
at least
\[
   (\lfloor m/B\rfloor-1)
       \left(\frac{B/2-1}{m}-\frac1D\right)
   \ \ge\ (1-2/B^{37})(1/2-2/B)>.49 .
\]
The guards and source residues use disjoint digits across
positions. Success of these sufficient conditions is
independent before discarding any wraps.

Given q good positions, further fix the other source
choices. Every retained entry in the resulting subcube
belongs to a single permutation minor by the earliest
difference argument. The number of retained entries
is therefore at most r. Averaging, with the wrap cost
added separately, gives
\[
        \eta\le 1/B+r\,\mathbb E[2^{-q}]
             \le 1/B+r(.755)^{1919}.
\]
Since \(.755^5<1/4\), the many-change case also gives
\(r>2^{725}\). This permits an arbitrary selection on
the actual digit graph, with no independence assumption
on the mask. A prefix restriction or the choice of one
representative per rotation orbit at this gate is covered.
A quotient in which the output rotation itself varies
with the input would require a different proof.

## Exact paired half ranks and free rotations

Write \(X=B^{L/2}\), so \(N=X^2+1\). For any multiplier
C invertible modulo N group each pair of low words into
a row and each pair of high words into a column. Write
\[
 x=a+Xb,\qquad y=c+Xd,\qquad
 1\le a,c\le X,\quad 0\le b,d<X .
\]
Then \(y=Cx\bmod N\) exactly when
\(Ca-c=X(d-Cb)\bmod N\). Each common residue gives a
disjoint nonempty rectangular block of ones, so the rank
is the number of common residues over any field. This
argument extends to arbitrary digit sets by splitting the
linear congruence into its two sides.

Let \(\lambda\) be the least positive max-norm of a
nonzero integer pair \((u,v)\) satisfying \(Cu=v\bmod N\).
The \((X+1)^2>N\) points in the closed square of side X
give \(\lambda\le X\) by pigeonhole. The solutions of a
fixed residue on either side of the matrix are collinear.
Indeed, differences of three solutions have determinant a
multiple of N. Inside a square of side \(X-1\) the absolute
determinant is at most \((X-1)^2\), by maximizing separately
over each point at corners. Thus every block has at most
\(\lceil X/\lambda\rceil\) rows and as many columns, by
spacing along the line. There are \(X^2\) graph entries,
so
\[
              r\ge X^2/\lceil X/\lambda\rceil^2 .
\]
At \(X=8,C=18\) we get \(\lambda=7,r=48\), violating
the stronger proposed \(\lambda^2\) floor.

### Exact small rational case

For \(C=m/n\bmod N\) with m,n positive coprime units
and \(mn\le X\), the rank is exactly **\((m+n-1)^2\)**.
For a pair of words let \(q=(mx-ny)/N\), and let t be the
same quotient after rotating both words by X, which sends
x to \(Xa-b\) and y to \(Xc-d\). Both are integers from
\(1-n\) to \(m-1\). The two digit equations are
\[
             ma-nc=Xt+q,\qquad mb-nd=Xq-t .
\]
Adding \(m-n\) to both sides of the second equation puts
it in the same form since \(m-n-t\) belongs to the same
range. Distinct pairs give distinct \(Xt+q\bmod N\)
because \(m+n-1\le mn\le X\).

To realize any \(p=Xt+q\ge0\), set \(J=mX-p-n\). Then
\(J\ge X-m-n+1\ge mn-m-n+1\). Choose
\(0\le v<m\) with \(nv=J\bmod m\). The multiple
\(J-nv\) of m is at least \(1-m\), hence nonnegative.
Take \(c=1+v\) and \(a=X-(J-nv)/m\). Both are in the
permitted range and solve the equation. For negative p
exchange m,n and negate the target. Thus every carry pair
occurs. In particular the rank grows as \(9^n\) for the
ordinary unrotated iterate \(3^n\le X\).

### A rotation cannot keep all these ranks small

At the first crossing \(m=3^{|n|}>Y=B^{L/4}\) we have
\(m<Y^2=X\). Invert if needed and absorb the sign by
reflection. The multiplier is \(C=md\bmod N\) with
\(d=B^j,\ 0\le j<L\). Suppose \(mdu-v=qN\) where
\(0<|u|,|v|\le Y\). When \(d\le Y\),
\(|mdu-v|\le(Y^2-1)Y^2+Y<N\), so \(q=0\), impossible
since \(m>Y\). When \(d>Y\) we have \(d\ge 2Y\) and
\(|q|<d/Y\) by the same inequality before division.
But \(q+v=0\bmod d\) and \(|q|+|v|<d\) for physical Y.
Thus \(q=-v\) and \(mu=-v(N-1)/d\). Coprimality of m
and B gives \(m\mid v\), again impossible. The shortest
length therefore exceeds Y, so \(\lceil X/\lambda\rceil
\le Y\) and \(r\ge X\), even at composite N.

## Checks, limits and pricing

The [replay](gfn_carry_cut.py) counted 7,756 paired
multipliers, 452 direct binary eliminations and 909
small rational cases. The rounded bound held throughout.
Omitting the ceiling failed 122 times. All 240 aligned
height cases passed. An independent prime-researcher
checked the collinearity argument, proved the rational
case and strengthened the rotation bound. The separate
7,572-case calculation also found the X=8 counterexample.

All 93,376 arbitrary cuts and 96 additional eliminations
agreed with the window bound. The check of a single
digit covered 292,080 cases. A constant use of 0 and
1 as the source pair failed 3,388 times. Direct
multiplication checked 711,504 entries of 252 permutation
minors through seven bits. The masked experiment checked
4,055,928 guard and source contexts at 50 multipliers.
At \(B=4,L=8,m=9\) it checked 71,680 independent pairs
under both cut directions, 32 mask tests and 8,192 words
in blocks with ambiguous wrap.

The first paired run caught inconsistent lengths of the
two residue arrays. Both arrays now have N entries. The
next run found a small endpoint exception with the original
guard targeting \(B/2,B/2+1\). At B four, multiplier
15 modulo 16 and carry three the pair fails. Moving the
target down one handles B four too. The final runs
included all earlier controls and retained that failure
as a negative test.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_carry_cut.py
~~~

Four low-priority M4 runs used 2.11 CPU / 2.21 wall
seconds together, peak RSS 52,559,872 bytes. The
independent paired check used 1.39 CPU seconds and about
16.2 MB peak memory. The independent review also checked
the arbitrary layouts, mixed-direction minors and density
extension. No target powers, labels, GPU or cloud use.

This rules out storing these intermediate transfers even
at one bit per independent entry. A direct calculation
of a trace can discard most of a map or avoid constructing
it entirely. No production work is removed. Credit **0%**,
**1.0000×**, retaining the [pooled estimate](gfn_sign_pairs.md#repricing-after-the-44-bit-census)
of 111,472.349 T4-years at about 50% with the same supply,
density, higher-lift, fault, screening, proof and replay
assumptions. The [carry-period argument](gfn_carry_period.md)
addresses linear time sequences instead. A next experiment
should evaluate just the correlations of the phase mask,
testing their information content before pricing any
large powers.
