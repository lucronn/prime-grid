# One shifted coefficient and exact angular intervals for the Gaussian rows

## Protocol · 2026-12-20

Keep the [three rows](prime_norm_window_turns.md), TF25, zero prior
exclusions, both flag and field code, and the deterministic proof
with replay. Test the effect of cancelling all unwanted aliases
at the actual requested residue before any pointwise clipping.
Allow arbitrary scalar corrections for each of the \(4n\) clipped
levels, including all partial upper levels. Let coefficients vary
with spacing, even after discarding inputs with a common divisor.
Try the independent reviewers' polynomial elimination on this
system. Seek an exceptional fraction below \(2^{-400}\) for a
relation involving even one complete level under Dirichlet GRH.
Check that at the lower endpoint the prime witnesses still fit.
Test exact binary ranks on finite sequences, mixtures with upper
levels and changing supports. Require controls that fail with
too few slopes or an incomplete sample of the anchors.

For a constructive alternative change the coordinates of the
two unary series. Use ordinary Gaussian representations at
angles in \((0,\pi/4)\). Reflect successive endpoints across
directions of split primes in the wheel to give adjacent
symmetric intervals. Include a final interval centered at
\(\pi/4\). Test a unit interval at zero where needed. Aim at
less than 2,000 intervals per row with multiplier below \(2^{25}\).
Prove exact coverage with integer arithmetic at the physical
widths. Compare always taking the farthest permitted center
with taking cheaper small multipliers. At each multiplier \(p\)
read one coefficient modulo \(pS\). Keep \(t^2<pS\) fixed on
the short axis, and try obtaining the exact position and
angular condition from the long axis alone. Allow dependence
on the start and spacing of the row. Compare with the
[approximate angle grid](prime_row_unwrap.md) and the
\(2n\) pointwise products. Charge the increased periods and
all input generation. Count the terms still needed for an
explicit implementation and test how small the cost can get
even if the directions are optimized.

On small examples compare to positive square counts and
independently enumerate both lifts of every source. Check
the two endpoint coordinates, prime and composite sources,
multiplicities, absent and repeated answers, tags at both ends,
aliases of both signs and the last partial interval. Test a
missing angle condition, an undersized period and a multiplier
meeting a source prime. Exercise the actual three-branch selector
and its independent proof replay. Reject any incorrect identity.
Use low-priority offline CPU controls only. No target powers,
prediction holdouts, accelerator or cloud expenditure. Count
product calls separately from wall-clock improvement.

### Packing and approximate cancellation before the first main run

Test two ways to remove the multiplier in a single product. One
reviewer suggested coding disagreements by opposite square classes
at inert wheel primes. Another way extends the [local residue
packing](prime_norm_half_lottery_packed_residues.md). Use the exact
number of compatible residues on both axes, including the case
where a multiplier is also a wheel prime. Try putting different
periods and all angular intervals into disjoint index intervals.
Check equality of the entire integer multiplicity at each address,
then the actual tags. Measure the width cost of these intervals
versus keeping the real comparison in the original coordinates.
Include a test for an approximate reader that omits complete lower
aliases, leaving the upper treatment exact. Test for cancellation
on the whole sum, independent of pointwise site counts.

### After the angular tests

All four exact coverings worked, but the uncompressed periods
were larger in sum than those of the old masks. Try using the
inert disagreement test directly on the original symmetric
squares. Give all \(2n\) bins different equal-weight binary
codes at 26 primes congruent to three modulo eight. Replace
the expanded paired intervals by the dyadic prefix basis of
a Fenwick tree. Target exactly \(2n\) basis elements, logarithmic
replication of each input, and one coefficient modulo \(S/8\)
for the flag or code, with both unary lists fixed before either
random word. Require a packing error of zero. Bound the total
nonzeros of *any* separated pointwise factorization on the
existing reachable submatrix using interleaved triangular
minors at the successive low bits. Test cancellation of repeated
prefixes, scaled physical boundaries, guard collisions with
one test removed and the price of preparing even one surviving
input. No timing claim from counting projected products.

### After the first shifted products

The full small products agreed. Deleting the test at 43 did
not change an answer on that sample. Include 11 and 19 among the
deletion controls. For any fixed physical spacing, count the
sparse support **after** all cancellations between different
shifted nodes in either unary input. Try bounding the number
of colliding square differences by an elementary divisor bound
uniformly over every shift difference and every possible wrap.
Check degeneracies at equal roots, repeated nodes and a zero
shift. Compare this to an adversarial choice of the shift lifts
and the effect of retaining only a short segment of either list.

### Full local projections

At a prime \(q=3\bmod8\), require both the square and its
complement in two to be squares, as any true pair must be.
An independent reviewer observed that this should reject *both*
signs of the shifted mismatch, saving three guard primes. Test
ordinary binary node numbers on the same rows and on a shorter
wheel. Require a control failure with only the unit restriction.
Extend the sparse support lower bound to both inputs even after
every compatible local partner check at the full wheel. Compare
the exact total number of incidences to the strengthened lower
bound from both directions of each interleaved cut.

## Outcome

There is **one cyclic coefficient per answer** with fixed unary
inputs at the original draw. A flag is a binary coefficient. A
position code is a coefficient over the same degree-21 or degree-22
field as before. At most three such coefficients are requested.
A rectangular array of magnitudes, an angular approximation and a
separate coefficient for each bin are all avoidable. The remaining
operation has two extremely long inputs. Even after the entire
common wheel and all cancellations within each input, **each
has more than \(2^{164032710}\) nonzero terms** at every legal
spacing. Explicit input generation fails the calendar.

### Parameters and interpretation

Use the notation of [the three-row draw](prime_norm_window_turns.md).
Write \(A=o+ma\), \(S=m\Delta\), \(N_j=A+jS\),
\(m=8\cdot3^{69863450}W\), \(W=\prod_{5\le q\le2^{25}}q\)
over primes, \(Y=8\cdot3^{209590327}\).
The widths are \(n=2^d-1\) with \(d=22,21,21\).
Take \(K=2^{172000000}\), \(B=K/2^{66}\),
\(Z=(2^{22}-1)(2^{21}-1)\), independent uniform
\(0\le a<K,\ 0\le b<B\) in each row, and
\[
 A=m(\lceil Y/m\rceil+K+a)+c,\qquad
 \Delta=1+Z(\lceil Y/(nmZ)\rceil+b).
\]
Here \(0<c<m\) is five modulo eight, two modulo seven and one
modulo \(3^{69863450}W/7\). In particular \(N_j=13\bmod24\).
We have \(0<nS-Y<.51mK,\ mK<2^{-450000}Y\).
The wanted levels are exactly \(0\le j<n\).
For a matching pair of positive squares \(x=u^2,\ y=v^2\)
require \(x=1,\ y=9\bmod16,\ x,y<4Y\), with three dividing
neither root, and \(x+y=2A\bmod 2S\).
Define \(L_j\) as the full parity of such pairs with sum \(2N_j\)
before the real gate. Levels run from \(-n\) through \(3n-1\).
For \(j<n\) these are complete representations, equivalent to
the parity of positive \(r^2+4t^2=N_j\) by taking
\(|r\pm2t|\). For \(j\ge n\) keep the actual partial box.

## One shifted product

Put
\[
 z=nx/(2Y),\quad w=ny/(2Y),\quad h=1-1/(4n),\quad e_0=1/(8n).
\]
Use the [proved real gate](prime_norm_window_turns.md) on the
same sample. Assign the first square to \(i=\lfloor z/h\rfloor\),
discarding \(i\ge2n\). The second accepts the integer interval
\[
 l=\max(0,\lfloor(n-w)/h\rfloor),\quad
 r=\min(2n,1+\lfloor(2n-1+e_0-w)/h\rfloor),\qquad l\le i<r .
\]
These endpoints implement \(n-h<w+ih\le2n-1+e_0\) with the
strict left endpoint. Every congruent sum has
\(z+w=n+j+e,\ 0\le e\le e_0\), so this gate accepts just
the desired levels, including both endpoints.

Use a Fenwick tree with nodes \(1,\ldots,2n\). Its node \(k\)
covers \([k-\operatorname{lowbit}(k),k)\) in zero-based bins.
For a first square list the nodes whose ranges contain \(i\),
starting at \(i+1\) and repeatedly adding the low bit. For a
second square take the symmetric difference of the two prefix
decompositions at \(r,l\), or the empty list if \(r\le l\).
A prefix decomposition starts at its endpoint and repeatedly
subtracts the low bit until zero. Each first list has at most
\(d+1\) entries, each second at most \(2d\). For each pair the
parity of the common nodes is the interval indicator. A lower
alias can occur twice. Keep both occurrences for XOR.

### Using the wheel to forbid different nodes

Let \(q\) range over the first \(d+1\) primes congruent to
three modulo eight. They are wheel primes at which \(A=1\),
including three. Filter both axes by requiring \(2-x\) or
\(2-y\), respectively, to be a square modulo every such \(q\).
Every real match passes. Since two is a nonsquare, the square
and its complement are both units. Write \(e_q(k)\) for the
corresponding binary digit of \(k-1\). Fix the least nonnegative
CRT shift \(C_k\) satisfying \(8C_k=e_q(k)\bmod q\) at these
primes. The longest row uses **23 primes**.

Use the following exponents once per listed node, with
\(T=(2A-10)/16\) and period \(S/8\):
\[
 U(x,k)=(x-1)/16+C_k,\qquad
 V(y,k')=(y-9)/16-C_{k'}.
\]
Read coefficient \(T\bmod(S/8)\) of the product. A contributing
pair satisfies \(x+y+16(C_k-C_{k'})=2A\bmod2S\). At a differing
digit, \(1\to0\) forces \(x+y=0\bmod q\).
At \(0\to1\) the sum is four, so
\((2-x)+(2-y)=0\bmod q\). Both are impossible sums of nonzero
squares since minus one is a nonsquare. Hence the nodes agree.
Conversely each matching input pair contributes once per common
node. The earlier variant uses 26 primes and distinct words of
weight 13, possible since \(\binom{26}{13}=10400600\).
Every ordered disagreement has a \(1\to0\) bit in that version,
so deleting just multiples of the guard primes suffices there.

Set both coefficient weights to one for a flag. For the tag use
\[
 \alpha^{\lfloor(x-2c)/(2m)\rfloor},\qquad
 \alpha^{\lceil y/(2m)\rceil}.
\]
The exponents add to \((A-c)/m+j\Delta\) on a match. Since
\(\Delta=1\bmod n\), removing \(\alpha^{(A-c)/m}\) from the
answer gives the exact XOR of \(\alpha^j\) at odd positions.
The shift never enters this weight. All emitted terms and
integer weights can be specified in advance of both random
words. Reduction to the cyclic period and extracting the
coefficient still depend on the draw.

### How much replication is really needed?

For the original pointwise gate take the reachable \(2n\)-square
minor in [the earlier proof](prime_norm_window_turns.md).
Reverse the columns to obtain \(M_{ik}=[i\le k<i+n]\).
Arbitrary nonzero unary weights preserve all the following
ranks. Let \(M=\sum_{\nu=1}^R a_\nu b_\nu^t\) over any field.
Discard zero terms. Let \(W_0\) be the sum of all the support
sizes of these vectors on this minor. We find
\[
 R\ge 2n,\qquad W_0\ge \lceil2(2d+3)n/3\rceil .
\]

The first follows by triangularity. At each level
\(0\le t<d\), group the ordered positions by residue modulo
\(h'=2^t\). Within a group of size \(L\), take the even-numbered
rows against the odd-numbered columns and then the reverse.
Since \(h'<n\), the forward block has a triangular minor of
size \(\lfloor L/2\rfloor\), the reverse one of size
\(\lfloor(L-1)/2\rfloor\) on the next diagonal. Their sum is
\(L-1\). Across all groups and levels the number of necessary
rank-one contributions is at least
\(\sum_{t<d}(2n-2^t)=(2d-1)n\).

A term with \(v\) incidences can occur at only \(v-1\) branching
nodes in the binary tree splitting positions by successive low
bits. Count a row and column at the same position twice in \(v\).
Occurrence in both directions at a node requires both children
to have both kinds of incidence. In the subtree of nodes with
both kinds, terminal nodes have disjoint supports, each consuming
at least two incidences. There are at most \(\lfloor v/2\rfloor-1\)
nodes with two such children. The term contributes at most
\(3v/2-2\) times, which gives the bound after summing.

On this ordered matrix the Fenwick construction uses
\((5d+4)2^{d-1}-d-2\) incidences. Updates cost the sum of
the low bits through \(2n\), namely \((d+1)2^d-1\). For the
right side the prefixes have lengths \(r\) and \(\max(0,r-n)\)
for \(1\le r\le2n\). When the latter is positive the two lists
are disjoint since only the first has bit \(d\) set on every
node. Sum the binary weights through \(2n\) and through \(n\).
At the two widths the lower bounds are 131,421,494 and
62,914,530, versus 239,075,304 and 114,294,761 in this basis.
This measures replication in separated pointwise formulas.
The shifted convolution combines these terms in one read by
enlarging the possible input addresses within the same modulus.

### Cancellations in the actual input polynomials

Keep even the stronger local test requiring a square partner
modulo **all** of \(2m\). At an odd wheel prime \(q\ge5\)
the number of root residues \(u\) admitting a partner for
\(u^2+v^2=2c\bmod q\) equals
\[
 (q-\chi_q(-1)+1+\chi_q(2c))/2\ge(q-1)/2.
\]
Indeed count the \(q-\chi_q(-1)\) pairs, adding the number
at \(v=0\) before halving. Modulo the power of three every unit
root has a unit partner by simple lifting. Modulo 16 either
prescribed square class has density \(1/4\) among roots.
There are [2,063,687 primes from five](quadratic_line_radius_strip_dense.md)
and \(\prod_{q\ge5,q\mid m}(1-1/q)=3\varphi(m)/m>.096\).
The allowed density on each axis is at least
\(2^{-2063687}(.096/6)>2^{-2063693}\).

Use just the positive roots through \(2^{166096405}\).
Their squares are at most \(Y\), each first bin is valid,
and every second interval has at least one bin. Counting
complete periods of \(2m\) retains over half this root interval.
Each retained root emits at least one nonzero term. Even
after allowing arbitrary choices of the shift representatives,
two distinct emissions at the same cyclic address cannot use
the same square, since the node shifts are distinct modulo
\(S/8\). For two different squares the positive difference
is in one class modulo \(2S\) for a given ordered pair of
nodes. It lies in \((0,4Y)\), so there are fewer than \(2^{24}\)
choices and fewer than \(2^{46}\) ordered node pairs.

A given positive difference \(D'\) comes from at most
\(\tau(D')\) pairs by \(D'=(u-v)(u+v)\). Since
\(D'<2^H,\ H=332192840\), primes below \(2^{16}\) contribute
at most \(2^{29\cdot65536}\) to this divisor count. All
larger ones contribute at most \(2^{H/16}\) by \(e+1\le2^e\).
There are fewer than \(2^{23000000}\) colliding pairs even
counting the **entire** input against the initial segment.
Deleting both terms of every collision still leaves over
\(2^{164032710}\) distinct nonzero addresses per side, for a
flag or tag at any spacing. Reading one bit per nonzero at
320 decimal GB/s would take over \(2^{164032643}\) years.
This precludes any implementation materializing the reduced
inputs, even sparsely. It leaves implicit coefficient algorithms
open.

## Can entire levels cancel before clipping?

Under Dirichlet GRH, outside a fraction \(2^{-432}\) of spacing
words, the \(2n\) complete levels are linearly independent
modulo the span of **all** the partial upper levels as functions
of the clean anchors \(\gcd(A,\Delta)=1\). This allows arbitrary
weights depending on spacing. It applies to the normalized code
and also after dividing out the common origin in its raw version.
In particular even a free choice of all the upper coefficients
cannot remove any of the \(n\) whole lower corrections to the
unclipped sum. Coefficients chosen after seeing the entire
anchor, or different coordinates within a level, are outside
the statement.

Use the [slope buckets and precheck](prime_norm_window_turns.md).
Fix an inert prime \(2^{2000}<p<2^{2001}\) and discard
\(p\mid\Delta\), costing less than \(2^{-1999}\). For each
spacing let \(D_0\) be the squarefree product of the primes of
\(\Delta\) in \((2^{25},2^{1000}]\). Discard
\(D_0>2^{1000000}\), costing less than \(2^{-959}\) by the
same reciprocal-product estimate. In each bucket \(b\) lies
in one class modulo \(D_0\). Refine by its class modulo \(p\)
and split into windows of \(2^{500}\) consecutive progression
positions, including holes.

Suppose more than \(\binom{4n}{2}\) slopes in one window have
a relation touching a complete level. Write
\(b=b_*+pD_0h\) relative to the first such slope,
\(s=ZpD_0\). Let \(X_0\) denote an anchor shift by \(s\).
Let \(f_j\) be the clipped level at \(b_*\). A shift of the
query anchor by \(snh\) makes the relation a polynomial row
\[
       R_h=(w_{h,j} X_0^{(j+n)h})_{-n\le j<3n}
\]
on the \(f_j\). This works for upper levels too because the
box is fixed. First reason over the rational function field.
If the row span contains no complete coordinate vector, its
annihilator contains one vector nonzero on every complete
coordinate, by avoiding finitely many proper subspaces over
an infinite field. Clear denominators. For each \(h\), the
highest degree in the vanishing dot product must tie between
two active entries. The degrees have different slopes \(j+n\),
so each pair ties at most once. This contradicts the number
of rows, as in the [sparse-mask elimination](prime_norm_slope_order.md).

Thus a nonzero minor of at most \(4n<2^{24}\) rows isolates
one complete \(f_j\), multiplied by a nonzero polynomial
\(V\) of degree below \(2^{548}\). The cofactor combinations
including the row shifts use nonnegative shifts below
\(2^{549}\) in units of \(s\). Take a surviving degree \(v\).
Choose \(K/4\le a<3K/4\) with \(A(a)=1\bmod D_0\) and
\[
                N_j(a+sv,b_*)=p^2 q'
\]
for a prime \(q'\). These two congruences before the prime
test specify one class modulo \(D_0p^2\). The quotient has
reduced step \(mD_0\). Reduction at \(D_0\) uses
\(D_0\mid\Delta(b_*)\), at the wheel it uses the unit class.
The central half and every required translate are inside the
sample. Even at \(j=-n\) the label exceeds \(.49mK\). By the
[two-endpoint bound](quadratic_line_radius_strip_grh.md)
more than \(2^{-24}\) of this class yields a prime quotient.
The relative endpoint error is below \(2^{-4899000}\).

All translated calls are clean at primes of \(mD_0p\). For
any other divisor prime of the selected multipliers the prime
exceeds \(2^{1000}\), so at most a \(2^{-999}\) fraction of
the class is excluded. With fewer than \(2^{24}\) rows,
\(2^{549}\) shifts and \(2^{29}\) primes per multiplier the
loss is at most \(2^{-397}\). Choose a clean witness. The
level at degree \(v\) has one representation since both
coordinates must be multiples of the inert \(p\), and the
quotient is prime in the right class. All other degrees have
valuation one at \(p\), since \(p\parallel s\) and the shifts
are shorter than \(p\). They have zero representations.
This contradicts \(V(X_0)f_j=0\). The proof uses just one
clean anchor for the contradiction.

Summing the number of exceptional slopes over windows costs
at most
\[
 2^{47-500}\sum_{d\le2^{1000000}}1/d+
 2^{48}p\,2^{1000000}/B .
\]
The harmonic sum is below \(2^{20}\). Including discarded
slopes proves the claimed exceptional fraction.

### Approximate shortcuts

The exact relation result alone gives no average error. On
an actual random draw the lower levels range above
\(2^{330730938}\). Reuse the [row constants](prime_norm_window_turns.md)
with \(\epsilon=2^{-180}\), prime lower bound \(l\),
and the following upper and composite bounds:
\[
 h'=\frac1{.03225094861\cdot330730938\log2}+\epsilon,\quad
 c'=\frac1{.03225094861(330730938-256)2^{25}\log2}+2^{-126}.
\]
The prime-pair argument works with negative \(j\) by freezing
\(a+Zj b\). There are fewer than \(2K\) distinct frozen values
and the other step is wheel-supported. With upper terms handled
exactly, omitting all lower corrections therefore changes
either requested quantity with probability at least
\(nl-n(n-1)(h'^2+\epsilon)-nc'\), by charging just a single
lower prime and no false mark. The floors are **.2391391**
and **.2000284**.

If one keeps all upper and lower aliases and folds modulo \(n\),
the error in the *vector* at index \(r\) is
\(L_{r-n}+L_{r+n}+L_{r+2n}\) in characteristic two.
A lower prime alone suffices there if both corresponding upper
labels have no representation. Conditional on the frozen value
for that lower label, the upper labels have signed step
\(2nZm\) or \(3nZm\) in the spacing word. Apply the
[inert-prime majorant](prime_norm_saturated.md) to an interval
of \(T\) such words, replacing \(\chi_{-3}\) by \(\chi_{-4}\).
Its partial sums are again zero or one, \(L(1,\chi)=\pi/4\),
and the wheel correction satisfies
\(\sum c_m(d)/d\le(m/\varphi(m))^2<1024\). With \(Q=2^{85000000}\)
the number of represented labels is at most
\[
 T\left(\frac{\sqrt{1024(2\log Q+5)}}{\log Q}
       +2^{-25}\right)+Q^2+Q < .006T+Q^2+Q .
\]
This follows from the same nonnegative squared weights for
avoiding inert primes, adding one term per possible inert square.
The expansion has at most \(Q^2+Q\) terms with unit interval
rounding error each. All the steps are coprime to the sieve
primes. Summing these errors over the possible frozen values
and dividing by \(KB\) costs less than \(\epsilon\) per partner.
Bonferroni over lower prime events then gives vector error at least
\[
 nl-\tfrac12n(n-1)(h'^2+\epsilon)-2n(.006h'+\epsilon).
\]
This exceeds **.3932492** or **.2368540** respectively. Projecting
the vector to one flag or tag could hide an error.

## Alternative exact angular construction

As a check on the scope of the pointwise lower bound, replace
the coordinates entirely. Write each Gaussian representation
of \(N_j\) modulo signs and exchange at an angle
\(0<\theta<\pi/4\). At \(5\bmod8\) the axes and diagonal
are impossible. Start with entering ray \((1,0)\). Choose
successive split wheel primes \(p=a^2+b^2,\ a>b>0\), at angles
\(\phi=\arctan(b/a)\). Reflect the entering ray \(z\) into
\((a+ib)^2\bar z\). Require strictly increasing adjacent
endpoints within the octant. Finish with \(p=2\) centered
at \(\pi/4\) and keep the left half of its interval.
Each radius \(\delta\) from the entering ray to the center
must have \(\sin^2\delta\le1/(2n)\). All these inequalities
are integer cross-product tests. Every reflected ray has
square norm. A collinear integral representation would make
\(N_j\) a rational square, impossible. Thus there are no ties.
The search heuristics use widths .95 and .60 of the maximum
permitted radius as initial lower targets for the center,
relaxing when necessary. The exact verifier decides validity.

For an interior prime \(p\nmid N_j\), multiplying by either
\(a+ib\) or \(a-ib\) yields exactly the two lifts per source
modulo Gaussian units and conjugation. Conversely exactly
one of the two conjugate prime factors divides a given lift,
so division recovers the source. One lifted angle is
\(|\theta-\phi|\). The other is
\(\min(\theta+\phi,\pi/2-\theta-\phi)>\delta\).
At two there is a single lift at angle \(\pi/4-\theta\).
The tiles therefore select exactly one lift per source,
including composite labels. This avoids the angle uncertainty
debit of the [approximate lift](prime_row_unwrap.md).

Use \(s^2+t^2=pN_j,\ s>t>0\). For each tile take a short
input \(0<t^2<pS\), valid since \(N_j<2Y\). At a congruent
sum modulo \(pS\), the first input alone gives
\[
 j=\left\lceil\frac{s^2-pA}{pS}\right\rceil,\qquad
 0\le j<n,\qquad
 p(A+jS)-s^2\le p(A+jS)\sin^2\delta .
\]
The last two restrictions are unary tests on \(s\).
Use coefficient \(1\) or \(\alpha^j\) there. Read \(pA\bmod pS\).

| Width | Search fraction | Tiles | Largest multiplier | Sum of multipliers |
| ---: | ---: | ---: | ---: | ---: |
| 4,194,303 | .95 | 1,168 | 25,812,053 | 1,384,722,793 |
| 4,194,303 | .60 | 1,431 | 8,410,001 | 196,174,184 |
| 2,097,151 | .95 | 826 | 30,209,929 | 615,202,831 |
| 2,097,151 | .60 | 1,005 | 7,452,869 | 93,799,898 |

For the .60 rows scanning the unfiltered short roots costs
\(\sqrt S\sum\sqrt p+O(\#\text{tiles})\) with sums about
432,150 and 248,615. Even perfect choices cannot beat the
old unnormalized \(2n\) periods of length \(2S\) by summing
raw \(pS\) lengths. Here is the independent reviewer's bound
for the stated radius restriction.

Put \(\delta_*=\arcsin(1/\sqrt{2n})\). Allow half caps at
zero and \(\pi/4\). At least
\(k=\lfloor333\sqrt{2n-1}/848\rfloor\) distinct interior
directions are needed by length since \(\pi>333/106\) and
\(\delta_*<\tan\delta_*\). Even repeated centers can be
merged for this coverage bound. Use all primitive rays of
squared length \(D'\le R\), \(R=724,512\) respectively.
Their determinant separation exceeds \(4\delta_*\) since
\(4R^2(n-1)^2(2n-1)<n^4\). On each side inside the octant
there must be a center at distance in \((0,2\delta_*]\),
by covering points just beyond \(\delta_*\). The centers
are distinct. Each requires \(p\ge n^2/(D'(2n-1))\) by
the determinant with that ray. If an interior ray has
composite squared length, a center must also cover the
ray itself. One of its two demands then strengthens to
\(p\ge2n/D'\). Round up, pad with zeros to \(k\) entries
and sort. Summing the coordinatewise maximum with the
cheapest \(k\) split primes gives lower bounds **19,419,221**
and **9,173,247**, both above \(4n\).

### Combining the angular products

One exact packed version uses [mixed-radix addresses](prime_norm_half_lottery_packed_residues.md).
For \(R\mid S\), use inputs \(X=s^2\), \(X'=pA-t^2\).
Keep residues \(r\bmod R\) where \(r\) and \(pA-r\) are
squares, including zero. If there are \(D_p\) such residues,
number them from zero by \(\rho_p\). Map either input to
\[
 D_p\lfloor (X\bmod pS)/R\rfloor+\rho_p(X\bmod R).
\]
Equality of these addresses is exactly the desired congruence
even when \(p\mid R\). Offset the intervals of length
\(D_p pS/R\) disjointly and negate the second address.
Coefficient zero modulo the sum of the lengths counts all
tiles once. The code tests this using sparse lists.

Another version keeps period \(S\). At primes \(q>7\)
congruent to three modulo four where \(p\) is a nonsquare,
omit roots divisible by \(q\), impossible at a genuine hit.
For each \(p\) and residue \(r\bmod p\) choose a lift
\(H_p(r)=r\bmod p\), imposing
\(H_p(r)=-p\,e_q(p,r)\bmod q\) at eligible guards.
Use \((s^2-H_p(s^2\bmod p))/p\) on one side and
\((t^2+H_p(-t^2\bmod p))/p\) on the other. Read \(A\bmod S\).
Every ordered unequal pair of labels must have a common
eligible guard with bits \(1,0\). At this prime a mixed
match forces \(s^2/p+t^2/p'=0\), impossible for units
since both multipliers are nonsquares. For equal labels
the lifts cancel. The replay verifies the directed property
on the 4,090 distinct multipliers in the table using 512
guards. For a fixed multiplier use another 29 eligible
guards and weight-14 words for the \(p\) possible residues.
At least 45 of the next 128 guards were eligible in every
case. The angular construction uses larger raw root lists
than the direct shifted bins and requires a draw-dependent mask.

## Probe test after the support calculation

A complete list is excessive. Try reading individual entries
of the shifted convolution, with all spacings public. Let an
arbitrary encoder of the row anchor send a selector up to
162,570,600 bits, then allow up to \(2^{67}\) adaptive tests
for a nonempty matching partner at a specified address.
Charge success even for the first compatible emitted term
before taking its coefficient. Use the partner roots modulo
the full wheel and the injective motion of the target over
anchors. Seek a hit bound below \(2^{-139}\). Check small
periods directly, including translated keys, varying the
encoder, and a deliberate loss of injectivity. Compare to
allowing the full anchor to choose a key. This is a test
of sparse probes, leaving arithmetic on a fully supplied
anchor open.

### Bound for the actual shifted inputs

Fix a first address \(U\) and the spacing. As \(a\) varies,
the requested partner \(T-U\bmod(S/8)\) stays in one class
modulo \(m/8\) and is injective since \(\Delta>K\). At each
second node this fixes \(v^2\bmod 2m\). There are at most
four root residues at 16, two at the power of three (the root
is a unit), and two at each remaining prime. At most
\(2^{2063687+3}\) residues occur per node. Since
\(\sqrt{4Y}<2^{166096420}\) and \(2m>2^{158730941}\), each
residue costs less than \(2^{7365480}\) roots. Even all
\(2n<2^{23}\) nodes together therefore cost fewer than
\(2^{9429193}\) possible anchors. The same calculation works
from the other side.

Until a hit, every answer is empty. Fix internal randomness
and union over the empty paths for all messages, using a
fixed-length budget for the encoder. The probability of
even one hit is below
\[
 2^{9429193+67+162570600-172000000}=2^{-140}.
\]
This result is unconditional for this information model.
A selector using the entire anchor can choose a different
address for every target. In four small panels with 1,030
anchors, the best single first address for each low-word
class hit 29, 44, 61 and 101 anchors with zero, one, two
and three bits respectively. Free selection with the full
anchor hit 1,023. Counting a hit here only requires a pair
of emitted terms, including those that cancel. All four
doubled intervals violated the injective bucket count.

## Reproduction and price

Use one low-priority thread on the local M4 in the project
directory. Timings include the interpreter startup.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_aliases.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_caps.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_fenwick.py
~~~

* [Level tests](prime_norm_window_aliases.py) covered 4,096
  varying binary support arrays. The initial four slopes lacked
  a progression of three and never attained three crossings.
  Including a progression gave three tight examples. The initial
  endpoint-error assertion was too tight by 453 bits in the
  crude count. The weaker exponent above suffices. All 20 small
  panels on 9,382 clean anchors had full combined rank, including
  560 complete and 560 partial columns in total. Truncating to
  \(n\) anchors always failed to give the required complete rank.
  Folding all aliases changed 8,944 vectors and 4,683 flags.
  Independent polynomial checks included 3,966 exhaustive and
  400 random families, plus a separate Gaussian test with 391
  clean witnesses. The numerical toy rates are arithmetic checks.
* [Angular tests](prime_norm_window_caps.py) checked the four
  integer covers and all 16,724,010 ordered distinct multiplier
  pairs. The independent tangent verification and prime checks
  passed all 4,430 tiles. On 198 coprime rows, 814 slots and
  897 representations matched, including 242 multiple sites
  and 45 endpoint singletons. The larger 342-row test with the
  nonunit controls saw 46 nonunit failures, 278 changes on
  omitting the angular test, and 207 changes on applicable
  shortened periods. Of 27 three-row paths the three choices
  occurred 9, 8 and 10 times. The proof with independent replay
  verified 16 small primes, rejected six proposals and had five
  empty codes. A separate mixed-period implementation checked
  408 labels with 362 representations. Small guard codes passed
  5,584 unequal pairs, including 1,232 mixed ones.
* [Shifted inputs](prime_norm_window_fenwick.py) passed
  113,896 boundary cases including 9,466 doubled lower pairs,
  six replication matrices, and 9,138 local partner counts.
  The equal-weight version passed 14 rows and 42 positions.
  Omitting one of the tested guards gave three errors across
  the controls, removing all gave four. Binary shifts passed
  12 rows and 60 slots. Retaining only unit tests changed all
  12 answers. Separate binary code passed 26 rows and 118 slots,
  with 21 unit-only errors. Independent tests also covered
  3,969 support pairs, 1,012 splitting nodes and the replication
  inequality through degree 22. On the shifted collision test
  5,368 terms gave 5,180 singletons and 94 colliding pairs,
  58 within a node and 36 across nodes.
* The three final replays used .88, 3.72 and 1.26 CPU seconds,
  .92, 3.82 and 1.48 wall seconds respectively. Including
  preliminary main-script runs, a short direction survey and
  the stopped controls, 12 timed invocations used **16.96 CPU
  seconds**, 18.16 summed wall seconds, peak RSS 89,833,472
  bytes. Independent reviewer runs are additional. No production
  labels, accelerator, Colab or prediction holdouts.

Under Dirichlet GRH, the [unchanged row law and decision rule](prime_norm_window_turns.md)
give gross probability above .51574895 and net above .5137469
**conditional on timely acquisition**. The full sample has
8,388,605 positions, each with over \(2^{171999973}\) prime
starts per spacing. The net deducts a composite-mark bound
below \(3.367\cdot10^{-8}\) and execution cost in probability
of \(.002002+2^{-60}\). The deterministic seventh-root trace
and independent replay still cost up to 652,514,127 and
664,385,680 square equivalents. At .0066899224 seconds per
T4 equivalent, 75 reserve days, three setup hours, 120 seconds
for 128,999,976 input bytes and .001 second per slot, at most
16,226,733 whole seconds remain. Dividing evenly on the longest
path gives 5,408,911 seconds per coefficient before remaining
setup, transfers, CRT, retries and recovery. No reader meets
this price. The [independent](prime_near_stream_order.md)
and [clustered](prime_near_affine_trials.md) direct benchmarks
remain 138,830–159,129 and 150,971–173,427 T4-years.

### Next calculation

Use the fully known target \(T\) in an implicit calculation.
Each shifted component is a signed sum of intervals of square
exponents, and each query is a single complementary address.
Try summing **whole intervals** at once by exchanging the
dyadic prefix traversal with the quadratic sum. Require an
actual algorithm for the scalar after all cancellations.
Compare the number of distinct terminal evaluations with the
annual limit, including construction, carries and output.
The probe bound leaves this calculation open.
