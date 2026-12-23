# Recovering row parities from known zeros

## Protocol · 2026-12-20

Continue the [single-coefficient calculation](prime_norm_half_lottery_contractions.md)
by trying to bypass initial conditions on an entire
[packet row](prime_norm_half_lottery_runs.md). For
\(n=32767\) let \(c_i\) be the parity of the integer
site count on both branches at \(T+iF\), with
\(F=2^{332192781}\). The label is \(N_i=96(T+iF)+31\).
An inert prime to odd valuation forces zero. For
the [divisor count](prime_norm_half_lottery_trace.md)
a composite can have an odd mark, so keep certified
zeros distinct from discarded candidates.

* Given noncyclic order-\(r\) differences, determine
  the maximum \(r\) recoverable for every binary
  word compatible with the zeros. A prime-researcher
  derives 3,768 or 3,769 using valuation one at five.
  Check all 25 alignments using an independent binary
  recursion and an explicit decoder. Construct an
  ambiguity one order higher. Compare the same problem
  for the first Hasse coefficients at one after padding
  the last position with zero. Test a flexible subset
  of coefficients selected from the actual zeros.
* Compare exact ranks with binary elimination for
  all subsets at widths through eight, then check
  real signed counts at short lengths with both
  branches and changing endpoints. Exercise all
  alignments at width 32,767 on synthetic words
  using seed 190. Time one packed recovery in three
  repetitions with anchor preparation included.
  Repeat the order census adding the valuation-one
  zeros at eleven for all \(25\cdot121\) alignments
  if inexpensive. Use the simpler bound from five
  regardless of the observed improvement.
* Check a single survivor, an odd composite and
  alias contamination. Try to compute the needed
  measurements as complete Euler or conic products.
  Include the starts outside the requested interval,
  degree shifts, the true cut, storage and proof.
  Require a smaller total acquisition exponent or
  actual affordable extraction before counting any
  discovery improvement.

Use one low-priority M4 CPU thread with no accelerator
or cloud job. These are algebraic recovery checks
without prime-rate or statistical fitting.

### Before the first replay

Test the packed particular solution and the recursive
union and intersection decoder suggested by the
prime-researcher. Check the distinction between one
known mark and a singleton competing against any
nonempty word. For Hasse access include the entire
interval free of aliases for a single clipped product.
Compare two products split at half the maximum
horizontal degree using half the modulus. Include
extra inert zeros only inside the corresponding safe
intervals, including both endpoints. Test at steps
1, 2, 4 and 8 on small rows of length 15 or 31.
Compare with literal signed sites and Euler expansion.
Apply the same geometry to all 25 possible alignments
of the actual steps. Count arithmetic components and
report the effect on the physical exponent separately
from any reduction in peak memory.

### After the noncyclic check

The first run passed the real rows. Extend it by
recovering a full cyclic slice from only the shortened
Hasse prefix and the inert zeros. Use the tight common
two-chunk bracket ending at slot 446,464 inclusive.
Compare five with five and eleven on both large
brackets if affordable. Count all taps of the physical
difference orders. Test the dense bilinear rank and
the actual unary collision bound on the chosen small
grids. For a sparse output compare the expected number
of marks with the first and pair moments in the
[packet estimate](prime_norm_half_lottery_runs.md).
Include arbitrary adaptive choices of positive
orders through 5,244 and a control with the full order
known in advance.

## Exact recovery criterion

Let \(E\) denote the start degree, \(N_i=96(E+iF)+31\).
For the two plans \(F=2^{332192781}\),
\(401408F\le E<401408F+F/8\), and every label
is seven modulo 24. The [two-branch identity](prime_norm_half_lottery_trace.md)
counts integer sites by
\[
 \#\{(v,t,e):6v^2+(6e-1)v+e+8t^2+3t=E+iF,\ e=0,1\}
            =\tfrac12\sum_{d\mid N_i}\chi_{-3}(d).
\]
A prime gives one site. At an inert prime to odd
valuation there are no sites at all, even on a
restricted rectangle. This is why the following
anchors remain valid on a clipped individual
product. A square divisor alone is insufficient.

For a binary word \(c\) of length \(n\), write
\(\Delta c_i=c_i+c_{i+1}\) on \(0\le i<n-1\).
The kernel of \(\Delta^r\) consists precisely of
\[
       \sum_{j<r} d_j B_j(i),\qquad B_j(i)=\binom ij\bmod2.
\]
The binomial evaluation matrix is triangular
with diagonal one and \(\Delta B_j=B_{j-1}\)
for \(j>0\). Given zero positions \(Z\), let
\(\rho(Z)\) be the number of consecutive independent
columns starting at zero in the matrix restricted
to these rows. Then the largest order recoverable
for **all binary words** with those zeros is
\(\rho(Z)\). Any deficiency gives two indistinguishable
words. For instance the column at index \(\rho\)
plus a linear combination of earlier columns gives
a nonzero kernel word vanishing on \(Z\) whenever
\(\rho<n\).

### A bitset algorithm

Use a dyadic ambient length \(D\ge n\), giving no
extra anchors beyond the word. Split the anchor
mask into two halves \(A,B\) of length \(H=D/2\).
With the singleton value equal to the anchor bit,
\[
 \rho(Z)=\begin{cases}
 H+\rho(A\cap B),& A\cup B=[0,H),\\
 \rho(A\cup B),&\text{otherwise}.
 \end{cases}                                                   \tag{1}
\]
This follows from the Pascal blocks
\(\left(\begin{smallmatrix}P&0\\P&P\end{smallmatrix}\right)\).
The first \(H\) columns have identical halves.
When the union is full, subtract one evaluation
at each doubled position to expose the new columns
on the intersection. Only one half-size recursion
is needed per level.

For order at most \(H\), interpolate the supplied
values on the union and duplicate. For higher order
recover the difference of the halves on the
intersection at order \(r-H\). This determines one
half from the other at every known position.
The union is full and now both halves are known.
To start the interpolation, pack the differences
as \(d(X)\), first entry at bit zero. A particular
solution with the first \(r\) entries zero is
\[
        c_*(X)=X^r d(X)(1+X)^{D-r}\bmod X^n .
\]
Indeed the differences are coefficients \(r,\ldots,n-1\)
of \((1+X)^r c(X)\), and \((1+X)^D=1+X^D\).
Interpolate the correction from \(c_*\) on \(Z\).
Each set bit of \(D-r\) requires one packed
shift-XOR after the initial shift. At \(D=32768\),
\(r=3768\), there are six. The recursion and
interpolation traverse a geometric sum of bit widths.

### The sharp order at five

Let \(a\in[0,25)\) index the multiple of 25 modulo
25. The step is a unit at five. Write
\(c=a\bmod5,\ b=\lfloor a/5\rfloor\). The positions
divisible by five are \(c+5t,\ 0\le t<T\), with
\(T=6554\) when \(c<2\) and 6553 otherwise. Remove
\(t=b\bmod5\) to keep only valuation one.

Reduce \(t\) modulo \(R=4096\). The first \(T-R\)
positions have two lifts differing by one modulo
five, so at least one is retained. The missing
residues are the \(t=b\bmod5\) in \([T-R,R)\),
a consecutive step-five progression. On returning
to the slot coordinate they form one consecutive
step-25 run modulo \(R\). The complement is also
a consecutive run in this order. Binary Newton
words of degree below \(R\) have period \(R\).
Translation and multiplication of the argument by
an odd integer preserve the degree, since the
\(j\)-th bit changes only by a function of lower
bits, of weighted degree below \(2^j\). Thus the
run of distinct anchors interpolates exactly its
own length. One higher order fails by dimension.
Counting the missing residues gives
\[
           \rho=3769\quad (5\le a\le11),\qquad
           \rho=3768\quad\text{otherwise}.
\]
All 25 alignments matched (1). The first missing
words weighed 256 on 16 alignments, 255 on two and
128 on seven. One mark in such a word and its
complement within that word give disjoint nonempty
answers with identical differences. Adding the
valuation-one anchors at eleven gives order 3835
to 3837 across the 3,025 alignments.

### If at most one mark is promised

For \(D=32768,\ n=D-1\), two singleton words
at \(i\ne j\) differ by a word of Newton degree
\(D-1-2^{\nu_2(i-j)}\). Indeed at coefficient
\(D-1-t\) the inverse Pascal transform reads
the XOR of the two tests \(t\mathbin{\&}i=0\)
and \(t\mathbin{\&}j=0\). The first distinguishing
\(t\) is their lowest differing bit. Include
\(j=D-1\) as a fictitious slot for comparing with
the all-zero word. This proves exact recovery
through order 16,383. Every alignment at five
allows a pair at separation 16,384, so order
16,384 fails. The existing packet law permits
several marks.

## Hasse measurements

On a full dyadic length \(D\) the polynomial of
\(B_j\) is \(X^j(1+X)^{D-1-j}\) by Lucas's rule.
Consequently the first \(D-r\) coefficients of
\(c(1+Z)\) have the same kernel as order-\(r\)
differences. When the length 32,767 word is truly
zero-padded, the extra zero at index 32,767
changes the order census to 16 alignments at 3768
and nine at 3769. This padding is available for
the isolated row. In a full convolution the next
coefficient can carry a real mark.

If any measurement indices can be chosen, exactly
the number of allowed positions suffices and is
necessary for arbitrary words. For support halves
\(U,V\) first choose the lower measurements for
\(U\cup V\). They determine the XOR of the two
halves. This gives the upper-half entries on
\(V\setminus U\). Subtract their contribution to
the upper measurements and solve on \(U\cap V\)
recursively. The number of measurements telescopes
by inclusion-exclusion. The lower bound counts
the possible input words. The saving assumes
access to the selected coefficients.

### Pricing the two original branches

Set \(E=401408F+e_0,\ 0\le e_0<F/8\), and let
\(I=(434174+1/8)F-1\). Use a common product for
all rows. Sum both horizontal unary lists through
\(I\) to form \(A(Y)\), and take the vertical
list \(B(Y)\) through the same cutoff. All unary
degrees are nonnegative. The product \(P=AB\)
has degree at most \(2I\) and contains the correct
counts at every target in the packet.

Take \(Q=524288,\ q=QF\). A cyclic coefficient
at \(s=e_0+iF\) has no alias whenever
\(2I-q<s<q\). This includes the entire interval
\(344061\le i\le524287\), covering 180,227 positions
and the whole requested row. A clipped count at
an outer position can differ from the full count,
but an inert obstruction still forbids every site.
Let \(r\) be (1) on these anchors in the length-\(Q\)
slice. Only the first \((Q-r)F\) Hasse coefficients
of \(P(1+Z)\) are needed. In fact the inverse Pascal
transform across each block of \(F\) low indices
recovers the corresponding Hasse coefficient of
the slice at low residue \(e_0\), by Lucas.
Terms wrapping modulo \(Y^q-1\) are already folded
because \((1+Z)^q=1+Z^q\). Fill the missing suffix
with zero, invert, then interpolate the correction.

This length is sharp for an unrestricted polynomial
of degree below \(q\) given just these anchors,
even for recovery only on the core when \(r<n\).
Dropping one more coefficient allows the kernel
polynomials
\[
                  (1+Y)^{(Q-1-j)F+F-1},\qquad 0\le j\le r .
\]
Their coefficients on the slice are
\(B_j(Q-1-i)\) by Lucas. They span every Newton
word of degree through \(r\) and include a
nonzero one vanishing at all the anchors.
It cannot vanish on \(n>r\) consecutive core
positions by interpolation. This bound concerns
generic prefix access and the specified anchors.
Additional structure of the unary product can
change the task.

### Two smaller products

For a horizontal interval \([a,a+b)\) use just
the vertical interval \([401408F-a-b+1,I-a]\)
intersected with \([0,I]\). Each desired pair
occurs exactly once. All sums now lie between
\(401408F-b+1\) and \(I+b-1\). Take two equal
chunks \(b=(217087+1/16)F\) and \(Q=262144\).
The alias-free interval for both products contains
\(389118\le i\le446464\), before reduction modulo
\(Q\). Translate the anchor origin freely in (1)
because it preserves the Newton filtration.
Sum the two shortened products before decoding.

| Products | Inert anchors | Recoverable orders | Worst total prefix units of \(F\) | Per product |
|---|---|---:|---:|---:|
| One | 5 | 26,869–26,870 | 497,419 | 497,419 |
| One | 5 and 11 | 27,518–27,519 | 496,770 | 496,770 |
| Two | 5 | 7,209–7,210 | 509,870 | 254,935 |
| Two | 5 and 11 | 7,414–7,417 | 509,460 | 254,730 |

The single product saves **5.249%** of the dense
prefix relative to \(524288F\), including extra
zeros beyond the row. The two products reduce
the maximum prefix length further but raise the
total. These are component counts. They omit
the extra inputs, multiplication work, conversion
and interpolation. A single dense binary array
for the shorter of the two widths still exceeds
\(2^{332192798}\) bits. No gain in the leading
exponent of the physical work.

## Can the differences be bought cheaply?

### A dense scalar and the actual unary lists

For arbitrary coefficients on degrees \(0,\ldots,I\),
the scalar \(\Delta^r c_i\) is a bilinear form.
Its matrix at \((x,y)\) is one exactly when
\(x+y=E+(i+j)F\) for a submask \(j\) of \(r\).
Put \(D_*=E+(i+r)F\). On indices through \(D_*\)
reverse the columns. The matrix is triangular with
ones on the diagonal, and all entries outside that
square are zero. Rank is exactly \(D_*+1\).
The last difference has \(D_*=E+(n-1)F\) at every
order, so even this one scalar retains the full
last-degree cost for general dense bilinear methods.

For the actual signed sites, combine both horizontal
branches via \(u=2v+e\). Their degrees are
\(a(u)=u(3u-1)/2\). If two agree modulo \(F\),
\[
         2F\mid(u'-u)(3(u'+u)-1).
\]
The factors have opposite parity. With
\(A=2^{166096399}\) and \(F=A^2/2^{17}\), the
clip \(I<4A^2\) gives \(|u|<3A\). Both factors
have magnitude below \(2F\), and the second
cannot vanish. Thus \(u'=u\). Likewise the
vertical difference \((t'-t)(8(t'+t)+3)\) forces
\(t'=t\) since \(|t|<A\). Each unary list is
injective modulo \(F\). In particular no pair
of different signed sites on the row can share
a unary index. This is a matching between the
lists, with the slot determined by their sum.

Multiplying either explicit unary by
\((1+Y^F)^r\) gives exactly \(k=2^{\operatorname{popcount}(r)}\)
disjoint copies before clipping. After clipping
there is still no cancellation between shifts.
Even at \(r=n-1\) every copy keeps the inputs
of absolute value at most \(A/2\) in its own
unary coordinate. With independent scalar weights
on the actual lists the bilinear rank is exactly
the number of selected pairs, by the matching.
This allows specialized evaluation when the weights
are all one.

### Sparse integer parities

The same direction of change holds for the actual
unweighted output under the [packet model](prime_norm_half_lottery_runs.md)
and Dirichlet GRH. Write \(z,l\) for the numbers
of primes and false marks in the row. Use the
position bounds \(p_-=1.30288\cdot10^{-8}\),
\(p_+=1.30289\cdot10^{-8}\), \(e=1.259\cdot10^{-9}\)
on false marks and the within-row pair upper bound
\(\nu=6.532\cdot10^{-6}\) for \(\mathbb E[z(z-1)]\)
at either proof depth. The replay checks this last
rounding with a lower rational bound for \(\log 2\).

For a fixed order let \(m_i\le k\) count retained
taps from position \(i\) in the noncyclic output.
Their sum is \(k(n-r)\). Pointwise,
\[
 \operatorname{wt}(\Delta^r c)\ge
 \sum_i m_i 1_{\text{prime at }i}-k\{z(z-1)+l\}.
\]
The singleton prime with no false marks gives
equality. For \(z=0\), \(z\ge2\) or \(l\ge1\)
the right side is nonpositive. Thus the expected
weight relative to \(k\mathbb E\operatorname{wt}(c)\)
is at least
\[
                \frac{(n-r)p_- -\nu-ne}{n(p_++e)}.
\]
At \(r=3768\) this exceeds .7049 with 128 taps.
Even an adaptive choice \(1\le r\le5244\) gives
every position in \([5244,n-5244)\) exactly \(k\)
taps. Divide pointwise by the chosen \(k\), then
take expectations. Using \(n-10488\) in the
numerator gives a ratio above .5179. Since
\(k\ge2\), the expected output contains over
1.035 times as many ones as the original. This
prices a literal sparse output, with no independence
assumption on labels or order selection. It concerns
the core differences, distinct from recovering a
longer slice from its Hasse prefix.

## Replay and accounting

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_anchors.py
~~~

The [replay](prime_norm_half_lottery_anchors.py)
used seed 190. Two prime-researchers supplied the
independent residue-run and block arguments, packed
inversion, half-width split, rank and sparse-output
bounds and independent audits.

* Exhaustive orders matched elimination on all
  510 masks through length eight. Both decoders
  recovered all 9,840 compatible words. All 25
  alignments on the real row length passed, including
  the ambiguity witnesses, first Hasse prefix and
  singleton boundary. Four long cases also used the
  freely selected measurements. The final three
  decoder times were 46, 40 and 40 microseconds
  including mask preparation from the given residue,
  order computation and recovery. This excludes
  acquiring the differences and reducing the large
  input to its residue.
* The clipped-product test used all specified
  \((n,F)\) and offsets \(0,\ldots,24\) with
  \(E=5(n+1)F+\text{offset}\) satisfying the two
  width checks in the code. Direct sites matched
  the seventh Euler power at 3,082 slots across
  134 rows. There were 80 odd marks at multiples
  of 25. Treating all multiples of five as zero
  would corrupt the raw count. All 268 differenced
  rows and all 268 cyclic slice decodings passed.
  The final run compared all 38,592 cyclic positions,
  including aliases outside the core, with a separate
  pair-by-pair fold of the original clipped lists.
  Using half the modulus without changing the
  rectangles altered 1,225 bits across all 134
  rows. All 134 last-scalar dense ranks matched.
* Scaled grids with \(F=2^{10},\ldots,2^{16}\)
  and cutoff \(16F\) checked 7,458 distinct unary
  terms and 104,412 shifted entries at four orders.
  The large alignment tests use integer masks only.
  The common bracket for two products gained a
  final safe position after the first run. All
  reported two-product counts use that endpoint.
* Three offline runs took **2.17 M4 CPU seconds**,
  2.32 summed wall seconds, peak RSS 65,421,312
  bytes. The final run took .74 CPU and .81 wall
  seconds. One low-priority thread, no GPU or cloud.
  Independent small arithmetic controls were untimed.

The [previous full accounting](prime_norm_half_lottery_contractions.md)
applies to both independent packets of 1,024 by
32,767 positions, with possible overlap, zero
prior exclusions, conditions at two and three,
and the [charged screen](prime_norm_half_lottery_sharing.md)
through \(2^{22}+1\), including prime generation,
reductions, 2,048 starts per prime and strikes.
Under Dirichlet GRH the proof-eligible supply per
slope and slot exceeds \(2^{221461753}\) or
\(2^{166096735}\). Keep the [input, setup and proof budget](prime_norm_half_lottery_strands.md)
of 110,730,897 or 83,048,388 bytes, 10,800 setup
seconds, four .001-second actions per position,
4,194,176 bitmap bytes, selection, output and
75 reserve days. Proof and independent signed
replay each use 553,654,609 or 498,289,591 squares
at .0066899224 T4 seconds and 996,578,221 or
830,483,167 linear steps at 0–.001 seconds.
The conditional .52667404 or .52470821 floors
require all acquisition within 15,375,589–17,368,916
or 16,448,608–18,109,703 seconds. Charge the
additional transforms, anchor masks, decoding,
storage, retries and handoff within those budgets.
The dense arrays alone exceed them. There is no
measured enrichment. The [direct model](prime_near_precision.md)
gives **139,017–159,354 years for 50%** on one M4
thread and one T4 at pilot prices with independent
final survivors, proof and replay.

The December 20 [EFF listing](https://www.eff.org/awards/coop)
and [rules](https://www.eff.org/awards/coop/rules)
checks apply to the $150,000 tier. A claim requires
a distinct prime of at least 100 million digits,
earliest verifiable UTC proof, public deterministic
verification and code, hardware and timing details,
unrestricted redistribution, independent checking
and publication after EFF-approved refereed review.
No qualifying discovery.

## Next decisive experiment

The desired integer sites form a matching modulo
\(F\), but taking all pairs with that congruence
allows many out-of-range turns. Use two or more
different power-of-two folds of the same common
unary lists. For each requested low residue, identify
the exact unknown turns, including the two outside
edges. Try reconstructing just the requested marks
using known empty turns, overlapping clipped rectangles
and a sparse set of Hasse measurements. Compare
with the half-width method. Price the cost of each
rectangle and every additional measurement. Reject
a proposed reconstruction with two compatible
inputs giving different core answers, distinguishing
free coefficient tables from actual signed sites.
