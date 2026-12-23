# Branch information in the clipped coefficients

## Protocol · 2026-12-19

Use the [ten independent starts](prime_norm_half_lottery.md)
at \(t=17\). Assess the actual branch values after
adding all slot contributions within a signed
coordinate class, with exact upper endpoints.
Allow arbitrary coefficients in reconstructing
the vector from a short linear basis, chosen
after seeing the full input. The basis itself
may depend on the slope, the ten chosen residues
and all anchor bits already exposed by a binary
section. Test both a single root and the choice
of a root and depth after seeing the data.
Give every root its own basis, including ones
never reached during ordinary selection.

* Predict an occupancy upper of \(2^{-p}\) for
  a specified branch modulo \(2^p\) on the fixed
  low target with up to 300 further bits revealed
  by the section. Bound later depths using the
  signed rectangle, permitting all carries.
  Test whether the probability of correctly
  supplying a whole nonzero root vector on
  *any* intermediate cut falls below \(2^{-60}\)
  for dimension \(2^{67}\). Permit nonlinear
  choice of reconstruction coefficients and a
  different choice of cut at every anchor.
* Compare actual rank and the support bound on
  small anchor panels, splitting through and
  beyond the common dyadic part. Verify each
  branch against ordinary positive norms, all
  child folds and each root parity against the
  Euler coefficient. Include repeated hits in
  the same class, a cancellation across slots,
  partial residue collisions, zero aggregate
  with nonzero vector and moving pivot choices.
  Check exact dimension estimates for every
  binary subspace on small panels. Compare a
  free adaptive choice from multiple bases with
  an incorrect single-basis estimate.
* Check whether an analogous bound applies to
  sparse lists in a low-dimensional dictionary
  even if they identify just one occupied key.
  Price construction and use separately. A
  method directly computing only the XOR can
  evade an individual-branch requirement. The
  goal is to identify which intermediate
  representations could be affordable.

### Further tests after the pivot replay

Consider adaptive branch probes in increasing depth
order, with arbitrary calculations on the bits
revealed so far. Give the selector the whole final
visible prefix for its decision. Test the probability
of proposing any prime and the error of predicting
just the first parity. Use paired hidden completions
of one anchor with the same slope, accounting for the
clip on each high-word difference. Also allow fifteen
additional arbitrary advice bits in the proposal test.
Check the moment identities and the parity loss against
finite dependent populations, including a predictor
that uses the outcome itself as one advice bit.

## Results

At any intermediate cut with at least 153 bits
on both sides as defined below, a low-data basis
of dimension \(2^{67}\) has probability below
\(2^{-60}\) of containing the exact nonzero
branch vector of **any** arm at **any** such cut.
Even an approximate selector using the adaptive
individual probes below has probability less than
.002448 of proposing a prime, and its first parity
prediction has error above .19012. The last two
bounds use Dirichlet GRH. The containment bound
itself is unconditional.

These are restrictions on individual branch access
and low-data bases. The [formal rank test](prime_norm_half_jump.md)
concerns whole series. Here the coordinates are
evaluated at the actual clipped targets, allowing
any cancellations across slots. A direct scalar
calculation with unrestricted input access is open.

### Information and coordinates

Use the [disjoint lottery](prime_norm_half_lottery.md)
with \(k=166096420,\ X=2^{2k},\ K=2^{k+400}\),
\(m=2^{d+1}W_0,\ d\ge117521799\), with the odd
wheel through \(2^{25}\). Fix the slope, the ten
residue draws \(r_i\) and any independent coins. There
are \(N_*=8380416\) positions in all. The remaining
random word is the common uniform anchor \(0\le a<K\).

Use the signed bijection
\(x=4r+1,\ y=16s+3\) from
[the occupied-class analysis](prime_norm_half_occupied.md).
Here \(s\) denotes the second signed parameter.
For a label \(N\) put
\[
  (N-31)/32=G(r)+F(s),\qquad
  G(r)=2r^2+r,\qquad F(s)=24s^2+9s.
\]
At depth \(p\) group all solutions in an arm by
\(r\bmod 2^p\). Count each group modulo two to
form a vector \(V_p\). Its coordinate sum is the
ordinary parity for that arm. Combining the two
lifts of each key by XOR gives the preceding vector.

Since \(m/32=2^{d-4}W_0\), disclosing
\(v=\max(0,p-d+4)\) low bits of \(a\) gives
exactly the anchor information in the low \(p\)
bits of the normalized target. Put \(h=k+400-v\).
The following bounds on **one key at one position**
apply conditionally for every such disclosure.

### Three ranges of the cut

* For \(p\le d-4+300\) the remaining labels run
  through a progression with step \(m'=m2^v<2^{k-156}\)
  and length \(K'=K/2^v\). Take a positive quadrant
  shell with those endpoints using the half-open
  interval of norm values of length \(m'K'=mK\).
  Its area is \(\pi mK/(8\sqrt3)>X/2^{61}\).
  At the dyadic part of the step each odd positive
  first coordinate has four possible second residues
  because \(N=7\bmod8\). The first coordinate must
  be \(\pm(4r+1)\bmod2^{p+2}\) for this signed key,
  giving fraction \(2^{-p}\) among the odds. The
  sign selection on the second coordinate is unique
  since \(N=31\bmod96\). At three there are six pairs.
  Each further wheel prime \(l\) gives \(l-\chi_{-3}(l)\)
  as in the [shell count](prime_norm_budget.md).
  Use tiles of side \(T=2^{k-110}\). The two monotone
  arcs and axes meet fewer than \(16\cdot2^{110}\)
  tiles, by counting grid crossings. Their total area
  relative to the shell is below \(16\cdot2^{61-110}\).
  In every tile the multiplicity of every residue pair
  relative to \(T^2/(m')^2\) lies between
  \((1-m'/T)^2\) and \((1+m'/T)^2\). Inner and
  outer covers thus give relative error below
  \(2^{-42}\), even after restriction to the key.
  The [directed wheel product](prime_norm_half_occupied.md)
  lies between .999992314219386399 and
  .999992314219386400. The expected count lies
  between \(.999992\,2^{-p}\) and \(2^{-p}\).
  Occupancy probability is at most the latter.
* For \(d-4+301\le p\le k-3\), the odd difference
  quotient of \(F\) fixes one possible second
  residue modulo \(2^p\). The signed rectangle has
  \(2^{k-2}\) consecutive first parameters and
  \(2^{k-3}\) second ones. Each of at most
  \(2^{2k-5-2p}\) pairs fixes at most one anchor.
  Division by \(K'\) gives \(2^{k-401-p-d}\)
  or less, at most \(2^{-68947876}\). The sum
  across all these depths is below \(2^{-230}\).
* For \(p\ge k-2\) each residue pair has at most
  one representative in the rectangle. This gives
  bound \(2^{-h}\), where now \(h=k+d+396-p\).

### Arbitrary nonlinear choice of coefficients

For each arm and cut let a linear space over any
field be specified by the disclosed data. A space
of dimension \(D\) has \(D\) pivot coordinates
whose joint projection is injective. Any nonzero
member must hit at least one pivot. If the true
vector is such a member, at least one underlying
position has a point at a pivot. This conclusion
allows the coefficients in the chosen basis to
depend on the entire input. If choosing among
several spaces, sum their dimensions. Separate
choices of space at every arm and depth are free
within the per-arm, per-depth bound.

For the event of containment anywhere, sum the
conditional occupancy bounds over the pivots and
all positions, then average the disclosures at
each depth separately. For all \(p,h\ge t\) this
gives at most
\[
        N_* D(4\cdot2^{-t}+2^{-230}).                       \tag{1}
\]
The two geometric series run in opposite directions.
For \(D\le2^{67},\ t=153\) this is below \(2^{-60}\).
Choosing the successful arm and cut *after* seeing
the complete anchor is already covered. At any fixed
early cut the first arm alone has probability at least
\[
 x-n(n-1)c-n\epsilon/L>.24613017,\qquad
 n=2^{22},\ x=nU/L,\ c=C/L^2
\]
of odd parity by the [prime and composite bounds](prime_norm_half_lottery.md),
assuming Dirichlet GRH. Here \(L=2^{21}\),
\(U=.2811038975,\ C=.0790194197,\ \epsilon<8.4\cdot10^{-9}\).
If the span of the possible first-arm vectors at
fixed disclosure has dimension at most \(2^{p-25}\),
the pivot hit probability is at most \(n2^{-25}=1/8\).
Thus on a set of disclosures of probability above
.12113017 the dimension exceeds \(2^{p-25}\).
At \(p=117521795\) this exponent is 117521770.

If the output names a subset of the support of a
vector in the space of weight at most \(B\), take a basis of the
span of all such sparse vectors from among them. Its
union of supports has size at most \(BD\), and covers
every possible list. Replace \(D\) in (1) by \(BD\).
For \(B,D\le2^{67}\) take \(t=220\) to obtain the
same \(2^{-60}\) bound on hitting even one true point.
An uncharged high-data change to the dictionary can
invalidate this reasoning, as two different coordinate
lines already show on the vectors \((1,0),(0,1)\).

### Approximate predictions and actual prime proposals

Permit individual branch probes at \(p,h\ge153\)
in nondecreasing depth order. A probe can report
everything at that key in the arm and gives a fixed
empty reply on absence. Use at most \(2^{67}\)
distinct keys per depth and arm. Before the first
hit all choices follow the empty transcript, so
(1) bounds the chance of any hit by \(2^{-60}\).
In this calculation the lists at a given depth can
depend only on its own permitted disclosure. The
final decision on the empty path can use **all**
but the top 153 anchor bits. The path itself must
be computed from permitted information. A free
high-input choice of path could transmit a slot
number. Allowing \(b\) extra bits of arbitrary
advice costs a factor of \(2^b\) in the hit bound
by taking the union of all possible empty paths.

Set \(H=2^{153},\ R=K/H\). For the final visible
data let \(q_j\) denote the probability of a prime
at position \(j\) conditional only on the fixed
slope, residues, coins and final low prefix. Simulate
empty replies regardless of truth when defining the
menu. This leaves every hidden completion uniform.
Two independent
hidden completions use anchors \(a,a+tR\),
\(|t|<H\). For each signed \(t\), the valid first
anchors form an interval of length \(K-|t|R\).
The normalization across all such pairs is \(KH\).
At \(t=0\) use the single upper \(u'= .2811039304/L\).
Otherwise apply the [fixed-gap large sieve](prime_norm_prefix_message.md)
at \(Q=2^{83048000}\) to that interval with
gap \(mtR\). The bound on the number of pairs
is \(\eta(K-|t|R+Q^2)\), with
\(\eta=7.15\cdot10^{-13}\). Indeed \(0<|t|R<K\)
and all relevant labels exceed \(Q\). Summing
before dividing gives
\[
       E q_j^2\le u'/H+\eta(1+2Q^2/K)=:\delta,
             \qquad Q^2/K=2^{-820}.
\]
For a menu of at most \(2^b\) positions the
probability that any is prime is at most the
sum of the largest \(2^b\) conditional probabilities.
Cauchy–Schwarz and averaging give the final upper
\(\sqrt{2^b N_*\delta}+2^{b-60}\), below **.002448**
without advice and **.443110** with 15 bits. The
16-bit bound is .626652, leaving that case open.

For the first arm put \(\mu=\sum_{j=1}^n q_j\).
For different positions of this arm,
\(E q_i q_j\le c\). Indeed, at fixed \(t\) use the
[paired-slot calculation](prime_norm_half_lottery.md)
with the first anchor clipped as above. The second
intercept has the extra \(mtR\), a multiple of
the wheel, and the step has the same prime support.
The frozen first index still leaves a single slope
interval. Summing the main terms over \(t\) gives
exactly \(H\) companions for every first anchor.
The additive error normalized over all shifts is at
most twice the original bound because there are fewer
than \(2H\) shifts. This fits the same directed
slack. These different-slot estimates average over
the slope as well as the anchor.

Let \(P\) be the conditional probability of odd prime
count in the arm. Then \(P\le\mu,\ E P\ge x-n(n-1)c\).
With \(y=nu'\) we have
\[
 E(\mu-x)^2\le n\delta+n(n-1)c-x^2=:\sigma^2,
 \qquad E(\mu-x)_+\le(\sigma+y-x)/2 .
\]
For \(1/2<x<1\),
\(x\min(P,1-P)\ge(1-x)P-(\mu-x)_+\).
For \(P\le1/2\) use \(x\ge1-x\), and for larger
\(P\) use \((\mu-x)_+\ge P-x\).
Thus even the best prediction from the visible
data has ordinary parity error at least
\[
 \frac{(1-x)(x-n(n-1)c)-(\sigma+y-x)/2}{x}
          -n\epsilon/L-2^{-60}>.19012 .
\]
This last result assumes zero extra advice bits,
since one such bit can convey the parity itself.
The selection and error arguments were developed
with an independent prime-researcher audit.

### Controls and cost

Run [the replay](prime_norm_half_lottery_pivots.py)
with the [single-thread command](prime_norm_half_mix.md)
using this script name. For labels
\(127+m'(a+(r+4i)\Delta)\), take steps 480 and
1920, \(a<16,\ r,i<4,\ \Delta=1,3\) and depths
one through eight. All 2,048 folds agreed with
positive counts and Euler parities. The 1,264
panels included 16 through the common cut and
24 with moving pivots at depth two. There were
871 instances of overlap with earlier slots and
894 nonzero vectors of even total. All 88 binary
subspaces at widths two to four passed 326 sparse
bounds, 273 strictly. On all 4,096 tables of
three flags at four completions, the checks included
12,288 clipped shift identities and 8,192 menu
bounds. One advice bit could correct 3,584 panels
with positive parity error. The directed physical
variance upper is .000002997610. Two runs used
.37 M4 CPU seconds, .45 summed wall seconds and
33,701,888 bytes peak RSS.

The [single-series schedule](prime_norm_half_lottery.md)
still has over \(2^{k+377}\) eligible prime anchors
per position and slope under GRH with zero prior
exclusions. Its .51135841 floor requires all
remaining work within 16,112,821–17,635,955 seconds
after input, setup, charged visits, reserve, primary
and independent replay. The intermediate access
tests above grant every basis and listed probe for
free, including the cost of choosing every key.
Even one explicit bit per \(2^{67}\) entries at
320 GB/s takes over 57 million seconds. Neither
the completion arguments nor these checks supply a
priced reader of the aggregate parity.

