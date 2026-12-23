# Locating one true odd slot from a weighted row

## Scope · 2026-12-19

Keep the [whole-wheel starts and credits](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md).
Try to replace the 18 adaptive localization bits by a fixed
binary vector. The target is a genuine prime occurrence at
one of the **true** addresses. An odd answer in the other
dyadic lift has no such credit.

A deterministic 127-bit vector suffices under the earlier
moment bounds and loss budget. Its weights have Boolean
degree at most three in the 18 bits of the signed slot tag.
A 26-bit randomized compression uses 108 extra random bits
per schedule. A 23-bit version uses a larger random table.
These are output widths. The cost of obtaining the weighted
sum is open. All estimates here are paper calculations.

## What small dyadic moments can see

At production the [complete slope blocks](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgalois.md)
have \(k=55745323\) bits per slope coordinate, with one
fixed class \(\beta_0\bmod8\) on each chart. Normalize
the block label to
\[
           c=(\beta-\beta_0)/8\bmod 2^m,\qquad
           m=k-3=55745320.
\]
This is a bijective relabeling of the three free input
parameters at precision \(m\). Let \(\Delta_c\) be the
signed difference of true and opposite integer counts in
this block. With the integer signed bins \(B_\alpha\) of
the trace formula and \(T=167235963\),
\[
       \sum_{\alpha=\beta\bmod 2^k} B_\alpha
                       =2^{T-1}\Delta_c.                    \tag{1}
\]
Indeed the primitive contribution is \(\Delta_c/2\)
after dividing the orbit sum by \(2^T\).

For \(t\ge1\), ordinary integral polynomial weights modulo
\(2^t\) see only \(c\bmod 2^t\). Even integer-valued
polynomials of degree at most \(d\ge1\) in each coordinate
see only
\[
                     c\bmod 2^{t+\lfloor\log_2 d\rfloor}.
                                                               \tag{2}
\]
This includes binary Hasse weights and integral affine
changes of their inputs. Expand an integer-valued polynomial
in products of binomial polynomials using successive forward
differences, which give integral coefficients. For
\(h=t+\lfloor\log_2 d\rfloor\), Vandermonde's identity gives
\[
 \binom{x+2^h}{q}-\binom{x}{q}
   =\sum_{v=1}^{q}\binom{2^h}{v}\binom{x}{q-v}
   =0\bmod 2^t,\qquad 0\le q\le d .
\]
Here \(v_2\binom{2^h}{v}=h-v_2(v)\) for \(1\le v\le2^h\),
since \(\binom{2^h-1}{v-1}\) is odd. At \(x=0\),
\(q=2^{\lfloor\log_2 d\rfloor}\), a shift by \(2^{h-1}\)
has valuation exactly \(t-1\), proving sharpness.

There are two separate effects.

* Apply such weights directly to the **full** normalized
  slopes \((\alpha-\beta_0)/8\) before division. Whenever
  \(t+\lfloor\log_2 d\rfloor\le m\), each weight is
  constant modulo \(2^t\) within a block. The entire
  weighted integer sum of signed bins is therefore zero
  modulo \(2^t\) by (1). For exact block-constant weights
  this vanishing holds through \(t=T-1\).
* Grant exact division in (1). Even for a single occupied
  block, arbitrary labels \(c\) and \(c+2^{m-1}e_1\)
  cannot be distinguished by moments satisfying
  \(t+\lfloor\log_2 d\rfloor<m\). At \(t=64\) one needs
  \(d\ge2^{55745256}\) to distinguish all such pairs.
  Binary moments also identify the signs \(+1\) and
  \(-1\) with each other. Adaptive choices from the same
  family give identical replies on the two formal inputs.

This is a query obstruction on arbitrary sparse block data.
It does not prove both alternatives occur at the same
admissible physical start. Dividing a coordinate by a large
power of two after learning a prefix, or querying a high
bit directly, changes the weight family.

## True slots and the two lifts

Put \(q=65536,\ R'=T'/q,\ D=2^{111490646}\). At a fixed
start \((x_0,y)\) write \(A_i\) for the exact nonnegative
representation count at \(x_0+iR'\) and \(B_i'\) for
the count at \(x_0+iR'+D/2\). Use zero outside the physical
cut. The two positions have the same quotient \(i\) in
the high strip of the trace calculation. At each binary
weight \(w_i\) define integer sums
\[
 C_w=\sum_i w_i(A_i+B_i'),\qquad
 \Delta_w=\sum_i w_i(A_i-B_i').
\]
The desired output is bit one of \(C_w+\Delta_w\), so
modulo four in these **normalized** counts suffices.
With the raw orbit sums the same output is bit \(T\) of
\(2^{T-1}C_w+\sum_\alpha B_\alpha^{(w)}\) across the charts.
The weight must be applied to the physical high strip in
the masked sum, including both lifts before their signed
cancellation. Binary reduction of \(\Delta_w\) alone
returns an XOR contaminated by the opposite lift.

Let \(S=\{i:A_i\text{ odd}\}\). Each proposed vector
is the XOR of the slot weights over \(S\), so all even
representation counts cancel. The extraction of \(i\)
from the high strip is part of the input cost. Low
polynomials of the slope coordinates alone do not supply
these weights.

### Bounded integer recovery in an odd word

The high carry in a direct binary evaluation can be avoided
at a small, quantified loss on the sampled rows. Work in
\(\mathbb Z/L\mathbb Z\), \(L=2^{48}-1\). From the exact
integer trace identity each true channel satisfies
\[
 \sum_i w_i A_i =
    2^{47} C_w + 2^{(-T\bmod 48)}
                  \sum_\alpha B_\alpha^{(w)}\pmod L .        \tag{3}
\]
The sum again runs over all charts. Division by a power of
two is a rotation of a 48-bit residue, with the all-one
word reduced to zero. Intermediate signed sums can be
reduced immediately modulo \(L\). This step uses only
integer signed bins and their normalization, after the
complex phases have been combined. The modulus need not
be prime.

Take the least nonnegative residue in (3) before reading
its parity. For every zero-one channel its true integer
value is bounded by the number of true raw representations
on that row. The [two-lift mean](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md)
gives an upper of 72322 per start. Across all 386
draws the expected sum is below \(2^{25}\). Markov's
inequality gives a **single** overflow debit below
\(2^{25}/(2^{48}-1)<2^{-22}\), simultaneously for every
channel on every row. Even adaptive zero-one channels
are bounded by the same sum. The opposite lift cancels
in (3) before the range argument. There is no assumption
on the size of any intermediate orbit or alias count.

This replaces the long carry by one 48-bit accumulator
per binary channel and a small failure debit. For example,
127 channels need 762 packed bytes per accumulator vector.
The coordinates, phases and bin addresses still require
their original precision. The number of orbit or block
evaluations remains to be priced.

## Singleton credit and the stopping rule

Use \(Z,Z_c\) for the whole and credited true prime counts
above the tiny cutoff. On each draw
\[
        [Z=Z_c=1]\ \ge\ Z_c-Z_c(Z-1).
\]
Thus the [previous lower and cross-pair upper](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md)
already give probability at least \(a=A-B\) of a credited
singleton, with \(.001808<a<.001809\). Replacing the
credited count by the full count in the pair calculation
gives
\[
 E[Z(Z-1)]\le B_{\rm all}<.00370 .
\]
Indeed the common multiplier in \(B<.00162936\) is now
applied to \(25030088017312\) instead of \(11048317232528\).
Their ratio times .00162936 is below .00370, including
the earlier rounding allowances. As before debit all
odd composite, tiny, proof and sampling exceptions by
\(386f\). Outside them the marked support is precisely
the set of prime occurrences.

Every decoder below accepts a singleton, skips even rows,
and continues on a failed syndrome check. Stop at its
first acceptance and budget a single rigorous proof and
independent replay. To charge a misleading acceptance,
thin the credited singleton event to probability \(a\)
on each of the 386 independent draws, using independent
coins in the proof only. A bad row can lose a credited
success only if it precedes the first retained singleton
and a retained singleton occurs later. If its single-row
probability is at most \(p\), sum over its possible
positions for the following loss bound.
\[
 p\,L(a),\qquad
 L(a)=\sum_{i=1}^{386}(1-a)^{i-1}
               (1-(1-a)^{386-i})
      =\frac{1-(1+385a)(1-a)^{385}}a <88 .                 \tag{4}
\]
The inequality uses
\((1-a)^{385}\ge\exp(-385a/(1-a))>\exp(-.7)>.496\).
One random checksum seed may be shared across all draws.
For each summand the events on earlier and later rows
are retained prime singletons, independent of that seed
and the current row. This avoids assuming independence
between checksum failures. Charge the global \(386f\)
separately, without conditioning the row law on its
absence.

## Deterministic one-word syndrome

Use the [earlier odd power sums](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md)
as a singleton test. Label each physical slot by the
18-bit word \(i+2q\), interpreted as a field element
\(w_i\in\mathbb F_{2^{18}}\). The padded endpoint
\(i=-2q\) is outside the cone since
\(2q-1>\sqrt2 q\). All active tags are distinct and
nonzero. A concrete basis takes
\[
 F=\mathbb F_2[z]/(z^9+z^4+1),\qquad
 \mathbb F_{2^{18}}=F[X]/(X^2+X+1)
\]
with the low nine bits as the constant coefficient in
\(X\). For the first modulus successive squaring gives
\(z^{256}=z^7+z^5+z^2+1\) and \(z^{512}=z\).
A root in \(\mathbb F_8\) would be nonzero and satisfy
\((z^2+z+1)^2=0\) by \(z^7=1\), impossible.
This excludes the proper divisor degrees of nine.
The second modulus is irreducible since \(3\nmid511\).

Request the count parity and the seven words
\[
       p_d=\sum_{i\in S} w_i^d,\qquad d=1,3,5,7,9,11,13 .
\]
These are **127 binary channels**. For an odd row propose
the unique index given by \(p_1\). Reject a tag outside the
actual cone or at a hole modulo three. Accept only if
\(p_d=p_1^d\) for all six remaining powers. Squaring is
binary linear, so every output weight has Boolean degree
at most three in the raw 18 bits. All weights together
use at most \(1+18+153+816=988\) distinct squarefree
monomials, including the count.

If a nonsingleton with \(|S|\le13\) passes, take its
symmetric difference with the proposed singleton.
It has between one and fourteen nonzero distinct tags.
Its sums of powers one through fourteen all vanish,
since the even ones follow by squaring. For \(v\) such
tags the first \(v\) equations have an invertible
Vandermonde matrix multiplied by the diagonal of the
tags. They cannot annihilate the all-one vector.
This proof also covers a proposal belonging to \(S\).

The first potentially misleading odd row therefore has
at least 15 primes. By (4) its schedule loss is below
\[
                 88\cdot .00370/(15\cdot14)<.001551 .
\]
There is no additional per-candidate query. A compressed
rank version uses **120 bits** with seven 17-bit words.
Indeed the cone has at most \(\lceil2\sqrt2 q\rceil=185364\)
consecutive integer slots, of which at most 123576 survive
the hole at three. Use their one-based ranks in any
17-bit field basis. This changes the cost and Boolean
degree of forming the tags on the original slot bits.

### Limits of deterministic binary summaries

Count parity is included in the binary linear sketch.
For exact recovery of some active index on every odd
support of size at most 13, or guaranteed acceptance of
singletons with safe rejection allowed otherwise, the
kernel contains no nonzero vector of weight at most 14.
Every kernel vector has even weight. Changing the
singleton at any one of its occupied coordinates by
that vector gives the same sketch on an odd support
missing the required output. Thus all subsets of size
at most seven have distinct sketches. For rows with
at least \(2^{16}\) active indices this requires at
least 100 bits, since \(\binom{65536}{7}>2^{99}\).
Such rows occur for \(y\ge3T'/4\). With unrestricted
odd supports the same argument forbids every nonzero
kernel vector, requiring at least one bit per slot.
These bounds concern a fixed linear sketch and arbitrary
supports.

## Two randomized alternatives

* **26 bits, cubic weights.** Keep parity and \(p_1\)
  on the raw 18-bit tags. For the other six powers
  choose six independent uniform field coefficients
  \(\eta_d\) once from 108 fair bits. Return seven
  fixed basis coordinates of \(\sum_d\eta_d p_d\).
  Check them against the corresponding expression on
  the proposal. For any odd nonsingleton of size at
  most 13, a nonzero power discrepancy makes the
  projected discrepancy uniform on seven bits.
  Larger rows are charged in full. The schedule loss
  is below
  \[
       88\cdot .00370\left(\frac1{15\cdot14}
                       +\frac1{3\cdot2\cdot128}\right)<.00198 .
  \]
* **23 bits, table weights.** Keep parity and the
  17-bit XOR of the one-based active ranks. Assign
  independently uniform five-bit checks to all
  \(2^{17}-1\) possible ranks once, at a cost of
  655355 fair bits. Compare the XOR of their checks
  with the proposed rank's check. The symmetric
  difference on a wrong singleton claim is nonempty,
  giving collision probability \(1/32\). Every odd
  nonsingleton has at least three primes outside the
  charged exceptions. The schedule loss is below
  \(88\cdot .00370/(3\cdot2\cdot32)<.001696\).

## Invocation prices

Each of these losses, even with the extra \(2^{-22}\)
for odd-word recovery, fits **inside** the prior .002
joint reader allowance. Any other acquisition errors
must share the remainder. With exact weighted answers,
the prior conditional .5007047600 floor follows from
\(1-(1-a)^{386}-.002-386f\), including the prior GRH
and independent-start assumptions. The proof, replay,
reserve and setup charges are unchanged.

* Packing every root into one vector gives 386 vector
  invocations. The search allowance of
  15612801–17612443 T4 seconds permits 40447–45628
  whole seconds per **complete vector**, including all
  common setup, transforms, decoding and retries.
  It improves on 404 equally priced scalar calls only
  if the vector price is below \(404/386\) scalar prices.
* Alternatively, take the 386 count parities first as
  needed and request the 126 other deterministic bits
  only on odd roots, at most four times. Exhausting
  the cap before a retained singleton requires four
  earlier odd nonsingletons on the clean event. The
  additional probability is below
  \((386\cdot .00370/6)^4/4!<.000134\) by the independent
  draws and the factorial moment bound. The two losses
  together are below .001685. Compared with the 18
  previous lifts this allows up to 4.5 scalar prices
  per extra vector at break-even, including any reused
  intermediate data and the cost of holding it.

The earlier 280-bit list and the [quadratic list](quadratic_line_radius_strip_singular_grid_cmspinoddeisforce.md)
use different populations or power sets. The present
calculation uses the full-row pair bound and one-sided
singleton acceptance on the current wheel. No method
has yet been timed for obtaining the true weighted
moments within either price.
