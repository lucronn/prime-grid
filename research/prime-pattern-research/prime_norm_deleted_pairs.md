# Reading a row by deleting individual Euler factors

## Protocol · 2026-12-20

Return to the [two full rows and shared slope](prime_norm_shared_phase.md).
Replace geometric extension-field phases by a **binary**
Euler product with a small number of explicit factors
removed. Allow consecutive coarse coefficients spaced
by the slot step \(g=s/24\) and no other changed
coefficients of the input. Require a concrete decoder
and an accounting of every position, full proof,
independent replay and both reader calls. Count the
number of coefficient requests and the physical degrees.
A short output alone gives no discovery acceleration.

* For a singleton, test the proposed degree 58 and 61
  deletions at widths \(2^{21}-1\) and \(2^{22}-1\).
  Use orders \(3,5,7,11,13,19\) with extra root-one
  multiplicity three at the larger width. Prove or
  refute minimality for the complete binary shift
  register of a product of deleted factors. Check the
  preceding budget by an integer prime-power recursion.
  Test parity and automatic zero detection separately.
* For a guaranteed pair compare the ten odd factors
  \(3,5,7,11,13,17,19,23,29,31\) and the replacement
  of three by nine. Test a dyadic multiplicity product
  bound and the exact minimum collision span. Use
  the same binary register and a deterministic pair
  lookup. Verify the ordinary Euler extraction on
  small labels, with a missing deletion and an index
  error as controls.
* For a shorter read deliberately allow pair collisions.
  Use the first eight of those factors, both choices
  at three, alone and with one extra deletion at two.
  Charge each possible lost pair by the GRH pair cap
  from the original population. Two prime-researchers
  supplied preliminary counts and structural arguments.
  Independently count rectangle collisions by weighted
  divisibility inclusion and exclusion. For skew shapes
  use the symmetric three-variable coordinates and
  enumerate the odd divisibility assignments. Compare
  every count with direct finite binary syndromes on
  toy schedules, multiple lengths and repeated factors
  at one. Try dropping skew shapes, dyadic constraints
  or the translation count. Require a net floor above
  .50 after .002 per whole row on top of the previous
  losses. Use worst-path costs. No empirical transfer,
  production coefficients, cloud or GPU.

### Follow-up after the first collision counts

The union bound on the degree-98 and degree-100
registers did not clear .50. Test lexicographic
decoding of the two reversed positions, retaining
the pair starts already lost to earlier collisions.
A prime-researcher proposed merging these intervals
and supplied development totals. Check the exact
lost-pair count against direct enumeration on every
toy above. Try an independently implemented strided
minimum calculation at degree 98. Require agreement
with the independent integer count, positive effects
of de-duplication and a net floor over .52 after the
additional reader charges. Check a cheaper register
by dropping the largest odd factor and test whether
the sum of the pair caps remains sufficient. Charge
the decoder's search through all singletons twice
if two rows need it.

### Decoder refinement before the second run

For degree 98, all lags should reduce to the parity
tables at \(8,3,5,7,11,13,17,19,23\). In the case
of a pair, divide its difference by the product of
the invisible periods. The visible periods give its
sum and signed normalized differences. Try all signs,
then use just the smallest feasible sum per difference.
Verify the earliest pair on direct small parity tables
and all visible-subset boundary types at physical
width. Compare a wrong orientation and omission of an
invisible modulus. Price both paths and keep the
original table scan as a control.

## Eight deletions and a 98-bit read

For two rows of \(n=2^{22}-1\) positions the
[shared-slope model](prime_norm_shared_phase.md)
gives **.53317527** with the eight deletions
\(3,5,7,11,13,17,19,23\), including the .002 error
allowance on each whole row. This allows ambiguity
on some pairs and counts exactly which pairs the
decoder loses. Dropping 23 already spends too much
of the pair budget on one type of collision. Adding
29 and 31 and replacing three by nine gives full
pair recovery and **.57510896**. These are conditional
floors if the required coefficients can be acquired.
No such rate has been demonstrated.

### Binary register

Write \(T=q^g,\ g=s/24,\ I=(N_{n-1}-7)/24\).
For \(D(T)=\prod_j(1+T^{b_j})\) of degree \(d\)
the requested bits are
\[
       Y_j=[q^{I-jg}]E(q)^7/D(q^g),\qquad 0\le j<d.
\]
All operations are in characteristic two. A binomial
deletes one Euler factor at index \(gb_j\) from one
copy of the product. Repeated binomials can be packed
as powers of two by Frobenius. An impulse at position
\(i\) has reversed age \(t=n-1-i\). The low origin
gives response \([T^{t-j}]1/D\), with negative
coefficients zero. The register in the polynomial
basis is exactly
\[
       W=\sum_{j<d}Y_j\sum_{a=0}^j D_a T^{j-a}
        =\sum_{\text{marked }i}T^{n-1-i}\pmod D .
\]
Indeed the omitted higher terms of the convolution
of \(D\) and the reciprocal above degree \(d-1\)
amount to multiples of \(D\) when reducing \(T^t\).
Equivalently, the impulse vectors through age \(d-1\)
invert by triangular convolution, and both sides
satisfy the recurrence of the reciprocal thereafter
because \(D\) is reciprocal. Thus the \(d\) registers
are related by an invertible linear map. The value
at one records the parity of the number of marks.

### Singleton optimum for deleted binomials

Let \(m=\sum_j 2^{\nu_2(b_j)}\) and let \(Q\) be
the lcm of the odd parts of the indices. The order
of \(T\bmod D\) is \(Q\) times the smallest power of
two at least \(m\). Each odd binomial is squarefree,
one is a common root, and no other multiplicity
exceeds that at one. This also follows by testing
divisibility into \(1+T^r\). Singleton tags are
distinct precisely up to this order.

For the best order at a fixed degree budget first
split every even index into copies of its odd part.
Split any coprime odd factors \(a,b>1\) of an index
\(ab\) into separate indices. This reduces degree,
preserves the odd lcm and can only increase the
multiplicity at one. Replace redundant powers of
a prime by ones and fill any leftover degree with
ones. It therefore suffices to choose distinct
odd prime powers of different bases, costing their
sum, then fill the balance with ones. The number
of chosen powers is part of the state. The
[integer replay](prime_norm_deleted_pairs.py) retains
the largest odd product for each cost and count.

| Width | Minimum degree | Best order one degree earlier | Achieved order |
|---:|---:|---:|---:|
| \(2^{21}-1\) | 58 | 2,042,040 | 2,282,280 |
| \(2^{22}-1\) | 61 | 4,084,080 | 4,564,560 |

Use \(3,5,7,11,13,19\), adding indices 1 and 2
in the second case. This optimum concerns the full
binary lag register of a deleted product. A general
field phase has a different cost. Four degree-58
rows have the same .51688106 conditional floor
after reader errors as the four singleton rows
of the previous experiment.

### All pair collisions

Consider pairwise coprime odd indices \(q_j>1\),
product \(Q\), and additional factors at one.
Take \(m\ge2\) for the total multiplicity at one.
Assume singleton tags are injective. A pair cannot
equal a singleton by parity or a blank by injectivity.
Distinct pairs with equal tags are disjoint, so
guaranteeing even one correct position on all pairs
requires distinguishing them.

An alias corresponds to a four-set with sorted gaps
\(x,y,z>0\), up to translation. Its polynomial is
\(1+T^x+T^{x+y}+T^{x+y+z}\). Divisibility by
\((1+T)^2\) implies \(x\equiv z\bmod2\).
Reflect if needed to take \(x\ge z\), and put
\[
   u=(x-z)/2,\qquad v=(x+z)/2,\qquad w=v+y.
\]
Now \(0\le u<v<w,\ v+w<n\), and the exponents
are \(0,u+v,u+w,v+w\). Reducing modulo \(1+T^{q_j}\)
requires that these four residues occur in pairs.
For odd \(q_j\) this is equivalent to at least two
of \(u,v,w\) being divisible by \(q_j\), by checking
the three possible matchings. This works for odd
prime powers too.

Write \(a,b,c\) for the powers of two dividing
\(u,v,w\), sorted from smallest to largest, using
infinity at zero. The exact multiplicity at one is
\[
       a+b\quad(b<c),\qquad 2b\quad(b=c).
\]
Indeed the four-term polynomial is the sum of the
three pairwise products of \(1+T^u,1+T^v,1+T^w\).
If \(b<c\) the first leading term is unique.
If \(a<b=c\) the two equal-order factors sum to
order at least \(2b\), leaving their product as
the leading term. When all three orders agree,
three leading terms add to one.

For a collision with \(u>0\), select the two
coordinates of highest orders at one. Their sum
is at most \(v+w\), their orders sum to at least
\(m\), and each odd modulus divides at least one
of them. Thus a rectangle \(u=0\) collides with
no larger span. Conversely any two unequal positive
sides with those properties give a collision.
Partition the odd factors between products \(A,B\).
The exact minimum span is
\[
    \min_{AB=Q,\ h,k\ \text{powers of two},\ h+k\ge m}
                   (hA+kB)
\]
where factors are kept whole and assigned once.
The two sides differ since \(Q>1\) and the odd
products are coprime. At \(m=10\), \(hk\ge16\),
so \(16Q>(n-1)^2/4\) suffices. The first ten odd
primes through 31 have degree 158 and minimum span
2,533,373. Replacing three by nine gives degree
164 and minimum span 4,387,918. These certify the
two widths, respectively.

### From aliases to an exact lost-pair count

A class of \(r\) pairs loses \(r-1\) to a canonical
decoder. The bound \(r-1\le\binom r2\) charges
three comparisons per translated four-set.
For rectangles, sum \(n-v-w\) over \(0<v<w\)
with \(v+w<n\). At each odd factor use
\([q\mid v]+[q\mid w]-[q\mid v][q\mid w]\).
For powers of two use the union of the minimal
pairs with sum at least \(m\), subtracting the
overlap with the preceding step. The weighted sum
over positive multiples is an arithmetic series in
the second variable at each first multiple. Remove
the diagonal and halve for symmetry. For \(u>0\)
assign each odd factor to a required pair of the
three coordinates, breaking a three-way tie by
the first assignment. Enumerate multiples, check
the exact order at one and count both orientations
with \(n-v-w\) translations. The resulting bounds
after the reader debits are as follows.

| Degree | Odd factors through 23 | Extra index | Rectangles | Skew | Floor by comparisons |
|---:|---|---:|---:|---:|---:|
| 98 | First eight | none | 1,549,899,576,254 | 13,813,251,696 | .45392408 |
| 100 | First eight | 2 | 1,018,571,313,416 | 1,468,643,358 | .49605773 |
| 104 | Nine replaces three | none | 516,539,246,229 | 277,280,554 | .53505663 |
| 106 | Nine replaces three | 2 | 334,315,720,597 | 1,757,748 | .54919997 |

Choose the lexicographically smallest pair of
reversed ages. An ambiguity loses a given pair
exactly when some matching pair starts earlier.
For each oriented shape the following intervals
of starts are lost, with exclusive upper endpoints.

| Separation | First lost start | End |
|---:|---:|---:|
| \(z\) | \(x+y\) | \(n-z\) |
| \(y+z\) | \(x\) | \(n-y-z\) |
| \(y\) | \(x\) | \(n-y-z\) |

These are the three partitions of four sorted
positions. Take the union separately at each
separation. For all rectangles the first two rows
are suffixes and the last intervals are nested
around a common midpoint. Track just two minimum
starts per separation. In the replay each product
partition updates a strided suffix array. Multiples
of the larger product generate compatible partners
and update the centered minima by absolute difference.
Merge the 18,168 oriented skew shapes at the end.

Degree 98 loses exactly **1,623,277,942,421**
pairs among \(\binom n2\) possibilities. A second
implementation by a prime-researcher agreed. With
only the first seven odd factors, rectangles alone
lose 7,150,709,063,881 pairs. The preliminary suffix
count alone was 1,810,730,670,364. Including central
losses rules out a .50 certificate from this debit
at degree 75, even before counting skew shapes.

### Decoding without a large inverse table

For degree 98 the product is the polynomial lcm of
\(1+T^q\) at \(q=8,3,5,7,11,13,17,19,23\).
The odd binomials share only \(1+T\), with
multiplicity eight supplied at one. Reducing \(W\)
at each modulus therefore gives exactly the parity
of the marked ages in each residue. For a singleton
use CRT on its unique residues. For a pair, each
table is empty or has two residues. Reject invalid
tables or an out-of-range result.

Let \(H\) be the product of empty periods and \(R\)
the product of visible periods. The age difference
\(\delta>0\) is divisible by \(H\), and
\(0<\delta/H<n/H<R\). Try both orientations of
each visible pair. They give the residues of
\(\delta/H\) after multiplying the signed differences
by \(H^{-1}\) at every visible modulus. The sums
give a single residue for the total age \(S\bmod R\).
For each recovered \(\delta\), choose the first
\(S\ge\delta\) of the right parity. For odd \(R\)
there is one solution class modulo \(2R\). If \(R\)
is even, also test \(S+R\) since dividing by two
can lose a bit. Check the two ages \((S\pm\delta)/2\)
against every table and the width. Later lifts by
\(2R\) preserve all tables, so keep the earliest
feasible pair. There are at most 512 sign choices,
each with at most two trials. The modulus product
is 892,371,480. All this decoding fits small integers.

A fallback for any of the designs stores the \(n\)
singleton words and their positions, then scans
first ages in order and looks up the complement.
For degree 164, 21 raw bytes and a four-byte index
per entry cost under 100 MiB before indexing.
Scanning both rows would cost at most 8,388,606
probes. The degree-98 CRT decoder avoids that table.

### Pricing and replay

Keep the [affine TF25 constants](prime_norm_shared_phase.md)
under Dirichlet GRH, no previous exclusions and
one shared slope with independent anchors.
Let \(\ell\) be the lost pair count times \(C/L^2\),
where \(C=.0790194197,\ L=2^{21}\). This is an
upper bound on the unconditional chance of a lost
two-prime pattern by the slot-pair bound. It requires
no uniformity within pairs. At fixed slope with
mean \(\mu\), factorial moment \(f\), blank
probability \(e\) and lost probability \(l_b\),
the credited success on a row is at least
\(\mu-f/2-l_b\). Multiply the actual nonnegative
credit by \(1+e\ge2-\mu\) before substituting this
lower bound. The result increases in \(\mu<1\).
Average last. Consequently the floor with
\(u=nU/L\) equals the previous two-pair certificate
less \((2-u)\ell\) and the two .002 reader charges.
The [ordinary composite tail](prime_norm_prefix.md),
distance and .002002 execution loss already enter
the previous certificate. At degree 98,
\(\ell<.029165331\), giving **.53317527**.
A pair with many alternative matches is charged
at most once in the actual loss count.

With one T4 primary and independent signed replay,
one M4 thread, the previous handoffs, inputs,
position charges, setup and 75 reserve days, the
whole reader including decoding and retries still
has 16,196,724–17,719,794 seconds. If each bit
costs the same, the 196 requested coefficients
average **22.95–25.11 hours each**. At 328 bits
the allowance is 13.72–15.01 hours each.
The degree in \(q\) is \(dg\), with
\(g>2^{2k-31}\). The current decoder cannot
supply these coefficients at the required rate.

The [replay](prime_norm_deleted_pairs.py) matched
3,360 small norm slots and 96 full registers.
All 96 missing-deletion and wrong-index controls
failed. Across 260 toy windows it confirmed 303,277
translated collisions including 89,764 skew, and
284,218 lost pairs. Ignoring translations changed
102 skew counts and dropping dyadic restrictions
changed 190 rectangle counts. All 3,400 toy pair
tables decoded to the earliest pair, with 2,748
failures at one fixed orientation and 433 omitting
the hidden product. At physical width 45 polynomial
pair checks and 936 visibility and boundary checks
passed. The latter took .0612 CPU seconds including
verification. A prime-researcher checked 422 windows
and 374,149 toy pairs independently. Another supplied
the symmetric coordinates and multiplicity proof.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_deleted_pairs.py
~~~

Four low-priority M4 runs including development
controls took 4.54 CPU seconds and 4.82 summed
wall seconds, peak RSS 94,519,296 bytes. No
production coefficients, target proofs, GPU
or cloud.
