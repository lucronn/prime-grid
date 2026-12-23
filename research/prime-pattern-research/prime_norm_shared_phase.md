# One phase on four rows, or two adaptive geometric reads

## Protocol · 2026-12-20

Use the [fixed affine wheel](prime_norm_prefix.md) through
\(2^{25}\), with residue three at seven as in the
[mixed read](prime_norm_half_mix.md), zero prior exclusions,
one common slope and independent anchor words. Return to
the ordinary mark on \(N=31\bmod96\) to control the entire
square tail under Dirichlet GRH. The open task is to compute
the required sums affordably. A probability floor or a short
recurrence alone earns no speed credit.

* Primary proposal from the [previous experiment](prime_near_shared_dilates.md).
  Give four rows \(2^{21}-1\) positions each. Use one
  common degree-21 field phase. Decode the first nonzero
  word and credit only a singleton on the first occupied
  row. Compare three rows and the earlier 45-bit mixed
  answer. Require over .51 after the ordinary composite,
  proof-distance and execution debits. Require a proof
  that treats row counts as independent only after fixing
  the shared slope. Challenge it with a conditional mixture
  attaining the worst count bound.
* A prime-researcher proposed two rows of \(2^{22}-1\)
  positions. Read the first power sum of A. If nonzero,
  read the cubic sum of A and solve for one or two tags.
  If zero, read the first sum of B and decode a singleton.
  Give no credit for larger supports. Require .505 after
  the previous debits and at least .50 with an additional
  .002 error per required field read. Compare the
  neighboring lengths at the .50 boundary. Check a
  21-bit three-row version with a possible cube on each
  of the first two rows and a final linear backup. As a
  one-phase alternative, if a sum is nonzero, query the
  sum on a half instead. Credit singletons and pairs
  across the cut. Test whether the two-read version
  can clear .50 with the same moment information.
* Keep the [GRH constants](prime_norm_split.md) and
  inspect the credited event exactly, including
  conditional laws with only blanks, singletons, pairs,
  triples and higher counts. Test both count formulas
  on a grid of rational mixtures. Include an adversarial
  slope shared by all rows, compare with using averaged
  singleton and blank probabilities as if independent,
  and seek endpoint attainment. Use proof and independent
  signed replay costs, actual number of anchor and slope
  bits, 75 reserve days, input at 20 seconds per long word,
  three setup hours, .001 second per slot and explicit
  handoffs. Require the proof candidate to pass all
  distance checks, with no credit for a probable prime.
* Compare the geometric series with independent positive
  representation counts on \(127+480(a+j\Delta)\) at
  \(\Delta=9,10,11,12\), all \(0\le a<\Delta\) and
  widths 7 and 15. Exhaust small masks for the decoder,
  including multiple marks that cancel and triple aliases.
  Verify both physical fields, inverse lookup, a quadratic
  solve and the binary recurrence of the phases. Require
  the degree-21 reduction against a sparse binary denominator.
  Test the shifted-register identity at every toy position,
  dropping a feedback term or changing the endpoint as
  negative controls. Price the number of actual bits and
  short field operations separately from the cost of the
  Euler coefficients. No fitting, large sieves, target
  powers, GPU or cloud.

### Further designs before numerical replay

Also test an unbalanced two-read policy. For a fixed
first row of \(2^{22}-1\) slots, minimize the width
of the second row to reach .50 with .002 extra loss
per read, and find the best width. Give the second
row just one linear read. Check that the resulting
full-power syndrome for the first row also packs in
a single degree-44 field value using a norm-one element
of order \(2^{22}+1\). Price two such coefficients with
one common phase, one on each row, under the same
slope law. Test the entire order for a small field
and boundary indices at the physical order. Use an
odd half-degree control showing why a singleton can
then alias a pair. Compare both row-count certificates
and a two-read split policy for widths up to
\(2^{22}-1\), including a continuous upper bound on
the split credit with a common adverse slope.
All adaptive policies must pay for the longest path.
Clock the field decoder separately. Keep every
acquisition deadline conditional.

## Results

The four-row common phase gives **.52488106** with
correct words. Two adaptive degree-22 words give
**.50992082**. Two degree-44 words using just one
common phase give **.57910896**. This last design
requires at most two ordinary coefficients and no
adaptive change of phase. It buys more error tolerance
at the cost of wider answers. No large coefficient
was acquired. The main obstacle remains its evaluation.

### One population and proof cost

Use the [low-origin affine family](prime_norm_prefix.md)
with \(k=166096420,\ X=2^{2k},\ L=2^{21},
K=2^{k+400},\ J=2^{k+368}\). Let \(W\) be the
odd primorial through \(2^{25}\), \(\ell\) the least
odd integer at least \({\rm bits}(W)+457\), \(d=k-\ell\),
\(D=2^d,\ m=2DW\). Use the odd \(0<c_0<2W\) making
\(Dc_0-1\) equal to two at five, three at seven
and one modulo every other odd wheel prime. For maximum
width \(n_*\le2^{22}\) let
\[
 \begin{aligned}
 A_0&=m\lceil X/(2^{27}m)\rceil+Dc_0-1,\\
 A_j&=A_0+ma_j,\quad
 s=m(\lfloor255X/(256n_*m)\rfloor+b),\qquad
 N_{j,i}=A_j+is .
 \end{aligned}
\]
Independently choose the \(a_j\) uniform below \(K\)
and one common \(b\) uniform below \(J\). The labels
are distinct per row, \(31\bmod96\), from \(X/2^{27}\)
to \(511X/512\) and at least 100 million decimal digits.
Rows may coincide. Assume zero prior exclusions.

Under Dirichlet GRH, [the sharpened constants](prime_norm_split.md)
give, for every slot, a prime probability conditional
on each slope between \(U/L\) and \(V/L\), where
\(U=.2811038975,\ V=.2811039304\). For distinct
slots in one row the probability of both being prime
averaged over slopes is at most \(C/L^2\), \(C=.0790194197\).
There are over \(2^{k+377}\) eligible prime anchors
per slot and slope. No assumption about independent
prime flags is used.

The [ordinary mark](prime_row_lambert.md) is the parity
of positive \(4x^2+3y^2=N\) representations. A composite
mark requires \(N=p f^2\) with \(f>2^{25}\). The
[cofactor and proof-distance estimates](prime_norm_prefix.md)
cover the full square tail in this family. Charge
\(n_{\rm total}\epsilon/L\) with
\(\epsilon<8.4\cdot10^{-9}\) from the same rate
calculation, \(2^{-60}\) for the distance guard
and .002002 for execution. Check distance of
\((N+1)/D\) to a multiple of \(D\) at least \(2^{2k-2d}\),
then require a [deterministic trace-three proof and
independent signed replay](prime_cube_compact.md).

### What the first nonzero row can certify

For equal widths \(n\) put \(u=nU/L,\ v=nV/L\)
and \(F=n(n-1)C/L^2\). At fixed \(b\), write \(\mu\)
and \(f\) for the mean count and second factorial
moment of genuine primes, \(e\) for the probability
of zero, \(r_1,r_2\) for the probabilities of one
and two. The anchor draws are conditionally independent.
We have \(u\le\mu\le v,\ E_b f\le F\) and
\[
 e\ge1-\mu,\qquad r_1\ge\mu-f,\qquad
 r_1+r_2\ge\mu-f/2 .
\]
The last two bounds hold pointwise in the count
before taking expectations. A row with singleton
credit gives a correct result on a singleton, while
one with pair credit succeeds on one or two.
For \(r\) rows, the first \(t\) with pair credit,
the sufficient event is that all preceding rows are
empty and the current one has a credited count. Its
probability is at least
\[
 1-(1-u)^r-F\sum_{j=0}^{r-1}c_j(1-u)^j,
 \quad c_j=1/2\ \text{for }j<t,\quad c_j=1\ \text{otherwise}.
\]
Indeed at fixed slope first lower-bound \(e^j\)
against the actual nonnegative success probability,
then lower-bound the latter. The resulting expression
is increasing in \(\mu\) for every \(f\ge0\). Only
then average \(f\). This proof was independently
proposed and checked by a prime-researcher.

For singleton-only rows the bound is sharp for the
moment model. On a fraction \(F/u\) of common slope
contexts give every row a double with probability
\(u/2\), otherwise a blank. In other contexts give
each row a singleton with probability \(u\), otherwise
a blank. Use independent anchors conditional on the
context, uniform locations at each count. Every pair
and single bound holds. The four-row gross is .52688310,
while multiplying the averaged probabilities would
give .55973452. At three rows the gross is .45180184.
The same two-type law attains the two-row bound with
pair credit on just the first row. For pair credit
on both, use triples with probability \(u/3\) on
a fraction \(F/(2u)\) of slopes and otherwise the same
good contexts. The true two-row credit is .58111100,
versus .62369389 after incorrectly averaging first.
These extremizers concern credited count events only.

### Computing and decoding the words

Write \(g=s/24,\ I_j=(N_{j,n-1}-7)/24\) and let
\(E(q)=\prod_{a\ge1}(1+q^a)\) in characteristic two.
For a nonzero phase \(\gamma\) the required word is
\[
 [q^{I_j}]\frac{E(q)^7}{1+\gamma q^g}
     =\sum_{i=0}^{n-1}\gamma^{n-1-i}
                          [q^{(N_{j,i}-7)/24}]E(q)^7 .
\]
The low origin \(0\le(A_j-7)/24<g\) enforces the
finite cut. All addresses run in reverse physical
order. Return the first proposed candidate and verify
it. A corrupt or invalid tag can count as failure.

* **Four equal rows.** Use \(n=2^{21}-1\) and
  \(\gamma=X\bmod(X^{21}+X^2+1)\), of order \(n\).
  Take the first nonzero word, recovering its exponent.
  This uses a single phase. For every row a binary
  version needs only two delayed feedback taps.
  Put \(T=q^g,\ Q=1+T^{19}+T^{21}\) and
  \(B=Q\sum_{i<21}\gamma^iT^i\bmod T^{21}\).
  Then \(1/(1+\gamma T)=B/Q\), since the powers
  satisfy the characteristic equation. The field
  answer is a linear combination of 21 equally
  spaced coefficients of the *same* binary series
  \(E(q)^7/Q\), with indices \(I_j-ag,\ 0\le a<21\).
  The powers have full binary span, hence common
  binary recurrence order exactly 21 in slot units.
  In Euler degrees the same rational filter has
  denominator degree \(21g\), with
  \(g>2^{2k-31}\). It is sparse. A literal delay
  register of that length is unaffordable.
* **Three rows.** For the first two degree-21 rows,
  on a nonzero first sum \(S\), also read the cubed
  tag sum \(C_3\) from that row and stop. If both
  first sums vanish, use just a linear read on the
  final row. This needs at most three reads.
* **Two adaptive reads.** Take \(n=2^{22}-1\), generator
  \(X\bmod(X^{22}+X+1)\). Read \(S\) on A, then
  \(C_3\) on A for \(S\ne0\), otherwise \(S\) on B.
  For one or two positions in A, padding a singleton
  with zero gives \(x+y=S\ne0,\ xy=(C_3+S^3)/S\).
  Solve \(h^2+h=1+C_3/S^3\) by binary elimination,
  then \(x=Sh,\ y=S+x\). Recheck both moments and
  retain a nonzero tag. On B credit only a singleton.
  The linear read has binary feedback lags 21 and
  22. The cubic uses a second phase. The [previous
  mixed read](prime_norm_half_mix.md) requested five
  geometric contributions in one fixed 45-bit batch.
  Here the second requested coefficient depends on
  the first.
* **Two reads, common phase.** Reuse the [norm-one
  field](quadratic_line_radius_strip_singular_homogeneous_margin.py)
  with \(q_0=2^{22}\), degree-44 modulus
  \(\mathtt{0x100000000021}\) and
  \(\gamma=\mathtt{0xfe622270c1c}\) of order \(q_0+1\).
  Use that same phase on each row. For two distinct
  tags and nonzero \(S=x+y\), \(xy=S/S^{q_0}\).
  The [quadratic decoder](quadratic_line_radius_strip_singular_one_word.py)
  solves \(h^2+h=1/(S S^{q_0})\). A singleton is
  recognized by \(S S^{q_0}=1\). If a pair had
  norm-one sum, \(x/y\) would be a nontrivial cube
  root, impossible since \(3\nmid q_0+1\). At odd
  half-degree this last assertion fails. Validate
  roots, tag order and used address range. Read B
  only after zero on A, charging both in the clock.

An alternative second read on a half of A guarantees
recovery of a pair straddling the cut. A common
bad-double law as above has straddling fraction
\(\beta=2\lfloor n/2\rfloor\lceil n/2\rceil/(n(n-1))\).
The gross credit of this strategy is
\(u(2-u)-F(2-u-\beta/2)\). For all \(2\le n\le2L-1\),
\(F\ge u^2(1-1/n)\) since \(C\ge U^2\), and
\(\beta\le n/(2(n-1))\). Hence gross is at most
\(2u-2.75u^2+u^3+2u^2/n\). The cubic peaks at
\(u=1/2\) on the relevant range, giving less than
.438 including the last term. At width one the
single bound suffices. This refutes the proposed
credit as a .50 certificate using those moments.

### Calendar and width controls

Debit .002 per required word by a union bound on the
ideal response path in the second probability column.
The first column already pays the ordinary, execution
and distance losses. The clocks use a 365-day year.

| Design | Correct words | With word errors | Reads at most | Reader seconds, 0 ms | Reader seconds, 1 ms |
|---|---:|---:|---:|---:|---:|
| Four linear | .52488106 | .51688106 | 4 | 17,719,753.60 | 16,196,683.76 |
| Three with cubic | .51771281 | .51171281 | 3 | 17,721,870.75 | 16,198,800.91 |
| Two adaptive | .50992082 | .50592082 | 2 | 17,719,793.59 | 16,196,723.76 |
| Two norm-one | .57910896 | .57510896 | 2 | 17,719,793.59 | 16,196,723.76 |

At the two-row full width this gives **93.73–102.55
days per coefficient** at equal cost. The norm-one word
is twice as wide as the adaptive word. These are
deadlines for the entire reader, including generation,
memory, verification, validation, retries and setup
overruns. In particular the short denominator does
not establish throughput.

One T4 primary and one independent signed replay each
cost 546,863,877 square equivalents at .0066899224 s
and 761,534,917 linear steps at zero or .001 s. Charge
two seconds per handoff, 75 days reserve, 10,800 setup
and bookkeeping seconds, .001 second per position on
one M4 thread and 20 seconds per random word. The four,
three and two rows respectively need 103,810,509,
83,048,406 and 62,286,304 random bytes including the
common slope. Each contains 8,388,604, 6,291,453 or
8,388,606 positions across the whole design. Use
bounded streaming and inverse lookup by baby steps
and giant steps, at most 2,049 of each in the
degree-44 subgroup and 2,048 in degree 22. The
inverse table needs under 64 KiB of raw records at
16 bytes per entry, apart from indexing.

The two-adaptive equal-width net first clears half
between 3,791,980 and 3,791,981 slots with correct
words, or 3,930,185 and 3,930,186 with the extra
losses. For norm-one the latter bracket is 2,915,630
and 2,915,631 per row. The formulas are increasing
through those crossings by differentiation. With A
at full width and B shorter, use
\(u_A-F_A/2+(1-v_A)(u_B-F_B)\) before debits since
the second anchor is independent given the slope.
The concave quadratic in B width, with error debits,
first crosses at 2,746,280, peaking at 3,730,207 with
net .50761497. With a changed width the largest row
defines the slope origin and tags outside the used
range must be rejected.

### Controls and replay

The [replay](prime_norm_shared_phase.py) checked 3,960
conditional laws and all 16,384 masks on two seven-slot
rows. All 3,591 credited cases hit. The initial expectation
of a triple alias in degree three was wrong. The linear
and cubic Frobenius orbits exhaust the six nonconstant
frequencies on seven positions. Their joint kernel is
the constant words, so a triple cannot alias a pair.
In degree four the added check found 180 such collisions.
There were 1,920 first-row cancellations in the small
adaptive table. The 924 Euler and positive-norm register
comparisons agreed. Removing a feedback term broke 602,
and shortening the endpoint broke 56.

Both physical generators passed order, inverse and
boundary checks. The 28 decoded degree-21 and degree-22
examples including tag generation took .00224 and
.00193 CPU seconds respectively. The 37 degree-44
quadratic decodes took .00305 CPU seconds excluding
lookup. All 154 blank, singleton and pair cases in
the order-17 subgroup passed. A prime-researcher
independently checked the two- and three-read policies,
the adverse common slopes and a second degree-44
construction in a quadratic extension of the smaller
field. These checks establish no large coefficient rate.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_shared_phase.py
~~~

The initial negative control and corrected run took
.59 CPU and .64 summed wall seconds, peak RSS 34,979,840
bytes. Low-priority M4 execution, no new prime labels,
target powers, GPU or cloud.
