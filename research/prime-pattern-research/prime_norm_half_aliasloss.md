# Missing one bit when predicting the mixed norm word

## Protocol · 2026-12-19

For the original [mixed answer](prime_norm_half_quotient.md)
draw the full-width TF25 rows with shared slope.
Hide just the top bit of each anchor, and reveal
everything else in the sampler. Allow arbitrary
functions of those data and coins. Analyze two
objectives separately, reproducing the true
45-bit word and selecting one actual prime slot.
The hidden bits are available for final testing
after the proposal. The comparison includes
all coarser dyadic aliases computed from those
data, including arbitrary clipping determined
by the revealed data. No other label-dependent
facts from the hidden bits are provided.

* Try predicting the word by coupling all eight
  possible worlds at fixed disclosed data. Use
  the rank of the three changes under single-bit
  flips. Predict error over .51 by charging
  simultaneous primes on one slot, unequal-slot
  coincidences with a specified address XOR, and
  the first B address separately. Use conditional
  moments before averaging the slope. Extend to
  [four equal rows](prime_norm_half_mix.md) with
  two A address halves and two B address halves.
* For the final proposal try to break half odds
  with a one-bit omission per row. Compare two
  bits for the original rows and one for the
  equal rows. Recheck the large sieve when two
  fixed-slope slots have a larger separation.
  Include an adverse law satisfying the moment
  inequalities if the three-row selector argument
  stops short. No statistical extrapolation.
* Exhaust the high-bit worlds on small verified
  labels, including repeated labels, zero masks,
  same-slot twins and both B address halves.
  Compare the affine rank with the best prediction
  and exact prime proposal over all worlds. Test
  ordinary norm marks separately from ideal prime
  flags. Check the local rank criterion and a
  counterexample to adding indicators without
  charging collisions. Use rational physical
  comparisons. Reject any inequality on failure.

## Result

At the last incomplete anchor precision
\(m=k+d+395\) in the [dyadic alias
calculation](prime_norm_half_aliasweights.md),
even an arbitrary predictor of the exact word
has error above **.51332307** on the three full
rows, or **.52686846** on four equal rows.
These bounds assume Dirichlet GRH and include
an allowance for ordinary marks at composite
labels. They hold at every lower precision by
revealing the extra bits. They apply when each
alias query is a function of the revealed input.

For choosing any one prime position with free
proof, the ceiling on **four** equal rows is
.48163585 with one omitted bit per row under
the same hypothesis. On three full rows it is
.250009 with **two** omitted bits per row, with
no prime-distribution hypothesis. The distinction
between word prediction and selection matters.
The three-row moment bounds allow a model where
one missing bit per row permits exactly half
success on the proposal. The [two-row construction](prime_norm_half_twin.md)
gives a separate strict comparison across one
bit at a different width.

### Coupling the completions

Use the [common stride](prime_norm_prefix.md)
and independent uniform anchors below
\(K=2^{k+400}\). Give the slope and every
anchor reduced modulo \(K/2\). Use
\(L=2^{21},\ U=.2811038975,\ V=.2811039304,\ C=.0790194197\).
The [single and pair bounds](prime_norm_half_mix.md)
are \(U/L,V/L\) for the lower and upper means at
every slope, and \(C/L^2\) as pair upper after
averaging the slope.

A **twin** means a given slot is prime for both
possible high bits. For this event use the
[large sieve for equal steps](prime_norm_prefix_message.md),
with upper \(\eta=7.15\cdot10^{-13}\) at fixed
slope. It also applies to two different slots
at specified high bits. Their anchor-index
difference is
\[
       (j-i)\Delta+cK/2,\qquad c\in\{-1,0,1\}.
\]
It is nonzero, since the stride exceeds \(m_0K\)
where \(m_0=2^{d+1}W\) is the physical anchor
step. The difference has magnitude below
\(2^{k+459}\). The extra Euler factor in the
sieve is still below
\(\exp((k+459)/(25(2^{25}-1)))<1.23\).
Only this last fixed-slope comparison needs
the enlarged exponent. For up to four high
completions of one slot the same sieve bound
applies to each pair using \(K/4\) low anchors.

For the much tighter average over different
slots \(i<j\), even with two specified high
bits, use \(C/L^2\). In the [original pair
proof](prime_norm_prefix.md) the first slot
runs over a half anchor interval. At fixed first
index the second still runs over consecutive
slopes at step \((j-i)m_0\), with its intercept
translated by \(cKm_0/2\). The endpoints belong
to the same physical band and have the same
prime support. At most \(2K\) first indices
occur. The additive endpoint allowances in
that proof at most double and remain within
the stated \(2^{-180}\) relative slack. The
exact same argument gives the single bounds.
Counting both high completions also gives twice
the full single mean by direct partition.

### Rank limits on the answer

Use the natural binary addresses of the
[45-bit word](prime_norm_half_quotient.md).
First replace ordinary marks by prime indicators.
Take A of width \(2L\) and two independent
B rows of width \(L\), using the lower and upper
address halves. Alternatively take two A rows
of width \(L\) with the two address halves and
the same B rows. The conditional word given
the low transcript is an affine function of
the three or four hidden bits. Its columns
are the changes of the individual row words.
At rank \(r\) the best predictor succeeds with
probability exactly \(2^{-r}\).

Let \(Z\) count prime occurrences across both
completions of a row. For a short row call
\(Z=1,2\) useful. The conditional probability
\(b\) at fixed slope, identical for all short
rows, satisfies
\[
  b\le w=2V,\qquad E b\ge b_0=2U-2C-L\eta .
\]
Indeed the indicator dominates \(Z-\binom Z2\).
For the long A call \(1\le Z\le3\) useful, with
conditional probability \(a\), conditional mean
\(\mu\) and ordered second moment \(f\). Then
\[
 \mu\ge4U,\quad E f\le16C+4L\eta,\qquad
 a\ge\max(\mu-f/2,3\mu/4-f/4).
\]
Both inequalities hold separately at each
integer count before averaging. The twin
contribution occurs twice in an ordered moment.

Outside the following exceptions all useful
columns are independent. A useful long A
changes its parity if odd, otherwise its
address. For the two short A rows the parity
and address parts of their changes differ
unless both are pairs with equal address XOR.
The B changes live entirely in the last field.
Two singleton B changes have different top
address bits. A B change from the second row
can agree with a nonzero first-row change only
when the second row is a pair. The same
reasoning on the first two components separates
the two short A changes. These checks prove
independence by projecting first onto the A
components and then onto the last field.

* Charge any twin by \(4L\eta\), and any hit
  at index zero of either B row by \(4V/L\).
* At fixed slope and given the first row,
  the second has at most \(L/2\) pairs of
  distinct indices with any prescribed nonzero
  XOR. There are four choices of high bits per
  pair. This costs \(2L\eta\) for B, and the
  same again for A in the four-row comparison.
* Over both high values of all slots, ordinary
  marks may differ from prime flags with
  probability below \(8\epsilon\), by doubling
  the [full-anchor composite bound](prime_norm_prefix.md),
  \(\epsilon<8.4\cdot10^{-9}\).

Let \(g=(1-b/2)^2\). Conditional independence
of the low anchors gives ideal error at least
\(1-(1-a/2)g\) before these charges. For
\(1/2\le g\le1\) the two inequalities on \(a\)
give \(ga\ge g\mu/2+(\mu-f)/4\), by checking
the two endpoints. Hence the average error
before charges is at least
\[
 U+(1-U)(1-w/4)b_0+(4U-16C-4L\eta)/8 .
\]
This does not multiply separate slope averages.
For four rows the uncharged error is at least
\(E[1-(1-b/2)^4]\), bounded below by
\(b_0[1-(1-w/2)^4]/w\) by concavity.
Subtracting the exceptions gives the two
stated bounds. A prime-researcher checked the
rank argument, the interpolation and the
fixed-slope sieve margin independently.

### A single proposal

In four short rows the probability of any
possible prime is at most \(1-(1-2V)^4\)
by conditional independence at fixed slope.
One proposal succeeds on at most one of the
two high bits unless there is a twin. This
gives \([1-(1-2V)^4+4L\eta]/2\). With two
hidden bits on each of the three original
rows, the best slot has at most one prime
completion plus the number of successful
unordered pairs at that slot. Even summing
the pairs across all slots gives the upper
\(1/4+6(4L)\eta/4\).

An adverse three-row law explains a limitation
of this argument at one bit. In the two
completions together let A have one or ten
distinct uniform positions, with probability
\((4U-1)/9\) of ten. Assign each position
one high bit by a fair independent coin. The
per-world single mean is \(U/L\) at each
slot. The ordered total second moment is
\(10(4U-1)<4(2L)(2L-1)C/L^2\), sufficient
for every distinct-slot upper. No twin occurs.
Use independent copies restricted to the first
\(L\) positions for B. Given the full possible
menus, A always offers a proposal succeeding
with probability one half. This is a synthetic
law satisfying the listed moment bounds. It
makes no assertion about which menus the
physical primes actually realize.

### Checks

Use [prime_norm_half_aliasloss.py](prime_norm_half_aliasloss.py)
with the [single-thread runner](prime_norm_half_mix.md).
On \(N=127+480(a+j\Delta),\ 0\le a<8\) and
\(\Delta=5,7,9,11\), the replay enumerated
18,432 high-bit worlds. All 2,560 affine ranks
agreed with the actual best guesses and all
1,280 proposal comparisons passed. There were
445 instances with dependent nonzero changes,
1,584 twin rows and 86 composite marks counted
in the base tables. A planted pair of equal B
changes tests the collision debit. The replay
took **.14 M4 CPU seconds**, .17 wall seconds
and 33,193,984 bytes peak RSS. None of the
toy frequencies enter the physical probabilities.
