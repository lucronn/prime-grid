# An older set of powers on the same branch

## Protocol before measurement · December 21, 2026

Consider the [shared tree](gfn_branch_window.md) with two
separated windows. Give each lane, in addition to the recent
powers, access to a second window on the common trunk, at
arbitrary distance. All older windows for a charged edge must
fit in one segment of width u, ending on or above that edge.
The target remains the exact signed formal exponent. Permit
the same arbitrary private multiplications and divisions and
signed scalar steps. Read no primality labels. Compare all
choices on exactly the same distinct, screened grid inputs.

* Test a radius of 16,500,000 edges, a private cutoff of
  180,000 and widths of 1,584 each. For any edge charged by
  three short computations, predict a rank-two relation among
  the terminal exponents with each coefficient below
  \(2^{2L-369}\) in absolute value. Try to disprove this
  determinant bound on small signed paths and private operations.
  Include controls dropping the old column and dropping the
  bound on the coefficient size.
* A small relation for every triple should imply disjoint odd
  supports after division by the common gcd, with at most one
  exceptional 2-adic valuation. Use all actual selected keys
  before any sieving and omit no legal splits of the gcd.
  Predict at most 100 distinct lanes charging the same edge.
  For gcd below 250,000 use an odd-prime cover for every
  split across the two axes. Charge primes through 41 directly,
  then use the smaller of the two least remaining primes.
  For larger gcds use the interval and maximum grid prime.
  Check the cover against literal products on a smaller panel.
  Reject on a missed product, a failed proof or a larger cap.
* Price the resulting minimum operation count under the
  [serial budgets](gfn_skip_weave.md#campaign-sensitivity),
  also counting a single hypothetical dense write per operation
  at 320 GB/s. Test whether that write sensitivity alone exceeds
  one T4-year. Give all setup, projection and extraction for
  free in the lower bound. Grant no campaign credit. Use only
  tiny exact integers, axis divisors and one low-priority thread.

### Revision after the first cover

The first cap was 106 including the exceptional valuation.
The largest mask occurred at h = 120,428. It included every
prime through 41 even if none could divide a residual. Recompute
only the bins whose first cap exceeds 89, using every actual
divisor of x or y and all individual prime supports. Test a
greedy cover on the resulting distinct residuals. Start from
the least prime as a fallback, force singleton choices, then
choose the most frequent prime, breaking ties toward the smaller.
Verify each cover by exact divisibility. Reject if either the
new cover or the fallback misses a residual. Predict a combined
cap of at most 96. Also test two divisible trunks so the rank
check exercises genuine three-term relations, with zero and
nonzero determinants in the same test.

The first refinement materialized unnecessarily large bins and
was stopped. Keep the proven mask for every bin already at or
below 95, the cutoff needed for the stated prediction. Enforce
a 50,000-pair preflight limit per remaining bin and fall back
to its original mask above that limit.

## Determinants with one more column

Use \(L=2^{23}\), the [physical grid](gfn_shift_four.md),
\(D_i=x_i y_i,\ B_i=16D_i,\ T_i=\pm B_i^L/(2W_i)\).
The [retained side product](gfn_order_remainders.md) is odd,
divides \(B_i^L\), and is below \(2^{369}\). Thus all \(T_i\)
are multiples of \(2^{4L-1}\). The proof concerns formal
exponents, including their signs. A method exploiting different
exponents that coincide only in a particular residue ring
requires its own analysis.

Put \(R=16{,}500{,}000,\ P=180{,}000,\ w=u=1{,}584\).
A lane using \(t_i<P\) private operations charges its last
\(R-t_i\) shared edges. These edges exist. At depth d a signed
doubling path from one has absolute exponent below \(2^{d+1}\).
A private multiplication or division plus optional scalar
changes the exponent to the sum or difference of two previous
exponents, plus at most one in absolute value. A maximum m
becomes at most \(2m+1\). Shorter paths cannot reach the
physical exponents of more than 332 million bits.

Fix one charged edge. Take V to be the exponent w steps
before the deeper endpoint of this edge. Take U to be the
exponent at the beginning of a common segment of length u
containing all older taps used by the lanes under consideration.
The intervening distance can be arbitrarily large. Each recent
seed j steps from V is \(2^j V+r\) with \(|r|<2^j\) and
\(j\le R-t_i+w\). Each old seed k steps from U is
\(2^k U+s\) with \(|s|<2^k,\ k\le u\). In particular
\[
 T_i=A_iV+B'_iU+C_i,\quad
 |A_i|,|C_i|<2^a,\quad |B'_i|<2^b,
 \quad a=R+w+1,\quad b=P+u+1.
\]
The bounds follow by iterating \(m\mapsto2m+1\) on the
constant column and doubling on the other columns.

For three lanes replace column C of the integer coefficient
matrix by T. Its determinant is unchanged and divisible by
\(2^{4L-1}\). In the original columns its absolute value
is below \(2^{2a+b+3}=2^{33{,}184{,}758}\), forcing zero.
Write \(m_{ij}=A_iB'_j-A_jB'_i\). Every pair satisfies
\[
 0<|m_{ij}|<2^{a+b+1}=2^{16{,}683{,}171}<2^{2L-369}.
\]
Indeed, if the minor vanished, both minors with C would
equal those with T and would be divisible by \(2^{4L-1}\).
Their absolute values are below \(2^{2a+1}<2^{4L-1}\).
Hence the two rows would be proportional. Each row has a
nonzero entry since its exponent is nonzero. The reduced
ratio of two exponents would then have numerator of magnitude
below \(2^a\). For distinct \(D_i,D_j\) each reduced base
quotient is at least 13. The grid endpoints satisfy
\(11\,\mathrm{HIGH}<12\,\mathrm{LOW}\) and neither base is
divisible by three, excluding 12. The reduced numerator of
the exponent ratio is at least \(13^L/W_i>2^a\), a
contradiction.

The zero determinant now gives the genuine relation
\[
 m_{jk}T_i + m_{ki}T_j + m_{ij}T_k=0
\]
with all three coefficients nonzero. This argument only
needs a common segment for the old taps on each triple.
A cluster may choose its own old segment. A common absolute
tap depth above the charged edge is one example.

## The residuals must use different primes

Let \(h=\gcd_i D_i\) among all lanes charging this edge.
Suppose an odd prime p divides two quotients \(D_i/h,D_j/h\).
Choose k attaining the minimum valuation at p. Both \(T_i,T_j\)
have p-valuation at least \(v_p(T_k)+L-\lfloor\log_p 2^{369}\rfloor\).
The relation implies
\[
 |m_{ij}|\ge p^L/2^{369}>2^{2L-369}
\]
since \(p\ge5\). Thus the odd parts of the quotients are
pairwise coprime. The same argument at two excludes a pair
of quotients both divisible by four, since the side products
are odd. Allow one exceptional quotient for that case. Each
remaining quotient is \(r\) or \(2r\) with r odd. Arguments
using a triple apply whenever the group has at least three
members. Smaller groups already meet the cap.

The [replay](gfn_branch_taps.py) regenerated both 2,400-key
axes using trial division, checking both digests, products
and the 2,017 prime ceiling. A set of primes meeting every
possible r larger than one gives an upper bound on the
number of such lanes, by pairwise coprimality.

* For \(h<250{,}000\), each h dividing xy splits as
  \(h=ab,\ a\mid x,\ b\mid y\), by assigning each prime
  multiplicity between x and y. Charge all odd grid primes
  through 41 up front. Enumerate the residual divisors of
  x and y with remaining prime factors above 41 and total
  valuation at two at most one. Record, for each a or b
  and valuation, a mask of possible least odd primes,
  using an infinite sentinel for odd part one. For masks
  X,Y every possible minimum is in the union of the masks
  truncated at the smaller maximum. Both sentinels at once
  would require \(xy\le2h\), outside this range. Union over
  every split. There were 1,058,047 visits and 81,656
  nonempty bins. A separate direct divisor calculation for
  575 products checked all 3,565 qualifying divisors and
  all 1,598 resulting bins. The largest cap was 105 before
  the exceptional valuation, at h = 120,428. This failed
  the initial prediction for the cover.
* For the 23 bins exceeding 95 the second pass generated
  every residual from full divisor lists, including primes
  below 41. All bins fit the guard. For each of 97,298
  distinct within-bin residuals it checked divisibility
  by a member of the fallback mask and by a member of the
  greedy cover. Taking the smaller cover per bin gave a
  maximum of 97, again at 120,428. The revised prediction
  of 96 including the exception failed too. The certified
  cap is **98**. The checks do not claim attainability.
* For \(250{,}000\le h<\lfloor\mathrm{LOW}/(2\cdot2017)\rfloor
  =12{,}914{,}391\), r exceeds 2,017. It must be composite
  and has a prime at most
  \(\sqrt{\mathrm{HIGH}/250{,}000}\), giving 89 possible
  odd grid primes. For larger h, all composites use one of
  at most 16 small primes. A prime residual p gives a
  quotient p or 2p. Anchor the smallest such quotient b and
  count possible primes with one of their two quotients
  in \([b,b\,\mathrm{HIGH}/\mathrm{LOW}]\). Exhaustion
  gives at most 35 beyond the small primes. At most one
  further lane has odd residual one because the grid ratio
  is below two. Both bounds fit the cap including the
  exceptional valuation.

## Controls and price

Two seeds one step from U and V, their starting values and
the unit scalar, allowing all signed digits, gave 135 distinct
coefficient rows after all signed one-step combinations.
All 400,995 triples passed the minor bounds and the column
replacement identity. With \(U=35,\ V=35\cdot2^{13}+197\)
none exercised a forced nontrivial relation. Repeating with
\(U=512,\ V=512\cdot2^{13}\) gave 1,254 such relations.

The pairwise inference really can fail with the second column.
Take \(U=2^{10}, V=2^{30}\) on a zero-digit branch. V and
\(V+U\) take zero and one private products, have a large
common two-part and highly separated reduced numerators.
Dropping U makes their late slopes equal and misses the
difference. Likewise \(q+(q-1)q-q^2=0\) for \(q=5^8\)
gives a relation among \(1,q,q^2\) with a unique minimum at
five once a sufficiently large coefficient is allowed.
These are structural controls on the proof.

Each short lane pays \(t_i+(R-t_i)/98\ge R/98\) in private
steps plus amortized shared edges, since each such edge is
charged at most 98 times. Each other lane already pays at
least P, exceeding \(R/98\). Under the [lower step
price](gfn_wave_bisect_price.py) of .00648008869930816857
seconds, the sensitivities are as follows. The write column
assumes one dense output of 332,192,806 bits per counted
step at 320 GB/s and no other cost.

| Jobs | Minimum operations | T4-years at lower rate | Dense write years |
| ---: | ---: | ---: | ---: |
| 1,562,424 | 263,061,183,674 | 54.017410 | 1.081691 |
| 1,578,221 | 265,720,882,654 | 54.563556 | 1.092627 |

An implicit value or an early small state need not incur a
full write. The operation count covers formal trees with
aligned old windows. The prices are conditional. The minimum
still permits large savings if an economical construction
exists. No construction has demonstrated a saving here.

Retain the [serial totals](gfn_skip_weave.md#campaign-sensitivity)
of 112,524.879600 and 113,642.206628 T4-years at modeled
50.008836246% and 50.008867697% odds, including all screening,
delivery, proof, independent replay and audit. No new labels,
training or selection. Credited reduction 0%, speedup 1×.
A next test is whether freely varying the depths of the old
windows can avoid this multiplicity bound at low total cost.

Run `rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_branch_taps.py`
on one M4 thread. The first pass used .75 CPU seconds, .79
elapsed, and the bin count .37 CPU seconds, .41 elapsed.
The interrupted broad refinement used 23.75 CPU seconds,
24.73 elapsed, peak 433,487,872 bytes. The bounded replay
used 1.09 CPU seconds, 1.17 elapsed, peak 47,218,688 bytes.
Total measured CPU 25.96 seconds, 27.10 elapsed. No GPU
or cloud use.
