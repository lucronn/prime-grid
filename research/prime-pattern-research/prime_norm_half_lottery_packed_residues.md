# Packing compatible degree residues into one cyclic product

## Protocol · 2026-12-20

Use the [common progression](prime_norm_half_lottery_common_guard.md)
with both packets, \(N_*=-1\bmod G\) and a squarefree
primorial from five. Keep its supply, occupancy, proof
distance, screen, one proposal, cost and error budgets.
Try replacing the common turn guard by a positive code on
one unary and its negative on the other. At any target
address the two codes should have to match before the
ordinary degree sum is tested. The [local wheel count](prime_norm_half_lottery_twist.md)
and [unary projections](prime_cache_unary.md) are prior
work. The proposed change is the single packed product
and its extension to many different target classes.

* Compare a shared wheel \(P=G\) through 38 million
  with a separate wheel from five through 230 million
  at each target, and a single multiplexed product on
  the latter wheel. For the common wheel require
  \(\log_2 G\le55364782\). For the separate wheel
  require \(P\le F=2^{332192781}\). Refine the two
  cutoffs on a 25,000 grid through 38.5 and 230.5 million
  respectively, using integer brackets on the logarithm.
  Keep the last certified feasible point, and report
  the next bracket. Count every repeated input.
* Require exact ordinary counts at each requested
  address before parity, and over four million bits
  saved in log base two of total dense width against
  \(F\) on the shared wheel, 25 million with separate
  wheels. Debit a ternary tag per slot on multiplexing.
  Compare with a rank lower bound only for arbitrary
  coefficients on the locally projected degree support.
  Charge setup, filtering, ranking, multiplication,
  storage, output, actual proof and replay before any
  physical speed claim.
* The two prime-researchers' small development checks
  suggested the code and exposed the axis correction.
  Independently enumerate all local unit classes
  through 311 and test direct signed integer counts
  on clips 73, 173, 379, 853 with lower endpoint
  \(\lfloor7I/10\rfloor\), wheels 5, 11, 17, 35, 55,
  91, 143, 455. Use a bijection built from the local
  table ranks. Test nonunit inputs on small cases as
  well. Use the first five distinct unit targets per
  panel for multiplexing. Check an independent product
  by integer multiplication with carry-free digits.
  Require failures for omission of axis terms, the
  general \(p+3\) bound, a shortened high period and
  binary integer tags. Check the census against a
  separate small sieve and count local ranks. No fitting,
  new labels or holdout use. Target one short, low-priority
  CPU replay. Keep early controls if a setup needs repair.

## Exact product

Take \(I=401409F-1,\ Q=401408F\). For each degree
\(Q\le S\le I\) let \(s=S\bmod P\) be least nonnegative
and write \(N=96S+31\). The inherited step makes \(s\)
constant over both packets at \(P=G\). At a larger
wheel compute \(s\) separately. A label with a common
prime divisor with that wheel is provably composite
since the wheel primes are smaller than the label.
Return no proposal from such a slot. This deletion can
only reduce the screened composite debit. The combinatorial
identity below also works if one keeps nonunits and
counts their local tables directly.

For each prime \(p\mid P\) keep horizontal residues \(b\)
for which \(96b+4\) is a square and \(N-96b-4\) is
three times a square, including zero. Indeed
\[
  96a_u+4=4(6u-1)^2,\qquad
  96g_t+27=3(16t+3)^2.
\]
The two coordinate changes are invertible modulo \(p\).
For a unit label the [earlier conic count](prime_norm_half_lottery_twist.md)
gives
\[
 4R_p=p+2-\chi_p(-3)+\chi_p(N)(1+\chi_p(3)).
\]
There are \(p-\chi_p(-3)\) points. Off the axes each
retained degree has four sign choices and on an axis
only two. At \(N=-1\bmod p\) this simplifies to
\(p+2+\chi_p(-1)\) for \(4R_p\). For arbitrary units
the upper bound is \(p+5\), attained at \(p=11,N=1\).
The common lower bound is \(p-1\).

Combine each local table's zero-based ranks by mixed
radix. The resulting code \(c\) bijects the allowed
residues modulo \(P\) with \([0,R)\), \(R=\prod R_p\).
Take \(L=\lceil401410F/P\rceil\). For the horizontal
input keep \(a\) if \(b=a\bmod P\) is allowed. For the
vertical input require \(b'=(s-g)\bmod P\) allowed.
In a binary cyclic product of length \(RL\) use exponents
\[
       R(a-b)/P+c(b),\qquad R(g-s+b')/P-c(b').
\]
Reduce negative exponents modulo the length. Read at
\(R(S-s)/P\). Reduction modulo \(R\) forces equal
codes and hence equal residues. What remains is
\(PL\mid a+g-S\), equivalent to equality since
\(-I\le a+g-S\le2I-Q<401410F\). Every actual pair
survives both filters. This proves exact ordinary
integer counts before parity as well. Distinct target
degrees in a shared class cannot collide at the same
address by the same displacement bound.

For independent wheels one may use a common radix
\(R_*\) at least as large as every code count, applying
the same formula with \(R_*\) in place of \(R\).
Put \(C=3^{23}\). Write each slot index \(i\) in
23 binary digits and read these as ternary digits
to obtain \(\tau_i\). Embed each of its two exponents
\(x\) at \(Cx+\tau_i\) modulo \(CR_*L\). Read at
\(CR_*(S_i-s_i)/P+2\tau_i\). The sum of two tags lies
in \([0,C)\) with no ternary carry. A digit zero or
two requires both contributors to agree with the
requested bit. Both inputs therefore belong to slot
\(i\). This combines the products with repeated input
construction, at greater width than separate reads.

### What the dimension measures

On the artificial domain with arbitrary coefficients
at **every** locally allowed degree through \(I\),
one output \(S\) is a partial permutation pairing
\(a\) and \(S-a\). Its binary rank is at least
\(R\lfloor(S+1)/P\rfloor\). Independent linear input
encodings, cyclic products and linear readout have
rank at most the sum of their lengths, since each
product factors through its left input space. At
the chosen shared cutoff the ratio of the exhibited
width to this bound is below 1.000005 by \(P/F<2^{-200}\)
and \(401410/401408<1.000005\). The fixed sparse
quadratic inputs have far fewer free coordinates.
This argument gives no comparable restriction on
nonlinear readers or direct enumeration of the true
supports.

### Finite prices

Let \(h=\omega(P)\) and \(V_P=P/\varphi(P)\). The
[product inequality](quadratic_line_radius_strip_square_budget.md)
at \(2^{28}\) gives
\(V_P<1.782\log(2^{28})(1+1/(2\log^2(2^{28})))/3<12\).
For \(k=3\) shared and \(k=5\) arbitrary units,
\[
        4^{-h}/V_P\le R/P\le4^{-h}V_P^k.
\]
Use \(1+k/p\le(1-1/p)^{-k}\). The [replay](prime_norm_half_lottery_packed_residues.py)
uses the previous two progression sieves, bracketing
logs by integer powers in units of 1/256 bit. It
rechecked four small cutoffs by an ordinary sieve
and integer multiplication. Each row counts primes
starting at five.

| Cutoff | \(h\) | Bracket on \(\log_2 P\) |
|---:|---:|---:|
| 38,000,000 | 2,318,964 | 54,802,588–54,813,985 |
| 38,375,000 | 2,340,577 | 55,346,899–55,358,393 |
| 38,400,000 | 2,342,003 | 55,382,822–55,394,321 |
| 230,000,000 | 12,642,571 | 331,761,733–331,823,851 |
| 230,250,000 | 12,655,525 | 332,121,551–332,183,723 |
| 230,275,000 | 12,656,832 | 332,157,856–332,220,033 |

Use **38,375,000** for \(G\) in all plans. The next
grid point exceeds the progression budget. Use
**230,250,000** for the independent auxiliary wheel.
Its next bracket straddles \(\log_2 F\). With
\(401410F\le PL\le401411F\), the shared log width
is between 327,511,641 and 327,511,657. A single
surviving individual product lies between 306,881,745
and 306,881,768 in log width. Charging all 6,400,000
gives total width below \(2^{306881791}\), or below
\(2^{306881805}\) with ternary tags and the maximum
radix. The saving of over 25 million exponent bits
still leaves an exponential storage and work bill.

## Verification and costs

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_half_lottery_packed_residues.py
~~~

* All 8,826 unit counts agreed. Removing the axis
  terms failed 6,826 times and extending the \(p+3\)
  upper bound to arbitrary units failed 1,172 times.
  The ranks covered 15,419 codes. A carry-free integer
  product recovered all 3,584 ordinary counts, including
  745 nonunit targets and 2,178 occurrences of negative
  right input exponents in the panels. Removing one
  high block broke 66 outputs. All 160 multiplexed
  reads agreed. Integer tags broke 86.
* A prime-researcher independently checked 3,420
  ordinary and 1,547 multiplexed outputs in development.
  A second used reversed codes and 1,872 direct target
  counts, with 100 failures on shortening. The timed
  M4 run took **1.27 CPU seconds**, 1.38 wall seconds
  and 124,207,104 bytes peak RSS. Auxiliary checks
  untimed. No GPU, cloud, label fitting or holdout use.
* For a physical implementation charge each wheel's
  sieve, product and remainders, screening each label,
  and the two quadratic input scans. Building local
  rank bitsets by square marking takes order \(\sum p\)
  elementary visits per target class and order \(p\)
  bits for one active prime. Regeneration or storage,
  mixed-radix conversion, cyclic accumulation, product
  and readout all cost more. A shared class allows one
  pair of scans. Separate and tagged products each
  charge up to 6.4 million pairs. Materializing even
  one surviving individual product at one bit per
  position exceeds the remaining year at 320 GB/s.
* The [inherited law and budget](prime_norm_half_lottery_common_guard.md)
  give more than \(2^{166096976}\) eligible prime starts
  per slot and slope under Dirichlet GRH, no prior
  exclusions, and a discovery floor above .51666 if
  acquisition fits. Deducting input, setup, slot visits,
  reserve, primary proof and independent replay leaves
  15,618,390–17,611,739 seconds for all additional work.
  Neither the projected dimension nor the toy counts
  change the direct calendar. Next, work on the sparse
  horizontal indices themselves and count the cost to
  generate matches in the actual signed interval.
