# A wider supply for the measured generalized Fermat arithmetic

## Protocol · 2026-12-20

The four-prime product used to share the trial sieve is unnecessary
in the final base-three certificate. Take **every** odd \(D\) coprime
to three with \(B=2^{53}D,\ N=B^{2^{22}}+1\) meeting the EFF size
threshold and the current carry header. Compare with the
[9M plus 11M and quartic portfolios](prime_norm_window_wheel_quarticexchange.md#folded-signs-applied-to-the-search)
at the common .500087571661 floor. The direct Euler run uses the
archive's slower paired-row rate and a wider separate replay on
a win. No credit from any other filter. This is a supply and
price test before committing to new GPU implementation.

* Check the two extremal legal D and both prior timed D values.
  Reuse the archived directed digit checks, two carry proofs,
  1,024-bit exponent heads and host GMP controls on the actual
  radix specializations. Confirm that plain and mixed step counts
  cover the entire exponent. Test the same prime criterion on small
  inputs against separate exact primality decisions.
* An independent root walk already found 4,272,053 and 4,025,755
  survivors through 30 and 32 bits among 4,620,694 bases. Rebuild
  both censuses by powering every D. Verify against the old fixed
  four-prime file and check every new rejection by independent
  arithmetic. Before any new data, fix a simple random sample
  of 8,192 **32-bit survivors**, using Python Random(20261220744)
  on indices in increasing D order. Test this sample through 40
  bits and record the midpoint at 36 bits. Compare with the
  product of the exact local survival fractions and with 32/b.
  Fail the supply pilot if observed survival on either fresh band
  is below 90% of 32/b. Check every claimed sample elimination.
  The finite-population check covers the sample depths only.
* Model full availability at 61 bits with mean at least
  \(.90 S_{32}\,32/61\) and variance at most 100 times its
  mean. Charge a Cantelli shortage debit. This is a prior model
  on the unmeasured supply. Use all 727,173 archived 9M Mersenne
  tests with .2366 credit conditional on a GFN miss, then up to
  **1,330,000** generalized Fermat tests. Use the worst bit length
  for the prior \(e^\gamma61/H\) and assume independent prime
  flags conditional on availability. Deduct .0020021 per
  family for execution and pay the full shortage bound even
  if a shortage would still leave enough slots to find a prime.
  Check lower mean, larger variance and lower conditional rates.
* For the Mersenne part use the slower 9M mean, 1% overhead,
  setup, native proof and independent CPU replay with the
  last proof charged at the end. For the second part charge
  60 seconds on every raw D for screening and 4,624 seconds per
  tested survivor for build, preparation, exponent generation,
  transfer and checkpoint I/O. Price the worst observed paired
  64-step mixed and plain blocks on the latest archived target,
  with another 10% work for checking, retry and recovery. Reserve
  41 separate 32-day paths with the same overhead and fixed cost
  for an initial positive and up to 40 disputed results. Include
  the joint 100-year proof and independent audit reserve. Vary
  all GFN rates, serial CPU checks, screening and replay burden.
  Reject the cost case if it cannot beat 189,180.39 years in the
  primary projection. Report the overhead ceiling, the effect of
  repeating every negative and losses from a 1% odds error.
* A live search still needs the complete odd exponent stream,
  a general screen, checkpointed execution, an independently run
  proof on a hit and evidence for the sustained rates. The two
  prior T4 arithmetic trials measured short segments on specialized
  bases. Use offline records and one nice-19 M4 thread here.
  No new accelerator time, cloud purchase or target Euler power.

## Additional test of the 10% checking allowance

After the primary cost calculation, test the greatest unmeasured
difference from the Mersenne baseline, reliable rejection without
a full second power. Use the existing
[three-row direct checks](mersenne_direct_checks.md) with a
separate base-three correction for each weighted row. Check
single and double transition errors with one bad row, including
zeros, nonunits and errors at the mixed/plain boundary. Use even
spacing 2,048 and spans of \(2^{20}\) main steps. Rebalance the
last two spans as necessary. Process the full exponent bits for
the widest D on small moduli and cross-check the row powers.
Price all mixed corrections via separate Horner powers, arbitrary
products at four square times, each verification square at twice
the larger archived paired peak, and 10 seconds per span for
materialization, comparison and handoff in addition to the fixed
fees. Check whether this fits the 10% allowance. An operation
budget does not establish a device timing or fault incidence.

## Candidate range and measured supply

The [census](gfn_bases.py) covers **4,620,694** distinct
\(D\) with \(77{,}137{,}919\le D\le90{,}999{,}997\) and
\(\gcd(D,6)=1\). They give 100,000,000 through 100,301,039
decimal digits. The earlier four-prime population at this shift
contains 105,634 bases. Replacing the product restriction gives
43.74 times as many inputs. The price model credits only the extra supply.

Let \(L=2^{22}\). Since \(N=5\bmod12\), three is a quadratic
nonresidue if \(N\) is prime. The endpoint
\(3^{(N-1)/2}=-1\bmod N\) is then necessary. It is sufficient
because every prime divisor \(q\) must have \(2^{53L}\mid q-1\)
by the order of three, while \(D<2^{53}\) implies
\(N<(2^{53L}+1)^2\). The smaller analogues gave 22 positives
among 252 trials. Independent FLINT primality decisions and
direct Euler powers agreed throughout. At physical size every
prime divisor satisfies \(q=1\bmod 2L\) by the order of \(B\).
The [direct modular sieve](gfn_bases.cpp) tests this progression.
Every recorded rejection was checked by separate Python arithmetic.

| Screen | Population | Surviving | Sum of surviving D |
|---|---:|---:|---:|
| Initial | Full | 4,620,694 | 388,456,929,816,852 |
| Through 30 bits | Full | 4,272,053 | 359,146,122,950,455 |
| Through 32 bits | Full | 4,025,755 | 338,440,975,065,647 |
| Through 36 bits | 8,192 sampled from 32 | 7,379 | 619,735,435,331 |
| Through 40 bits | Same 8,192 | 6,626 | 556,579,548,448 |

The first two depths contain 9 and 44 admissible primes.
The full screen certified **594,939 composites**. The sample
certified another **1,566**, giving **596,505** distinct
rejections within this experiment. Some overlap the archived
results. Every common row matched the four-prime ledger at
the 32-bit cutoff. All survivors are unclassified by this
screen beyond their actual depths.

At the two fresh endpoints the measured fractions were
.900757 and .808838. The products of \(1-L/q\) over the
respective new admissible primes give .899179 and .809290.
The depth-ratio controls were .888889 and .800000. Both
passed the prespecified gate. Simultaneous 95% Hoeffding
intervals for sampling without replacement at these two
depths are [.88440, .91712] and [.79248, .82520]. No
distributional transfer to 61 bits follows from these intervals.

An independent reconstruction enumerated
\(D=2^{-53}z(z^2)^i\bmod q\), \(0\le i<L\), where
\(z=g^{(q-1)/(2L)}\) and \(g\) is a quadratic nonresidue.
These are exactly the \(L\) roots. It matched the two full
censuses and used ordinary residues on the same 8,192
sampled bases, matching the first-strike array byte for
byte through 40 bits. SHA-256 of sampled little-endian
32-bit D values followed here by the separate digest of
their additional progression indices (zero on survival).

~~~text
5b699b8e36b8093e1e8d69e125048635c2e6ff80e35c0ae17832e51dd8402386
8ac15bc5a91e1ad252668d1db59129c9549265fc1233e0da95d6fde2377f175b
~~~

### Arithmetic coverage

The [archived benchmark](../eff-prime-search/README.md#timing-the-100000000-digit-survivor)
used \(D=77{,}137{,}957\) with 412 proof steps and a
384-square timing suffix. The earlier timed value was
82,375,531. The odd part of the exponent is \(D^L\).
Read its bits after the leading one, squaring and optionally
tripling for each bit. Finish with \(53L-1=222{,}298{,}111\)
squares. The full odd exponent stream was generated for both
timed bases and both endpoints. Integer interval powering
and a separate log computation checked 1,024 leading bits.
Three modular checks and the low 128 bits agreed. Across
these four bases the first reduction moves between steps
27 and 28. The maximum cost uses 110,894,726 prefix steps.

The original fixed-shift interval checks bound the worst
lazy coefficient by .983814 of its six-field product, before
multiplication by three, with parity resolving the lift.
The reference carry has ratio below .143939 including the
multiplier. Host replay of all three carry variants at both
multipliers and four D values matched 98,352 GMP splits
and 589,824 field residues. The paired-row kernel needs
a per-D specialization and a driver that consumes the full
stream. Trial filtering for an arbitrary D must also replace
the archived four-prime character mask. The cost assumption
for that screen can be tested separately.

For the centered lazy representation the maximum digit
magnitude \(K=B/2+2^{24}+1<B-1\). Its represented integer
has absolute value at most \(K(B^L-1)/(B-1)<N-1\).
Thus the minus-one endpoint must be literal \(-1\).
Reduction modulo \(B\) successively forces digit zero to
equal \(-1\) and every higher digit to vanish. Inspecting
all the field residues therefore suffices for this endpoint
if the digit invariant holds. The wider redundant representation
requires its own canonical comparison.

## Cost at the matched discovery floor

The frozen quota gives **156,481.13 projected T4-years** at a
conditional score of .500637065528. The [earlier comparison](prime_norm_window_wheel_quarticexchange.md#folded-signs-applied-to-the-search)
used the same .500087571661 floor. Against 189,180.39 years
this saves **17.2847%** (1.20897×). Against 205,406.41 it saves
23.8188% (1.31266×). The new plan uses 2,057,173 full tests
if it exhausts both lists. Its advantage comes from replacing
the expensive tail with cheaper generalized Fermat arithmetic.

Let \(S\) be the unknown number surviving 61 bits. The assumed
prior on this fixed unknown count has mean
\(\mu\ge m=.90\cdot 4{,}025{,}755\cdot32/61=1{,}900{,}684.33\)
to the displayed precision and variance at most \(100\mu\).
For \(n=1{,}330{,}000\), Cantelli gives
\[
 \Pr(S<n)\le \frac{100m}{100m+(m-n)^2}=.0005832634.
\]
The expression decreases for means above \(n\).
On adequate supply choose the first \(n\) survivors in a
fixed order. Assume conditional independent prime flags with
probability at least \(p=e^\gamma61/333192839\) each, and
at least .2366 chance for the Mersenne group on a GFN miss.
The modeled net probability floor is
\[
 1-(1-.2366)(1-p)^n-.0005832634-2(.0020021).
\]
The archived 9M marginal was .2367408790. Its conditional
credit, eligibility of the archived candidates at execution
time, the GFN prime rates and the supply moments all require
additional evidence. The execution loss allowances also
assume that retries, persistent faults and disputed positives
are sufficiently rare.

At the slower 9M mean the Mersenne charge is 59,477.76121
years, plus 293,032.424 seconds for the last CPU replay.
Each earlier replay fits under the next GPU test at the
assumed simultaneous rates. Rebuilding the two lists uses
one GPU and one CPU thread. The later archived T4 maxima
were 6.161534 ms mixed and 6.309055 ms plain in six
paired-row blocks of each kind. They give 2,085,772.633
seconds of main arithmetic per GFN test at the upper
endpoint. The price multiplies this by 1.10 and adds
4,624 seconds per slot. Charge all 4,620,694 raw screens
at 60 seconds each, including the generalization beyond the
archived mask. Add 41 separate wide runs and the entire
100-year reserve. The wide runs are priced at 32 days each
before the same overhead and fixed charge. All totals use
31,557,600 seconds per year. An independent reconstruction
from raw records matched both totals and the probability floor.

| Change from the primary projection | T4-years including serial charges |
|---|---:|
| Compressed roots with two blocks, using peak times | 153,590.87 |
| 9M CPU replays entirely serial | 163,233.38 |
| One hour screening per raw D | 156,999.46 |
| GFN overhead 20% | 165,271.65 |
| GFN arithmetic 20% slower plus 10% overhead | 175,820.28 |
| Repeat every GFN job at its primary price | 253,371.74 |
| Repeat every GFN job at the wide price | 284,851.23 |

With every other price fixed the GFN overhead ceiling against
the faster baseline is 47.1983%. Requiring two full computations
on every rejection erases the advantage. A winner needs a complete
rigorous proof, independent confirmation and the award's other
verification and publication steps.

The score falls to .499915 at a supply mean multiplier of .80,
and to .500054 at a variance multiplier of 200, both below
the registered floor. Reducing both \(p\) and the .2366 credit
by 1% gives .49694655 with the original quota. With other
assumptions fixed, larger quotas give the following sensitivity.

| Multiplier on both rates | Sufficient GFN tests | Projected years |
|---|---:|---:|
| .99 | 1,349,850 | 157,927.20 |
| .94 | 1,474,428 | 167,002.72 |
| .90 | 1,587,290 | 175,224.73 |

## Mixed exponent error checks

The [reference implementation](gfn_checks.py) extends the
[direct comparisons](mersenne_direct_checks.md) to the full
mixed exponent. For a span with a trusted starting state \(X_0\),
let \(b_1=a,\ b_j=B'=2048\) thereafter. Let \(c_j\) be the
integer encoded by the next \(b_j\) bits in most-significant-first
order, including zeros. The intended update is
\(X_j=X_{j-1}^{2^{b_j}}3^{c_j}\). Stream each immutable
interior sample to all three products before reusing its
buffer. In rows \(k=0,1,2\), multiply the old right side by
\[
 3^{E_k},\qquad E_k=\sum_{j=1}^{T} c_j\,2^{k(T-j)} .
\]
For rows 0 and 1 use the direct form, with \(X_T\) alone
on the left. Keep row 2 in the ordinary form. Require all
three checks to pass, and recover on a failed row or zero
terminal residue.

At most two transitions and one entire check row may be
wrong in each span. At least one direct comparison is then
intact. A unit endpoint implies that all previous samples
and the seed are units, since the new multiplier is a unit.
Apply this backward from a minus-one terminal. For preserving
primes when rejecting a nonzero terminal it suffices to argue
under the hypothetical primality of the modulus. For unit
samples put \(e_j=X_j/(X_{j-1}^{2^{b_j}}3^{c_j})\).
The ratio of the ordinary sides is
\(F(k)=\prod_j e_j^{2^{k(T-j)}}\). The two intact rows give
two values one with spacing one or two. The two-error
recurrence in the [geometric proof](mersenne_geometric_checks.md)
propagates those ones up to even \(B'\). Hence \(F(B')=1\),
which gives the correct endpoint. This argument needs trusted
input bits, shared boundaries, comparisons and independent
check calculations. A corrupted common bit stream can validate
the wrong power. A separate regeneration or integrity check
on the host and device is required for deployment.

All 15,656 wrong unit endpoints in 26,456 small trajectories
failed at least two rows. The tests included 12,816 paths
with nonunits. An independent review checked the weighted
identity and an additional 8,928 tiny trajectories. The
full 110,894,726 mixed bits and 222,298,111 zero bits at the
upper endpoint passed 1,908 row checks over 318 spans on two
small prime moduli, including the transition to plain squares.
The final states matched independent modular exponentiation.

The counted allowance is 3,784,224 check squares and 511,904
products including correction powers. This charges a fused
square and optional tripling per correction bit. Pricing a
check square at twice 6.309055 ms and a product at four check
squares, plus ten seconds per span, gives **76,766.80 seconds
or 3.6805%** of main arithmetic. Charging another full product
on each of 816,624 possible correction bits gives 117,983.80
seconds or 5.6566%. Both fit the assumed 10%. These calculations
leave the price of the production GPU product implementation,
checkpoint traffic, restart rate and shared hardware failures
open. A fresh non-quartet T4 trial should measure a complete
mixed check with a dense state, compare against GMP and the
wide implementation, and test fault recovery before scaling.

## Reproduction

The [driver](gfn_bases.py) uses the existing local quartet
archive, including proof-prefix and host carry helpers, and
the sibling eff-prime-search checkout. No accelerator is
needed to repeat these checks. On one low-priority Apple M4
thread the complete census, proof preparation, CPU controls
and pricing took 22.37 CPU and 22.80 wall seconds with peak
RSS 318,636,032 bytes. The mixed check took 1.68 CPU and
1.70 wall seconds, peak RSS 134,561,792. Independent sample
reproduction including the root walk used 4.32 CPU seconds
before compilation. Separate pilots, an initial byte-padding
assertion corrected against the independent exponent heads,
and the earlier auxiliary checks are outside these replay
times. No new T4 or Colab run.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_bases.py --census
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_checks.py
~~~
