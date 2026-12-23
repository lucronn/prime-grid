# Repeated cubic character probes on verified generalized Fermat numbers

## Protocol before observing the three panels · December 21, 2026

The [sequential calculation](gfn_noisy_stop.md) needs a fresh
source of information. At a prime \(N=B^E+1=2\bmod3\), cubing
permutes the field. At a composite some components can collapse.
Test whether the signs of the eight quotients for the transition
\(Y\mapsto Y^3\) identify that difference before a full power.
A competing prediction is that one component where cubing still
permutes masks the other components. Test both at the reduced
sizes and bound the signal for every physical input possible.

* Use \(B=2^{26}D\) and take the first 4,096 common survivors
  from the ascending odd D at or above 53,000,001 for E = 4,
  57,000,001 for E = 8, and 61,000,001 for E = 16. Stop at
  100,000 integers in each panel. Remove multiples of three,
  perfect powers and every direct strike through 1,024.
  Keep E = 32 at 65,000,001 for an independent confirmation
  after a win. Group consecutive survivors into 32 blocks of
  128. All D are smaller than \(2^{26}\). Decide every common
  survivor with GMP base-three Euler and the Proth criterion.
  Independently replay positives using Python integer powers.
  Verify eligibility, labels and scores by a second implementation.
* Draw an independent uniform X in [0,N) per probe. Set
  \(Y=X^3\bmod N,\ u_i=B^{Ei/4}\bmod N,\ 0\le i<8\).
  Use the Jacobi signs of \(Y^2+Yu_i+u_i^2\), where a
  negative sets bit i in the word. This is the polynomial
  quotient of \(Y^3-u_i^3\) by \(Y-u_i\) including at
  equality. Return a separate exact composite signal on
  any zero. Use Python 3.12 Random seeded by
  \(202612211131+2^{32}E+D\) per row. Check sample words
  by direct integer arithmetic and a separate Jacobi routine.
* On E = 4 alone draw four words per row. Group words by
  least cyclic rotation. Give each code one pseudocount of
  each class before pooling. Sort by increasing prime to
  composite count ratio, then by code. Freeze the lowest
  128 codes as adverse. This yields exactly fair bits on
  the uniform distribution. Exclude zero events from the
  training table. Freeze both tests' selections before
  inspecting either test panel's labels.
* Use the [selector](gfn_noisy_stop.py) at a = .20 and
  .99 density, lower cutoff at (10,5), strict draw count
  1,100,251,809 and upper threshold \(2^{44}\). Submit
  each row separately to measure recall and total calls.
  On a zero terminate as an exact negative. Use one
  Random(202612211132+E) stream in row order for the
  boundary draws. Independently time 12 fresh-word
  positions using the same initial sequences and compare
  their shared prefixes. Report costs for the full selector
  and for 12 words separately. Include preparation, selection,
  all nominated proofs, independent replays and unselected
  classification cost. Charge training once for transfer.
* For the top-list control order by the fewest adverse
  replies among 12, placing any confirmed zero last and
  omitting it. Take up to 16 in each block and compare to a
  matched random order and to that order after the ordinary
  screen through 16,384, with empty slots left empty.
  Use PCG64(202612211133+E) for priority and then for 4,095
  within-block hypergeometric shuffles and 4,095 paired
  bootstrap block resamples. Report hits divided by the
  conditional random mean, recall, missed primes, occupied
  blocks, time and retained composite counts after 1, 4,
  8, 12, 24 and 48 observations. Estimate the lag-one
  correlation on the fixed responses in each class.
* Require prime adverse frequency at most .20 and composite
  frequency at least .49 on each test, at least .90 empirical
  prime recall for the sequential rule, at least 1.10× random
  yield, one-sided shuffle p below .025 with bootstrap lower
  limit above one, and at least the deeper control's hits
  and occupied blocks. Retire this proposal after any miss.
  Use independently simulated noisy bits and repeated copies
  of the first simulated bit as positive and dependence controls.
  Do not extrapolate reduced-site error frequencies to the
  physical grid. Price only a route passing all tests.
* Prove or refute the character bound by complete small
  finite distributions including repeated prime powers and
  zero events. Check the bound on any eight-bit classifier,
  the one-proof model and the cost of achieving a gain at
  44 and 79 bits. Assume no candidate signal besides the
  returned bits and known common screen for the information
  comparison. Retain all setup, proof and replay reserves.
  Use local low-priority CPU only.

## Verdict on the two held-out panels

**Retire this source of evidence.** In 93,512 calls the
sequential rule nominated zero of 257 verified primes. The
independent synthetic replies retained 239 of 257 and passed
zero composites. Repeating the first synthetic bit on each row
retained 207 primes and 3,994 composites.

The [experiment](gfn_cube_probe.py) trained on 362 positives
out of 4,096 at 63 digits. The holdouts contained 176 and 81
positives, each out of 4,096. The first and last D were
53,000,003–53,028,773, 57,000,001–57,036,785 and
61,000,001–61,020,953. Both rankings and both sequential
runs finished before labeling either test. The E = 32 panel
is still sealed. The full positive label test follows because
\(N=D^E2^{26E}+1\) with odd \(D^E<2^{26E}\).
Here \(N=5\bmod12\), so Euler's criterion requires the
base-three result to be −1 at primes. Proth's theorem makes
that result sufficient. Python and GMP agreed on every positive.

| Quantity | E = 8, 125 digits | E = 16, 250 digits |
| --- | ---: | ---: |
| Prime adverse replies | 998/2,112 = 47.25% | 472/972 = 48.56% |
| Composite adverse replies, clean words | 23,608/46,984 = 50.25% | 23,938/48,124 = 49.74% |
| Adjacent clean correlation, prime / composite | −.02933 / −.00312 | .01099 / .00193 |
| Sequential calls / zero exits | 46,736 / 39 | 46,776 / 42 |
| Primes still active after 1, 4, 8, 12, 24, 48 | 176, 126, 98, 65, 26, 3 | 81, 46, 34, 27, 10, 1 |
| Composites still active at the same points | 3,914, 2,666, 1,789, 1,112, 375, 50 | 4,010, 2,723, 1,851, 1,154, 389, 56 |
| Ordinary random hits / occupied blocks | 17 / 16 | 13 / 11 |
| Deeper sieve hits / occupied blocks | 23 / 19 | 14 / 12 |
| Twelve-word hits / occupied blocks | 29 / 18 | 14 / 10 |
| Twelve-word recall / missed | 16.48% / 147 | 17.28% / 67 |
| Lift over random mean, 95% block interval | 1.318 [0.852, 1.814] | 1.383 [0.718, 2.118] |
| One-sided shuffle probability | .07056 | .12109 |

The first replay reported rows reaching call h. For the
specified **after** count use strictly more than h calls,
since neither run nominated anyone. The first diagnostics
also included the 56 zero words per panel as adverse.
The table omits those words and the adjacent pairs touching
them. The ranking excluded every row with any zero in both
runs, and a zero always terminated a sequential walk.
All decisions, nominees, hits and hashes agreed.

### Comparing the two rankings

Each fixed list used 16 places per block, 512 per panel.
A fresh draw after ordinary screening through 16,384
averages **44.62848** primes across both panels. It reaches
43 or more with probability **.6350493**. The actual deeper
draw had 37 hits and the learned ranking 43. The two selections
shared 174 candidates and seven positives, with 285 of the
learned selections already removable by the deeper sieve.

This additional diagnostic conditions on each block's eligible
count n and prime count g. Multiply the polynomials
\(\sum_x {g\choose x}{n-g\choose16-x}t^x\) and normalize
at one. The derivative gives the expected count after
normalization. Summing the upper coefficients gives the
inclusive tail for a fresh draw. The reference describes a fresh
random draw from the eligible pool. On the full common pools the exact
tails were .068572 and .127842. Pooling gives .026389
against a mean of 32.125, or .031512 against 32.51473 after
removing rows with zero words. The separate predeclared
tests determine the decision.

| CPU ms on M4, final replay | Random | Deeper | Twelve words | Sequential |
| --- | ---: | ---: | ---: | ---: |
| Preparation E = 8 / 16 | 5.56 / 4.98 | 10.40 / 8.30 | 622.53 / 1,285.00 | 616.76 / 1,250.79 |
| With selected verdicts and replay E = 8 / 16 | 20.32 / 75.35 | 26.45 / 79.92 | 639.89 / 1,356.50 | 616.76 / 1,250.79 |
| Both panels plus training where used | 95.68 | 106.37 | 2,169.28 | 2,040.45 |
| Additional unselected labels for evaluation | 582.17 | 579.64 | 578.46 | 667.31 |

Training cost 172.90 ms once. Full test labels took 127.12
and 540.18 ms including 38.70 and 90.93 ms for independent
positive checks. The instrumented selector also checked
overlapping word sequences. The twelve-word ranking cost
20.39 times as much as the deeper draw, or 18.77 times
as much with training free. These measurements apply only
to the two reduced panels.

## Signal available to any classifier

For the [shift-four inventory](gfn_shift_four.md) let
\(E=2^{23}, B=16D, N=B^E+1\). Since \(3\nmid B\),
\(N=2\bmod3\). At least one prime divisor \(\ell=2\bmod3\)
occurs to odd multiplicity. At this component cubing permutes
the field. The eight \(u_i\) are distinct because \(B\)
has order \(2E\). Every
\(F_i(Y)=Y^2+Yu_i+u_i^2\) has roots \(u_i\omega^{\pm1}\)
for a primitive cube root \(\omega\). These quadratics are
irreducible here and their roots are disjoint because the
groups of orders eight and three intersect trivially.

Condition on no zero. This component stays uniform since it
has no zeros and uniform X has independent CRT coordinates.
In the product of any j signs, its contribution is the
quadratic character of a squarefree monic degree \(2j\)
polynomial. The smooth curve \(v^2=\prod F_i(Y)\) has genus
\(j-1\) and two rational points at infinity. Hasse–Weil
therefore bounds the character sum plus one in absolute
value by \((2j-2)\sqrt{\ell}\). Every other component has
conditional character expectation of magnitude at most one,
including those raised to even powers.

At cutoff \(Q=2^b<\ell\), use
\[
 b_j=(2j-2)/\sqrt Q+1/Q,\qquad
 D_*=\sum_{j=1}^8 {8\choose j}b_j,\qquad
 A=\sum_{j=1}^8 {8\choose j}b_j^2 .
\]
For the clean word law C relative to uniform U, Walsh
inversion gives \(|C/U-1|\le D_*\). Parseval gives
\(E_U(C/U-1)^2\le A\). Thus any fixed half of the 256 codes
has probability within \(D_*/2\) of one half. At a prime
one can use \(Q=2^{1024}\) conservatively, giving deviation
below \(10^{-100}\). This alone precludes a 20% adverse
rate on primes under fresh uniform draws, regardless of
the training method. For the full clean word relative to
the prime law P, Taylor's theorem on \(x\log x\) gives
\[
 D_{\rm KL}(C\Vert P)\le \kappa
 = A/[2(1-D_*)]+10^{-100}.
\]
The last term covers the pointwise prime log density.
These bounds allow mixtures over eligible numbers.

### Exceptional zeros

Each \(u_i\) is a cube in the order-eight group. At a
divisor r, a zero requires a cube of exact order three,
hence \(r=1\bmod9\). There are then exactly 48 roots
across the eight disjoint degree-six equations in X.
All divisors are \(1\bmod 2^{24}\). Put \(m=9\cdot2^{24}\),
\(L=\lfloor333192839/b\rfloor\), a cap on the number of
distinct divisors that are prime, and \(Y=m2^{24}\).
The union bound gives \(z\le48L/Q\). At b = 44 sharpen it
by integrating the count of contributing primes against
\(dt/t^2\). From Q to Y the
[Montgomery–Vaughan bound](https://doi.org/10.1112/S0025579300004708)
is \(2t/(\varphi(m)\log(t/m))\), then use L. This gives
\[
 z\le\frac{48}{m}\left[
 6\log\frac{\log(Y/m)}{\log(Q/m)}+\frac L{2^{24}}\right].
\]

| b | \(D_*\) | A | \(\kappa\), nats | z |
| ---: | ---: | ---: | ---: | ---: |
| 44 | .000366688 | \(6.40057\,10^{-10}\) | \(3.20146\,10^{-10}\) | \(8.20376\,10^{-7}\) |
| 79 | \(1.97821\,10^{-9}\) | \(1.86282\,10^{-20}\) | \(9.31406\,10^{-21}\) | \(3.34920\,10^{-16}\) |

## Adaptive observation limit

Assume independent prime flags with probability p and
conditionally independent candidate tapes. A call reveals
only eight signs or a zero, using a fresh hidden uniform X.
The selector may choose the next row from the whole history.
The result covers the information in these replies. Reading
X, using correlated inputs or additional arithmetic features
would change the observation model.

Under the all-composite reference law, start each \(L_i^*\)
at one. On a clean reply multiply by its conditional prime
probability divided by its conditional clean composite
probability. On zero leave it alone. Use a frozen value after
the first zero on that row. These processes are mean-one
martingales. For \(X_i=\log L_i^*\) after at most T calls,
\[
 E_0\sum_i X_i\ge-\kappa T,\qquad
 E_0\sum_i (X_i^+)^2\le2\kappa T .
\]
The first inequality sums conditional entropies. The second
uses \(e^x\ge1+x+(x^+)^2/2\).

Put every zero row and the k final nominees in K. Then
\(E_0|K|\le j=k+zT\). On other rows the true likelihood ratio
is at least \(L_i^*\), since the composite law also pays
its probability of a clean reply. Write \(q=1-p\). The
probability F of missing a prime among the nominees satisfies
\[
 F\ge E_0\left[q^{|K|}\prod_{i\notin K}(q+pL_i^*)\right].
\]
Indeed the displayed event weight requires every member of K
to be composite and sums out the other flags on each transcript.
Jensen's inequality, \(\log(q+pe^x)\ge px\), and Cauchy–Schwarz
on the positive contributions from K give
\[
 \log F\ge j\log q-p\left(\kappa T+\sqrt{2j\kappa T}\right).
\]

The [directed calculation](gfn_cube_probe_bounds.py) uses
the [upper-height prior](gfn_size_conditioning.py), one paid
nominee and the [short-list target](gfn_noisy_stop.md) of
.504091771761 gross. T counts complete observations, with
any excess supply granted for free.

| Depth | Density | Minimum rows from occupancy | Gross ceiling at 37,812,943 calls | Necessary calls for gross target |
| ---: | ---: | ---: | ---: | ---: |
| 44 | 1 | 2,981,983 | .000007741228 | 3,534,767,228,722 |
| 44 | .99 | 3,012,104 | .000007663816 | 3,570,471,964,428 |
| 79 | 1 | 1,660,851 | .000000422293 | 4,922,111,117,992,425,907,338 |
| 79 | .99 | 1,677,628 | .000000418070 | 4,971,829,452,580,477,487,379 |

The 44-bit pool has 3,271,642 measured survivors. The
79-bit scenario needs more than the 1,654,046 / 1,670,831
intended positions in the separate [campaign model](gfn_joint_exposure.md).
Those calculations use different supply and exposure laws.
All crossings here are necessary conditions.

For an equal-net sensitivity use .500088250030704 and
.500088407581535 plus .0040042001 loss. Reserve 1,953.681937
and 119.125625 T4-years, plus 5,491,039.394 seconds for
setup, proof, recovery and independent replay. At half the
112,353.622917 T4-year historical budget this leaves at most
.483026 / .478196 seconds per complete observation at 44 bits,
and .347 / .344 **nanoseconds** at 79 bits, rounded up.
An implementation reading one packed 332,192,807-bit input
per call at [320 GB/s](gfn_warp_ring.md) would spend at least
20.23 billion T4-years on those reads at 79 bits. At 44 bits
the read estimate is only 14.53 T4-years. The memory comparison
is conditional on this traffic. The empirical failure and the
prime-side bound suffice to retire the proposed classifier.

## Reproduction

Use the [single-thread environment](gfn_ring_probe.md#resources-and-reproduction)
and run the two linked Python scripts with assertions enabled.
A separate implementation used primorial gcd eligibility,
unreduced FLINT signs and independent ranking. It reproduced
the inventories, label hashes, adverse mask, selections,
strict survival counts and the exact block tails. The mask
SHA-256 over ascending adverse bytes is
`00aa7347f63e1da9ef1b440cf31a78e92d85a53089cc8570533bc7628a835bd0`.
All panel digests print during replay.

The bounds script exhaustively checked 5,445 inputs in 21
fields and 172,278 inputs across six CRT examples including
repeated powers, with 96 and 60,384 zero replies respectively.
It compared 3,060 field coefficients plus the composite
checks. Arb used 256-bit arithmetic and checked both adjacent
integers at every crossing. An independent Decimal calculation
matched the integers after replacing a rounded density
constant with the full precision value of \(e^\gamma\).

Two parent experiment runs used 5.45 and 5.44 CPU seconds
and the bound checks .85 and .88 CPU seconds on the M4.
Peak parent RSS 89,964,544 bytes. The separate panel run
used 4.44 CPU seconds, peak 56,377,344 bytes. All work was
local at low priority. This detector earns zero savings against the
[projected discovery cost](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds).
