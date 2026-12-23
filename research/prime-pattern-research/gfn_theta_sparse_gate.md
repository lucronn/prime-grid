# One ordinary bit with a shared budget for direct checks

## Protocol before the experiment · December 21, 2026

Take the [annual random-order model](gfn_theta_occupancy.md)
on the same 6,151,504 known 32-bit survivors. Use just the
ordinary parity bit per row and retain the existing marginal
assumption that each remaining progression prime \(p=1+2^{23}k\)
has conditional square probability at most \(1/(kp)\).
On a positive bit scan progression primes from 32 through
43 bits in order until a proper divisor, or until the list
is exhausted, in which case attempt one proof. A confirmed
divisor permits continuing to the next row. Reserve Q tests
for one complete scan of the Q primes and \(W=2^{20}\)
additional tests **across all earlier scans**. Charge
exhaustion or a proof dispute as failure.

* Predict the false displacement bound is the [single false
  row probability](gfn_theta_occupancy.md#counting-false-nominations-that-can-displace-a-prime)
  times M times a per-row term. Use the marginal square
  tail above 43 bits with the \(3\cdot5\cdot7\cdot11\cdot13\)
  wheel. For the scanned positions charge the sum of
  \(\operatorname{rank}(p)/(kpW)\) by a first-moment
  inequality. No independence of square events is required.
  Compare with charging the whole scan per false positive.
  Retain the conservative .282 and \(1.47\cdot10^{-9}\) gate
  constants, the bounded shuffle, both densities and the
  original proof and replay reserves. Allow 30 extra seconds
  for preparation, all direct probes, confirmations and logs.
  Require at most two extra rows compared to error-free
  nomination and a larger annual seconds-per-row allowance
  than the clipped field word at both fee schedules and
  densities. Claim zero savings absent affordable parity.
* On five rows use every multiset of absent, true,
  early false at ranks one, two or three, and late false.
  Check every permutation, positive sample size and extra
  budget from one through six. Require the exact loss to be
  bounded at every point. Require failures on omitting either
  the late or interruption term. Also use matched constructed
  generalized Fermat rows \(B^{2^e}+1\) at design \(e=2,3\)
  and held-out \(e=4\), \(B=8\bmod12\). Seek four cases
  at each exponent, a proved prime, \(97q,97^2q,193^2q\)
  with q a larger proved prime. Scan up to 512 terms per
  fixed congruence class starting at the least positive root,
  using the least base in the prime control. Require direct
  division to agree with the predicted ordinary and
  progression screen outcomes, retaining all primes.
  Here the small screen means the numerical interval
  \(32<p<128\). Use explicit circle enumeration on a separate
  small fourth-power panel to check the parity identity.
* Check the 43-bit progression list against a second
  primality implementation or independent divisor sieve and
  compare every modular response using two 32-bit D outside
  the physical strip. Keep the physical exponent and shift
  for this timing. Use full scans even after a divisor.
  Require twice the larger observed time per probe times
  \(Q+W\), plus twice setup time, to fit the allowance.
  Timing is a sensitivity and arithmetic checks can fail
  safely. No new physical prime labels or cloud use.

### Additional analytical interval before the second run

The first replay cleared the two-position target at both
densities with one extra position each. At .99 the ideal
margin exceeds \(4.8\cdot10^{-8}\). Before revising the bound,
test the same physical cutoff and same work allowance using
proved progression positions in the interval 43 to 44 bits
for the **marginal estimate only**, then use the same wheel
for the rest. Predict that the .99 quota now equals the
error-free quota and nominal still needs one extra row.
Require the original calculation to reproduce and the
larger of both timing projections to fit in 30 seconds.

## A screen charged only on parity positives

For \(N=X^2+1=(2^{48}D)^{2^{22}}+1\), let O be the
parity of the number of positive even-odd solutions
\(a^2+b^2=N\), including \((X,1)\). In the [ordinary
count](gfn_circle_minimum.md#the-minimum-over-any-number-of-prime-factors)
this is \(\tau(N)/2\bmod 2\), since all prime divisors are
one modulo four. One can also write it as
\[
 O=[z^N]\Delta(z)\,T(z)^4,\qquad
 \Delta=\sum_{a>0,\ a\text{ odd}}z^{a^2},\quad T=\sum_{b>0}z^{b^2}
\]
in characteristic two. A prime gives one. Every squarefree
composite has at least two distinct prime factors and
gives zero. Thus a false positive requires \(p^2\mid N\)
at some progression prime \(p=1+2^{23}k,\ k\ge512\).
This argument uses only one coefficient and no individual
depth bins. The expensive unresolved step is obtaining O.

On the same uniform list of n distinct candidates from
\(M=6151504\), evaluate O in order. For each one, including
the eventual true candidate, compute
\((2^{48}D)^{2^{22}}\bmod p\) at the Q = 72,672 progression
primes between \(2^{32}\) and \(2^{43}\), in increasing order.
Stop that scan at the first verified minus one, discard the
composite and continue with the list. If the whole scan
passes, pay for the single deterministic proof and independent
replay. Exhaustion of the common \(Q+W=1,121,248\) probe
budget, failed verification or any dispute forfeits success.
For resource accounting each primary modular test uses one
probe. Confirming discovered divisors and keeping receipts
have their own allowance within the 30 seconds.

A position rejected with O zero or by exact division cannot be
prime. Positive O alone does not establish primality. This
preserves the ordinary-bit recall while changing which false
positives can spend the single proof.

## Why the rank weights matter

Condition on the common 32-bit census and signs as in the
[occupancy calculation](gfn_theta_occupancy.md#replacing-the-columns-on-a-random-slate).
Retain the [marginal square law](gfn_theta_strip.md#conditional-risk-and-price)
\(\Pr(p^2\mid N_i)\le1/(kp)\) separately for every row i.
There is no new independence condition on these events.

Fix every status, including all divisibilities, **before**
drawing the random order. If the list contains a true prime,
let B be the set of false O positives before its first
occurrence. Take B empty if there is no such hit. For each
specified false row the probability of membership in B is
\(L_t(n)\) for t true primes in the entire population,
since that row must be first of its \(t+1\) marks and at least
two marks must be in the sample. For the quotas here use
\(L=\max_{t\ge1} L_t=L_2\), as [verified by the first-error
calculation](gfn_theta_occupancy.md#counting-false-nominations-that-can-displace-a-prime).
The numerical replay rechecks the comparison with t equal
to one and three, and the .2 bound for larger t.

For \(p<2^{43}\) let \(r_p\) be its one-based rank in the
screen. Charge per false row the weight
\[
 Z_i=\sum_{p\ge2^{43}}[p^2\mid N_i]
       +\frac1W\sum_{2^{32}<p<2^{43}}r_p[p^2\mid N_i].
\]
If any row in B has an unscanned squared prime, the sum of
weights on B is at least one. Otherwise each row in B has
a scanned squared prime, and the **first** verified divisor
costs at most that prime's rank. The total work on B is then
at most \(W\sum_{i\in B}Z_i\). When that sum of weights is
below one the scan of the true prime has all Q probes left.
Thus the loss event is bounded by the sum of weights in
either case, also when several squares fall on one row.
Averaging over orders first and then statuses gives loss at most
\[
 ML\left(\delta_{43}
 + \frac1W\sum_{2^{32}<p<2^{43}}\frac{r_p}{kp}\right),
 \qquad
 \delta_{43}=\sum_{p\ge2^{43}}\frac1{kp}.
\]
With equal cost per probe, exchanging inverted adjacent
weights shows that ascending p minimizes this upper bound
because \(1/(kp)\) decreases strictly. This is a work budget
for hypothetical false positives, independent of whether
the first strike is itself squared.

## Tail and physical allowance

The [checker](gfn_theta_sparse_gate.py) charges each finite
term upward in multiples of \(10^{-32}\). The first 72,672
marginal terms sum to at most
\(1.749500187204\cdot10^{-11}\). Multiplying each by its
own rank gives less than \(4.438881113\cdot10^{-9}\)
expected primary probes per row spent against this bound.
Multiplying every term by Q gives
\(1.271396777\cdot10^{-6}\), over 286 times larger.

At \(S=2^{23}\), \(J\ge 2^{20}\), keep only the 5,760
classes of k modulo \(P=15015\) with \(1+Sk\) coprime to P.
Every progression prime at these positions is included.
The first term plus an integral on each class gives
\[
 \sum_{\substack{k\ge J\\1+Sk\ {\rm prime}}}\frac1{k(1+Sk)}
 \le \frac{5760}{S}\left(\frac1{J^2}+\frac1{PJ}\right).
\]
Starting at \(J=2^{20}\) this gives
\(4.423663401\cdot10^{-14}\) for the entire tail. The second
calculation counts 69,498 primes at \(2^{20}\le k<2^{21}\)
analytically for the error budget, bounding those terms by
\(3.772818437\cdot10^{-15}\). Applying the wheel at \(2^{21}\)
bounds the full tail by \(2.573501033\cdot10^{-14}\). The
actual candidates still receive the same 43-bit screen.

Use \(p_0=32(1.781072417990197)\rho/333192839\), the [conservative
gate charge](gfn_theta_pair_gate.md#first-error-cross-check)
\(.282\,n(n-1)p_0^2/(2(M-1))+1.47\cdot10^{-9}\), and
\(M/2^{64}\) for permutation exhaustion. Subtract all three
probability debits including the screen loss from
\(1-(1-p_0)^n\) before requiring .504091771761. Subtract
.0040042001 for execution. The final score includes the
same setup, one base-three Proth proof with eight retries
and independent windowed replay. The [annual reservation](gfn_circle_large_shift.md#annual-performance-requirement)
rounds upward to 5,190,747.013 or 5,481,887.418 seconds.
Allow a further 30 seconds for the entire secondary screen.
All order, preparation and ordinary bit costs beyond the
fixed charges belong inside the per-row caps.

| Quota or price | Nominal | .99 density |
| --- | ---: | ---: |
| No false flags | 4,100,226 | 4,141,643 |
| Ordinary alone | 4,100,570 | 4,141,994 |
| Clipped field word | 4,100,263 | 4,141,680 |
| Charge Q per false, first tail | 4,100,249 | 4,141,666 |
| Ranked work, first tail | 4,100,227 | 4,141,644 |
| Ranked work, refined tail | **4,100,227** | **4,141,643** |
| Refined loss upper | .000000045509 | .000000046058 |
| Refined net proof floor | .500087611088 | .500087573766 |
| Historical seconds per row | 6.4305764015 | 6.3662713051 |
| Slower seconds per row | 6.3595704779 | 6.2959754334 |

At the refined crossing the preceding row fell short by
\(4.5400\cdot10^{-8}\) / \(8.1874\cdot10^{-8}\).
The .99 crossing has only \(2.106\cdot10^{-9}\) excess
probability. The arithmetic transfer to 100 million digits,
the square law and the occupancy and incident models remain
assumptions. The clipped word does not need the square law.
For a comparison imposing that law on the same candidates,
at identical per-row fees set to the old slower clipped-word
thresholds, the new reservation saves 198.94 / 202.95 seconds
net, .0006304% / .0006431% and speedups 1.00000630× /
1.00000643× over one year. These are allowances. The larger
potential simplification is that a single ordinary parity bit
would suffice at that price.

## Controls and replay

All 7,560 order, count and budget checks passed. Omitting the
interruption term failed 1,097 times and omitting the tail
failed 820 times. Direct circle counts on 12 small fourth
powers gave 24 points, four positive bits and exact agreement
with the divisor count. The three matched power panels gave
the following bases, using exact factors and FLINT primality.

| Exponent | Prime | \(97q\) | \(97^2q\) | \(193^2q\) |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 20 | 6,272 | 1,257,572 | 676,508 |
| 8 | 140 | 13,976 | 3,743,804 | 8,195,216 |
| 16 | 44 | 20 | 3,618,128 | 13,444,388 |

All passed the initial cutoff 32. On each panel ordinary
parity retained three rows, and the additional direct screen
through 127 retained two including the prime. The unscreened
193 square supplies the false control at the new exponent.
The rows were engineered for these outcomes and are not an
estimate of prime enrichment. No predictors were fitted.

The progression sieve and FLINT primality checks agreed at
every scanned position. Python integer powers and GMP powers
agreed at all 145,344 probe positions per timing pass. The two
odd D outside the strip were 2,147,483,651 and 4,294,967,291.
At the physical exponent and shift, one M4 core took .922
to .934 microseconds per probe with list setup .145 to .149
seconds. Twice the largest observed transfer including setup
was 2.391 seconds rounded up, inside the 30-second allowance.
This timing covers raw responses. Actual receipt handling,
control overhead, confirmations and transfer to sustained
running need measurement within that same allowance.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --python 3.12 python -B -u gfn_theta_sparse_gate.py
~~~

The two local runs together used 1.37 CPU / 1.47 elapsed
seconds with peak RSS 55,590,912 bytes. No physical prime
labels, GPU work, training or cloud use. The ordinary
coefficient still has no demonstrated evaluator at about
6.30 seconds per input. A literal even-coordinate scan would
take at least \(2^{166096402}-1\) positions on a physical
row. Credit zero measured savings against the [current
conventional price](gfn_wave_quantile.md#repriced-checkpoints).
Next test whether the ordinary coefficient admits a direct
calculation at the one prescribed index that avoids the
individual depth bins and their simultaneous mark tables.
