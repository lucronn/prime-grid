# Can short fractions share the active generalized Fermat powers?

## Test protocol · December 21, 2026

In the [integral dictionary](gfn_state_dictionary.md) each
entry is a single bounded cyclotomic integer. Now permit
quotients of two such arrays with 40 magnitude bits per
coefficient. Change the entries and the assignments at
every position on every candidate, including those that
fail the terminal comparison. Keep the exact physical
binary power of three. Allow all projections, inversions,
routing and later certificates at zero cost in the lower
sensitivity. Ask if a changing dictionary can make an
entire search fit on one T4 for a year.

* On every live [shift-four input](gfn_shift_four.md#inventory-and-the-shared-calculation),
  predict an unconditional compulsory defect among the
  last three mixed bits and six plain steps. Seek a bound
  of three candidates per defective transition with fixed
  bit. Test the resulting minimum inventory against 16 GiB
  of dense signed pairs. Use the seven-Frobenius height
  bound on relative conjugates, then local valuations.
  Verify every nine-bit word against exact rational
  power paths, with examples requiring both exceptional
  tails. Check the integer constants and the incidence
  bound by small enumerations. Include projective scaling,
  nonzero defects with shared lanes and a failure control
  for dropping a box or height hypothesis.
* For a time sensitivity use the old and new primary counts
  1,562,424 and 1,578,221 at the two assumed densities.
  Sample **eight** independent uniform inputs with replacement
  from the frozen first 3,600,000 40-bit survivors through
  product 56,032,534,376. Draw raw index pairs uniformly,
  reject duplicate representations except the first, require
  the primitive condition and check all 4,882 screening
  primes. Preserve the sampled indices. Take the actual
  [side omissions](gfn_order_remainders.md#how-many-powers-remain).
  Count nine-bit *transition* windows whose three high bits
  are not all equal. Predict at least 183,520,000 such
  windows on every sampled exponent. Verify the counter by
  direct small enumeration. Verify each exponent by residues
  modulo two independent primes and an exact division check.
  Stop this gate on the first miss. No resampling after
  inspection of exponents.
* Conditional on the stated independent sampling law,
  require one-sided risk below .05 and a simultaneous
  lower bound over **every** sublist of either quota,
  allowing staggered starts with contiguous unit steps.
  Require over one year at the optimistic .00648008869930816857
  T4-seconds per dictionary occurrence. State the actual
  break-even cost. Keep the effect of cache reuse, inactivity,
  skipped steps and different power recodings outside the
  cost transfer. The physical draws inspect exponents alone.
  No prime labels, GPU, cloud work or ranking. Use a single
  priority-19 local M4 thread.

### Refinements after observing the eight counts

Keep the prespecified threshold and all eight draws.
Try a purely local height bound at the two places above
three. Grouping four power-basis coefficients into a
single element of the eighth cyclotomic field should
give a valuation bound of 51 at each place. Predict
that even **seven** global steps are impossible on
the common last mixed bit followed by six zeroes.
Test sharpness by constructing a six-step ratio, verify
the short global tails for all words and count the
implied eight-step windows from the original nine-bit
marker. A separate review suggested applying the
incidence bound to only the guaranteed retained rows
on each list. Reprice both changes algebraically with
the original samples. No new sampling gate.


## A sharp three-lane capacity

For the [full order calculation](gfn_symmetric_carry.md#full-order-certificate)
with the [shift-four omissions](gfn_order_remainders.md#how-many-powers-remain),
write \(B=16xy=2^s d\), d odd, \(4\le s\le10\),
\(L=2^{23}\), \(N=B^L+1\), \(H=d^L/W\). Here W is the
product of the smallest retained prime powers reaching
\(2^{37}\), one per retained prime. Start at three, process
every bit of H after the leading one in order, then append
\(sL-1\) zeroes. The required state update is
\(X\mapsto 3^bX^2\bmod N\). The final sign and side checks
still apply. The input is a unit because \(N=2\bmod 3\).

Take a primitive \(2L\)-th root \(\zeta\) and
\(K=\mathbb Q(\zeta)\). A dictionary entry is \(A/C\), with
each array of L integral power-basis coefficients of absolute
value below \(2^{40}\). Reduction at \(\zeta=B\) identifies
\(\mathbb Z[\zeta]/(\zeta-B)\) with \(\mathbb Z/N\). Require
the denominator to reduce to a unit on each using lane.
Each entry pair \(A/C\to P/Q\) with bit b gives a defect
\[
                 F=PC^2-3^b QA^2 .
\]
It belongs to the corresponding ideal on every using
lane. For different B the ideals are pairwise coprime.
A common prime ideal would lie over a prime dividing both
candidate moduli and their base difference. All prime
divisors exceed \(2^{40}\) after the common sieve, and
the nonzero base differences are smaller. This works
even with shared rational prime divisors.

For each embedding let \(a=\max(|A|,|C|)\) and
\(p=\max(|P|,|Q|)\) there. Each has root mean square
below \(2^{52}\). Indeed the embeddings give a rotated
Fourier grid so the mean square of one array is the
sum of its squared coefficients. The maximum squared is
at most the sum over the two arrays. As \(|F|\le4pa^2\),
the geometric mean gives
\[
         |\operatorname{Norm}(F)|^{1/L}<2^{158}.
\]
If F is nonzero, four different using lanes would force
the left side above \((16\cdot52097788600)^4>2^{158}\).
Thus at most **three distinct candidates** can use a
nonzero defect at fixed bit, even at different times.

This is sharp on the screened physical grid. At x=237380
take y=219470, 219521 and 219538. Put
\(B_0=833629184960,\ a=64567360,\ Z=\zeta-B_0\).
The three dilations \((B-B_0)/a\) are −1, 2 and 3.
Take the transition
\[
      Z/a\quad\longrightarrow\quad(Z+6a)/(4a-Z)
\]
at bit zero. Its defect is
\((Z+a)(Z-2a)(Z-3a)\). Both arrays of each entry fit,
the denominators are nonzero and smaller in absolute
value than \(2^{40}\) after substitution, and all three
pass the common sieve. This checks local capacity only.
Whether the literal powers visit these residues is open.
Adding y=219473, the step from 1 to
\(1+\prod_{i=1}^4(\zeta-B_i)\) gives a counterexample
without the box. Its constant coefficient needs 159 bits.

## Seven consecutive global transitions

Call a transition global if its defect vanishes in K.
For r successive global steps with binary word w,
the final fraction is \(3^w\alpha^{2^r}\) for starting
fraction \(\alpha\ne0\).

The original nine-step argument uses the [height bound at
seven](gfn_cyclotomic_power.md#allowing-a-denominator).
The logarithmic height of each entry is below 52 bits by
the same geometric mean. For any automorphism \(\sigma\)
of K the quotient \(\sigma(\alpha)/\alpha\) raised to
512 has height below 104 bits because the rational factor
\(3^w\) cancels. If this quotient were nontorsion its
512th power would have height at least
\(64\log_2(7/2)>104\). Thus all conjugate quotients
are roots of unity, giving equal valuations at the
primes over three. The following stronger argument uses
just the numerator and denominator at those places.

The order of 3 modulo \(2^{24}\) is \(2^{22}=L/2\)
by the two checked modular powers. Hence 3 is unramified
with exactly two primes above it, both of residue degree
\(L/2\). Put \(u=\zeta^{L/4}\) and
\(\pi=1+u+u^3=1+\sqrt{-2}\) for a choice of sign.
Since \(\pi\bar\pi=3\), \(\pi+\bar\pi=2\), and each
absolute norm in K is \(3^{L/2}\), they generate the
two primes. Write the integral array A uniquely as
\[
         A=\sum_{i<L/4}\zeta^i A_i(u),
       \qquad A_i(u)=\sum_{j=0}^3 a_{i+jL/4}u^j .
\]
The integral power basis gives a free module over
\(\mathbb Z[u]\) with the indicated basis. Thus
\(\pi^k\mid A\) forces \(\pi^k\mid A_i(u)\) at every
i. A nonzero four-term block has absolute norm in
\(\mathbb Q(u)\) below \(2^{164}\) by the four-point
mean square bound. But \(\pi\) has absolute norm 9
there and \(3^{104}>2^{164}\). Each order at either
place is therefore at most 51 for any nonzero array.
Each order for a fraction lies in [−51,51].

The difference between the two orders multiplies by
\(2^r\) over a global run, so at \(r\ge7\) its initial
value must be zero, as \(128>102\). Equal orders v
on a fraction imply that \(3^{|v|}\) divides every
coefficient of its numerator or denominator according
to sign. Thus \(|v|\le25\), since \(3^{26}>2^{40}\).
The same holds at the end. Necessarily
\[
             |2^r v+w|\le25,
             \qquad w\le25\quad\text{or}\quad w\ge 2^r-25.
\]
All these exceptional words are attainable globally on
scalar starts 1 or 1/3. This says nothing about their
occurrence in the actual trajectories.

H is odd. Its last bit and the first six plain squares
give the seven-bit word 64. Every lane has a nonzero
defect in this interval regardless of primality, initial
state or earlier assignments. The analogous last bit and
five squares admit six consecutive global transitions.
Start at \(1/\pi\), giving \(\bar\pi/\pi\) after the
one bit and \(\bar\pi^{32}/\pi^{32}\) after five more
squares. The two coefficients of \(\pi^{32}\) in the
quadratic basis are 28,545,857 and 22,783,264. All
intermediate coefficients fit. The denominator is a
unit modulo every N because it divides a power of three.
This is a sharp local exception to reducing the run
length further.

## Synchronized inventory

For M distinct lanes aligned at the mixed/plain junction,
let \(g_i\) be the size of layer i, \(0\le i\le7\).
Each bit is fixed. Assign each lane to one defective
transition. The capacity bound gives
\[
 M\le3\sum_{i=0}^6g_i g_{i+1}
 \le \tfrac34\left(\sum_i g_i\right)^2,\qquad
 M\le21\max_i g_i^2.
\]
The first bound multiplies the even and odd sums.
For the total union G across all layers also \(M\le6G^2\)
from the two possible bits, even without aligning starts.
The original nine-step junction with three mixed bits
and six plain zeroes had two variable bits and seven
fixed ones, giving the weaker peak bound with 33 in
place of 21. Its four words 64, 192, 320 and 448
each force a defect.

| Jobs | Union floor | Original peak floor | Seven-step peak floor | Seven-step sum floor |
| ---: | ---: | ---: | ---: | ---: |
| 1,562,424 | 511 | 218 | 273 | 1,444 |
| 1,578,221 | 513 | 219 | 275 | 1,451 |

One literal pair of 41-bit signed arrays takes 85,983,232
bytes. At most 199 fit in 16 GiB. Simultaneous residency
of a complete synchronized layer fails in this format.
Streaming, smaller batches, shared denominators, other
compression and recomputation change the memory model.


## Physical activity and simultaneous confidence

The protocol above fixed the sample size eight, cutoff
183,520,000 and one-sided .05 gate **before drawing**.
Python's OS-backed SystemRandom generated 32 raw indices
once by the following code before any inspection of these
exponents. No seed search was performed. The complete
ordered transcript is DRAWS in the [checker](gfn_discovery_batch_frontier.py).
Regeneration of the measurements uses those saved indices.

~~~python
from random import SystemRandom
g = SystemRandom()
print([g.randrange(2400*2400) for _ in range(32)])
~~~

Take quotient and remainder by 2,400 as zero-based
positions in the sorted axes. Accept only the least X
representing that product, the frozen ascending endpoint
or below, primitive odd support and survival at all 4,882
progression primes below \(2^{40}\). These criteria pick
exactly one pair per member of the [first 3.6 million](gfn_shift_four.md#supply-beyond-40-bits).
Stop after eight acceptances, with replacement throughout.
Under independent uniform raw indices, conditional on
the acceptance flags, accepted values are independent
uniform draws from those 3.6 million. Having enough
acceptances in 32 trials does not bias the values.

The direct marker uses \(C=H\mathbin{\rm xor}(H\gg1)\).
A nine-bit window starting at low position j has three
high bits that differ somewhere if bit j+6 of
\(C\mathbin{\rm or}(C\gg1)\) is set. Remove the six
low marker bits and all starts involving the leading one.
Every such nine-bit word lies in [64,447]. Its first
eight bits lie in [32,223], forcing a defect by the local
valuation bound. The map from starts to shorter starts
is injective. No change to the recorded activity counts
or gate is needed.

| Raw draw | D | Bits of W | Bits of H | Marked starts |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 53687255000 | 162 | 273836390 | 205374510 |
| 4 | 53428184173 | 201 | 298943633 | 224215950 |
| 5 | 54494413954 | 164 | 290794199 | 218099866 |
| 6 | 53900396710 | 165 | 290661553 | 217976316 |
| 8 | 54819309482 | 162 | 290866140 | 218145709 |
| 9 | 53550287464 | 171 | 273805465 | 205366632 |
| 10 | 54185980030 | 241 | 290725430 | 218035801 |
| 11 | 55929048955 | 237 | 299497218 | 224629641 |

All eight exact divisions passed and the exponents agreed
with direct modular powers after division at 1,000,000,007
and 1,000,000,009. The marker agreed with 16,384 short
odd integers by explicit scanning. No target modular
power or primality label was obtained.

If at most 2,475,561 of the 3,600,000 rows meet the gate,
the chance of all eight hits is at most
\((2475561/3600000)^8=0.049999890294\) rounded up.
The next integer fails the .05 test. Under the stated
sampling design the one-sided 95% lower confidence bound
is thus 2,475,562. At most 1,124,438 rows in the parent
population can fail on that event. **Every** subset of
size M therefore has at least \(R=M-1124438\) passing
rows on that same event. This is one population bound,
valid simultaneously even if the sublists are selected
after the sample, filtered further by any deeper screen
or considered together. It presumes the quotas can be
filled. This sampling risk belongs to a cost obstruction,
separate from the campaign discovery model.

## Staggered starts and cost

Select exactly R passing rows from any such list. Let
their starts be staggered arbitrarily, with each lane
using consecutive layers once started. At each time i
let \(g_i\) count the distinct entries used there by
these rows, and \(A_i\) their marked eight-step windows
starting there. The incidence argument now allows two
choices of bit per edge, giving
\[
  A_i\le6\sum_{j=i}^{i+7}g_jg_{j+1}
  \le\tfrac32\left(\sum_{j=i}^{i+8}g_j\right)^2 .
\]
As \(A_i\le R\), summing over i gives
\[
 \sum_i g_i\ \ge\ \frac{2\sum_i A_i}{9\sqrt{6R}}
 \ \ge\ \frac{2\cdot183520000}{9}\sqrt{R/6}.
\]
Each entry occurrence is charged in at most nine such
windows. This counts uses by layer even when a cached
entry persists. The original analysis used ten layers
and \(A_i\le M\), yielding 5,250,474,446 and
5,412,552,029 occurrences. The shorter windows and
restriction to the guaranteed core improve that count.

| Jobs | R | Occurrence floor | T4-years at transferred rate | One-year break-even ms | Single write years |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,562,424 | 437,986 | 11,018,573,576 | 2.262571745 | 2.864036781 | .093817790 |
| 1,578,221 | 453,783 | 11,215,518,926 | 2.303012823 | 2.813744082 | .095494683 |

The timing column borrows the [fast step price](gfn_branch_roaming.md#result)
for one layer-entry occurrence, granting all other costs
for free. This assumption has no independent hardware
validation. One dense write per occurrence at 320 GB/s
would cost considerably less. Caching can reduce writes.
The model prices completion of every power on the selected
lists. Early stopping, skipping arithmetic, arbitrary stalls
between lane steps, alternative exponent recodings and
implicit representations need separate analyses. A useful
next test is an explicit streaming construction that can
produce, route and check these entries below the break-even
rate while preserving the full proof.

Credit 0% elapsed saving and 1×. The [matched model](gfn_skip_weave.md#campaign-sensitivity)
retains 112,524.879600 / 113,642.206628 T4-years at
50.008836246% / 50.008867697% discovery and proof
probabilities. It includes screening, generation, transport,
recovery, retries, deterministic proof, independent replay
and audit. The measured 46-bit count is 3,129,803. Later
survival, density and delivery remain assumptions. This
study fits no ranking, training or inference model.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_batch_frontier.py --physical
~~~

Omit the flag to use the eight saved counts while checking
the accepted samples, controls and arithmetic. The full
physical pass cost 6.85 M4 CPU / 6.95 wall seconds, peak
558,104,576 bytes. A .24 CPU / .26 wall pilot tested the
small cases. The subsequent refinements used the recorded
counts, .30 CPU / .34 wall, peak 45,924,352 bytes. Total
7.39 CPU / 7.55 elapsed. The full test was run before adding
the replay assertions and valuation refinements. The small
checks covered 9,728 rational paths, 896 valuation words,
59,049 layer-size vectors and the two physical incidence
examples. The active-core counting refinement came from
separate review. Independent reruns of the full exponent
counts and validation of the transferred rate remain open.
No GPU or cloud usage.
