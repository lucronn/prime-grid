# One paid candidate after sequential one-sided tests

## Protocol · December 21, 2026

The [exposure limit](finite_prime_exposure.md#decision-and-checks)
concerns observations local to progression primes. Consider
a different oracle. It returns a parity over an arbitrary
subset of a candidate's later rejection indicators. Can
aggregation in this form plausibly deliver enough evidence
before paying for a single proof? Compare the cost with
the 11-job [annual sensitivity](gfn_late_window.md#one-independently-verified-winner).
Use the older family with its 3,271,642 **measured**
44-bit survivors and the existing proof and replay prices.
Keep all other annual reserves, and debit the implementation
risk separately from a tag failure. This is a performance
requirement for a missing operation.

* Assume each fresh binary trial always passes a prime and
  conditionally passes a composite with probability at most
  one half. Stop at the first failing bit on a row. Stop
  the entire ranking at the first row passing 32 consecutive
  trials. Fund only that row and its independent replay.
  Cap calls at twice the input count plus 20,000 and 32.
  Require a uniform tail bound, even for a fixed list of
  candidates in adversarial order. Compare a fixed 32-bit
  evaluation and the sequential rule at identical recall
  and false acceptance allowances. Show a worst-case
  converse in the fair binary model.
* Require a net probability above .50 at the higher height
  and .99 density under the existing calibration, with
  one primary at both annual prices. Require more than 3 s
  per sequential trial including its data acquisition.
  Derive the needed collision probability and tolerable
  prime loss. Check recurrences by exact small enumeration
  and compare with an independent estimate.
* Construct a compact distribution of parity masks for any
  nonempty residual rejection set within the physical
  size bounds. Allow a small explicitly priced increase in
  collision probability. Avoid a table with one random bit
  per prime. Evaluate the actual parity on small generalized
  Fermat numbers by ordinary modular screens and compare
  operation counts to screening in the same order with
  early exit. Predict that the literal implementation loses.
  Check all labels independently by deterministic primality
  tests. Include at least one nonempty rejection set with
  an even number of strikes. No oracle timing credit for
  a reduced instance. The next research decision depends
  on whether a cheap way to evaluate the aggregate emerges.

## Choices before the small parity run

Use even \(4\le B\le96\), \(N=B^4+1\). Remove strikes
through 32 and run the two comparisons on the survivors.
For every prime \(q=1+8k\) above 32 through the square
root, check the direct modular power. The ordinary screen
stops on the first strike. For the parity, recompute that
same test at every q for each requested bit and use the
mask only for its positive terms. Also count checks if
the full set were computed once and reused. Check labels
by FLINT. Freeze Python Random(20261221191) for the
synthetic bits, with independent mathematical randomness
assumed for the bound. Classify the run as a correctness
and cost control, with the physical scale handled by a
separate argument.

Use a binary field of degree 127 with modulus
\(Z^{127}+Z+1\), verified irreducible by FLINT. For each
probe evaluate the binary polynomial of each struck q
at a common random field element x. Translate by a
second independent element y and take the reciprocal,
using zero at zero. Sum over strikes. Use the parity
of its dot product with an independent random binary
vector. In characteristic two that is the parity of
the masked strikes. Check the collision proof by exact
small-field enumeration with collisions, poles, distinct
supports and repeated evaluations, comparing to a
literal mask per position. Check the physical probability
and call limit with the perturbation to the ideal half.

## A finite mask for each trial

Use the [shift-four inventory](gfn_progression_holdout.md#holdout-results)
of \(N=(16D)^{2^{23}}+1\) through 44 bits. For a prime
q dividing N the order of \(16D\) is \(2^{24}\).
Thus \(q=1+2^{24}k\). Define the latent rejection set
as **distinct** such prime positions through \(\sqrt N\)
above the known screen. A prime has an empty set, and any
composite in the inventory has a nonempty one. Their product
divides N, so at height \(H=333192839\) the cardinality
is at most \(s=\lfloor H/44\rfloor=7572564\).
The method below operates on this mathematical indicator
vector. Acquiring the vector is the unresolved cost.

Write \(P_q(X)\) for the polynomial with the binary digits
of q as coefficients. Its degree is at most
\(d=\lfloor H/2\rfloor\). Choose \(x,y\) uniformly and
independently in the field F of size \(2^{127}\).
Map q to \(P_q(x)\). Distinct q collide with probability
at most \(d/|F|\) per pair by the polynomial root bound.
For a set of t distinct images a use
\[
             Z=\sum_a \frac{1}{y+a}
\]
in F, with any pole assigned zero for its term. In the
absence of collisions, the numerator after clearing
denominators has degree at most \(t-1\) and is nonzero
at every pole, since exactly one product survives there.
Charge all t poles as bad too. For every fixed nonempty
rejection set the probability of \(Z=0\) is at most
\[
 \epsilon=\frac{{s\choose2}d+2s-1}{2^{127}}
 <2.807451\cdot10^{-17}.
\]
XOR the individual mask bits given by the dot product
of each term with a fresh uniform 127-bit direction.
It equals the dot product on Z by linearity. Empty sets
always return zero. On every nonempty set the chance
of zero is at most \(r=(1+\epsilon)/2\). This uses
381 random bits per trial. Only the random mask choices
need to be independent across trials. For a fixed
candidate list the proof uses no random residue model.

## The price of stopping on the first rejection

At the first one, skip that row. Call the first row
with 32 zeros the tag. Stop without a paid job if the
list ends first or the probe cap is reached. Given any
fixed list the probability of tagging a composite is
at most \(M r^{32}\), where \(M=3271642\).
Until a tag or the end, the composites consume at most
the waiting time for M failures with conditional failure
probability at least \(1-r\). Couple to independent coins
by a fresh uniform number at each call. Add 32 calls
for the first prime. For \(A=2M+20000\) the chance of
exceeding \(A+32=6563316\) calls is bounded by
\[
 \Pr(\mathrm{Bin}(A,1-r)<M)
 \le \exp(-2(A(1-r)-M)^2/A)<5.834\cdot10^{-14}.
\]
Both estimates hold with an adversarial order fixed
before drawing each fresh mask. Evaluating 32 bits on
all rows would take 104,692,544 calls. The new cap uses
**93.730866% fewer** up to rounding, or 15.951166×
fewer calls. This is a reduction in hypothetical query
count. It assigns no savings to the real campaign.

There is also a worst-case converse in the ideal fair
oracle. Only observable binary outcomes and independent
coins may guide the policy. Suppose any list containing
exactly one prime must return that row with probability
at least \(1-\delta\), with at most one row returned.
On an all-composite list, every queried bit is an
independent fair coin. For row i, the event that i
never exhibited a one and was not returned has probability
at most \(\delta\). Indeed every such history is at
least as likely on replacing i by a prime, since all
its observed bits at i were zero. Sum over i. The
expected number of distinct rows exhibiting a one is
at least \(M(1-\delta)-1\). Each paid bit on the
all-composite list has conditional mean one half, so
expected calls are at least \(2[M(1-\delta)-1]\).
This applies to bounded adaptive procedures, including
ones that interleave rows. It does not cover richer
outputs or a policy designed for a favorable order.

## Annual sensitivity for one deterministic proof

Use the [annual fee schedule](gfn_late_window.md#one-independently-verified-winner)
for the same family, with one primary, one windowed
independent replay and a stop on dispute or quarantine.
Setup and the shallow census use 10,800 seconds. The
independent replay uses 2,911,279.907665 seconds.
For 318 protected intervals the padded retry calculation
needs eight retries. Its tail is .000240664 versus
.001098872 at seven. The separate overload and eight
consecutive incident bound is below .000013094.
Use the earlier loss allowance .0040042001 and gross
target .504091771761. These are conditional on a
working implementation with the stipulated incident,
proof and witness behavior. Include all acquisition,
preprocessing beyond setup, mask generation and
aggregation in the remaining annual seconds.

| Paired rates | Primary s | One retry s | Subtotal s | Fixed bits s/call | Sequential s/call |
| --- | ---: | ---: | ---: | ---: | ---: |
| Historical | 2,196,360.018 | 11,911.064 | 5,213,728.437 | .251630828 | 4.013805150 |
| Slower | 2,466,600.223 | 12,794.908 | 5,491,039.394 | .248982015 | 3.971553496 |

The [modeled inventory](gfn_late_window.md#paying-for-scarce-tags)
has occupancy .536751917818 nominal and .533173507761
at .99 density. These use the high height and the
44-bit prime prior. Deduct .000761738513 for false
tags, the cap tail and the annual loss allowance. Net
success is at least **.531985979205** or **.528407569148**
under those assumptions and the oracle budget. The actual
existence of a prime among these inputs is unknown.
Beyond the occupancy assumption the tag guarantee needs
no independence between prime labels.

With perfect recall the gross test permits per-composite
false acceptance probabilities up to \(9.98279948\cdot
10^{-9}\) nominal and \(8.88903370\cdot10^{-9}\) stressed
by this union bound. At 27 consecutive zeros both
conditions hold. At 26 the bound fails. Keeping 32
and allowing each bit to drop the first true prime
with conditional probability at most a, multiply its
occupancy by \((1-a)^{32}\) before deductions. The
passing limits are .00191278 and .00170412. This
sensitivity only needs the calls through the first
prime. Any path losing that prime is charged as a failure.

## Literal evaluator and next question

On the frozen reduced inputs, 37 bases survived 32,
of which 16 were prime and 21 composite. FLINT confirmed
every verdict. One composite had a nonempty even number
of strikes. For diagnostics continue through the whole
panel even after a tag. The 547 parity calls returned
all 16 primes and no composite after 32 bits. This
measures literal use of the rejection vector. Ordinary
early exit took **2,224 modular checks** against 3,782
for collecting all strikes once or **52,487** for
repeating the scan. Even reusing the vector requires
knowing which rows are already rejected. At full size
scanning k up to the square root would traverse on the
order of \(2^{166000000}\) progression positions or more.

The [reproduction](gfn_single_tag.py) checks 122,880
small-field masks including 82 colliding point cases and
1,102 pole cases. Sixteen all-composite panels covered
74,954 leaf assignments. A preliminary run hit a zero
denominator because the FLINT field object had a truth
value at zero. Explicit field zero tests corrected both
the reciprocal and the checks. The corrected run took
.86 M4 CPU / .91 wall seconds, peak 74,399,744 bytes.
Including the preliminary run and the .08 CPU / .12 wall
field check gives 1.61 CPU / 1.81 wall. An independent
annual calculation checked both prices, the retry
boundary and tag risks in .12 CPU / .33 wall, peak
17,022,976 bytes including alternative inventories.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_single_tag.py
~~~

Can the parity be computed as a sum of products of
functions of the low and high index bits? Test the
coefficient mask itself first, allowing all progression
positions before imposing primality of q. A large
binary rank would obstruct explicit separated formulas
on that domain. Compare with a mask built from one
product, permitting more probes if necessary. A cheap
coefficient alone cannot pay for the hidden strikes.
