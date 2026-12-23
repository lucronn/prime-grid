# How much guidance does a masked diffusion sampler need?

## Protocol fixed before testing

Use the [quadratic progression](proth_diffusion_fareypool.md) with
\(s=3073+6i\) and \(n=1+58(2^u s)^2\). Sieve by primes through
\(2^{17}\) on each 4,096-label block.

| Role | Exponents \(u\), inclusive | First label |
|---|---|---:|
| Training | 32–47 | 0 |
| First test | 184–199 | \(2^{24}+2^{20}+2^{17}\) |
| Replication | 240–255 | \(2^{25}+2^{21}+2^{18}\) |
| Reserve | 272–287 | \(2^{23}+2^{20}+2^{16}\) |

Train the [pairwise masked diffusion model](proth_diffusion_generate.md)
on the 12 variable bits with exponent input \(m=2u+1\), periods
5, 7, 11 and 13, and the same smoothing constant 32. Learn from
the training primes among survivors. Fit a second model to the
planted event that bits 3 and 7 agree, counting from zero.

Start with every variable bit masked. For each of twelve proposals,
use a fresh uniform random order for revealing bits. At each split
count still-available completions on each branch. **Multiply the
preferred branch count by eight**, using the sign of the learned
conditional log odds correction. Leave both counts alone on a tie.
Draw in proportion to the resulting weights. Remove the completed
proposal and repeat. There is no ranking or rejection after sampling.
The unmodified counts give uniform sampling without replacement.

Use independent NumPy PCG64 streams from seed 2026121726. Freeze
and hash both sets of proposals and controls before computing
either set's prime outcomes. Compare the count of primes tested
with the exact random distribution conditional on prime totals per
exponent. Advance only if lift is at least 1.5, the upper tail
including ties is at most 0.01 and the lower 95% exponent bootstrap
endpoint exceeds one on **both** sets. Use 20,000 resamples. Also
report recall, a random permutation and the same permutation
filtered by a sieve through \(2^{18}\), at twelve tests each.
Check every selected outcome independently by FLINT primality.
[Replay](proth_diffusion_fareyguide.py)

## Held-out proposals

**The model selected 20 primes against 13.00 expected in the first
test and 11 against 10.15 in replication.** The first upper tail
exceeded the 0.01 threshold. Replication missed all three criteria.
The [average over bit orders](proth_diffusion_fareyorders.md)
examines the first proposal on further exponents.

| Test | Bits | Primes / survivors | Hits / draws | Uniform mean (95% range) | Recall | Lift (95% bootstrap) | Upper tail |
|---|---|---:|---:|---:|---:|---:|---:|
| First | 428–458 | 1,311 / 19,363 | 20 / 192 | 13.003 (7–20) | 1.526% | 1.538 (1.014–2.106) | 0.03642 |
| Replication | 542–572 | 1,009 / 19,097 | 11 / 192 | 10.149 (5–17) | 1.090% | 1.084 (0.592–1.603) | 0.43617 |

The random permutations gave 10 and 10 hits. The deeper sieve
left 18,276 and 18,003 labels with all primes retained. Taking
twelve per exponent gave 11 and 10 hits, compared with 13.78 and
10.77 in expectation after that sieve. On the planted task the
generator found 147 and 140 matches against 95.35 and 95.56
expected. The training set contained 5,434 primes among 19,138
survivors. The null calculation convolves one hypergeometric law
per exponent. The bootstrap measures variation between exponents.

All held-out labels use the base-three Proth criterion. FLINT
independently checked the 1,152 actual, shuffled and deeper
selections. A second implementation used an Eratosthenes sieve
and exact products of integer count ratios to determine the sign
at every generated prefix. It reproduced both selection digests,
training and planted counts and all 384 prime selections with
FLINT primality checks.

## What eightfold guidance can accomplish with perfect information

The [updated real pool](proth_diffusion_fareybelt.md) contains
\(N=16\,670\,209\) unresolved labels. Consider a more powerful
version of the sampler that knows the locations of every winner
and can relabel the entire pool at every attempt. It can choose
any binary partition at each node of a tree with at most 26
reveals and one eligible candidate per occupied leaf. Starting
from the child population counts it may tilt the odds by a
factor in \([1/g,g]\). It must test the leaf reached, deleting
each loser before the next of twelve attempts. This model includes
fixed and random orders of revealing the 26 bits within this odds limit.
Sorting the proposal masses or rejecting a completed word using
a further classifier would require a different analysis.

Assume the number of primes has the binomial distribution with
\(N\) trials and probability \(1.78825/N\). Keep one independent
repeat and the same time allowance as in the updated pool.
Grant free information and all partition costs. Even then the
threshold for 50% discovery probability is **above 7.75 and
at most 7.8** for the odds multiplier. The table gives success
percentages rounded outward. [Certified bounds and construction](proth_diffusion_fareyodds.py)

| \(g\) | Explicit policy with knowledge of winners | Upper bound for every such policy |
|---:|---:|---:|
| 7.75 | 49.744% | 49.944% |
| 7.8 | 50.257% | 50.456% |
| 8 | 52.253% | 52.449% |

At \(g=8\), changing the assumed mean from 1.78825 to 1.5
gives 47.680–47.838% and 2.2 gives 57.512–57.763%. The
arithmetic bounds below for any given count are independent
of these distribution choices. The difficulty for a learned
sampler is choosing the right branch without knowing the answer.

### Upper bound

Take \(1/g<\theta<1\), \(r=(1-\theta)/((g-1)\theta)\) and
\(D=g\theta r^{1-\theta}\). Then
\[
 D=\max_{0\le t\le1}\frac{g t^{1-\theta}}{1+(g-1)t}\ge1.
\]
For \(h\) winners, define \(C_0=0,\ C_1=1\) and, for \(h\ge2\),
\[
 C_h=\max_{1\le a<h}\ \max_{0\le t\le1}
 \frac{g C_a t^{1-\theta}+C_{h-a}(1-t)^{1-\theta}}
      {D(1+(g-1)t)}.
\]
With \(n\) labels and \(k\) reveals left, one proposal has
success probability at most \(C_h D^k n^{-\theta}\). At a
leaf this holds with equality. In the induction a split with
fraction \(t\) of labels on the favored side may put \(a\)
winners there. For fixed child probabilities the optimum uses
one extreme odds tilt. Either orientation is allowed. Inserting
the two child bounds gives exactly the displayed recurrence
if both contain winners. If only one has winners the definition
of \(D\) suffices. A forced step also satisfies the bound.
Randomized choices are mixtures of these cases.

The numerator is concave in \(t\). Take a tangent line anywhere
inside the interval and divide it by the positive affine
denominator. Its maximum lies at an endpoint. The replay uses
floating-point bisection only to choose the contact and bounds
both endpoints with 160-bit ball arithmetic. For each \(h\)
it chooses a separate \(\theta\) near
\(1/(1+(g-1)(N-11)^{-1/26})\). The shifts in thousandths for
\(h=1,\ldots,10\) are \(0,4,8,12,14,16,18,20,22,24\) downward.
It multiplies conditional miss bounds for \(n=N,\ldots,N-11\).

### An attainable policy

For one winner, give its child the nearest integer to
\(n^{1-1/k}\) labels. For \(2\le h\le10\), put \(h-1\) winners
in the favored child, one in the other, and choose its size
nearest to 12%, 18%, 22%, 25%, 28%, 30%, 32%, 34% or 36%
of \(n\) respectively. Clamp to keep each child nonempty,
large enough for its winners and within its \(2^{k-1}\) slots.
At every split multiply the favored child's count by \(g\).
The program verifies the sizes in every reached subproblem
and computes the success probability by recursion. The sampler
can reassign all labels after a miss, so the product of the
twelve resulting miss probabilities is attainable.

The binomial probability above ten winners is below 0.000003
at the central mean. Assign it failure for the construction and
success for the upper bound. The program checks 526 small upper
bounds against exact rational optimization. An independent
calculation reproduced the attainable probabilities, and adding
exact optimization over the last seven reveals tightened the
three numerical ceilings to about 49.893%, 50.406% and 52.399%.
Only the wider table above uses certified interval bounds.

## Reproduction

The following SHA-256 digests cover the original protocol,
script, first choices and replication choices respectively.
Each selection digest concatenates the eligible, proposed,
shuffled, deeper and planted lists in exponent order. Each
list is prefixed by its exponent and length, with all words
little-endian unsigned 32-bit integers.

~~~text
ad09a57ecc57c6d457b745af6be02f3f90b8045f0cadcf2a4b2b08962e4b200c
ec8362494a8226f16e10ee37f77071b13cc92e1706cfdaaa35dceba072576d6a
258847a6ece45df667a9763214158b4b5d21f677cf6ce52a3ce1a879065483b6
57eade59fee7c5bab632f9ab68810cbb247c250259214c69c1c5808b836ca358
~~~

The one-thread low-priority M4 run took 1.9934 internal CPU
seconds, 2.45 elapsed and 97,484,800 peak resident bytes.
Training cost 0.1574 CPU seconds. Sieve and shuffle cost 0.2119,
proposals 0.0219 and the deeper comparison 0.1402. The independent
rebuild used 0.7788 CPU seconds, 1.15 elapsed and 56,721,408 peak
bytes. The arithmetic bounds used 0.0938 CPU seconds, 0.21 elapsed
and 27,770,880 peak bytes. Pilots and independent numerical
optimization were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareyguide.py
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyodds.py
~~~
