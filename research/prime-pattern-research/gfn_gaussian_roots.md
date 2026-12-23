# Charging explicit tables for shortened Gaussian powers

## Protocol before sampling · December 21, 2026

The [split-only gate bound](gfn_gaussian_parity.md#prices-and-boundaries)
permits the old time budgets after dropping twelve or
more squarings if every dyadic character test comes
free. Test a two-table join with a single common cut
b across all positions and all paid keys. An explicit
record carries one axis identity and one multiplier
at a given q. Each pair can represent one oriented
product and one target. Allow the full root set to be
split between tables and shared across many products.
Require every active label's full root set to be
covered. Charge one write and one read to device
memory of 12 bytes per record at a nominal 320 GB/s.
Test 11 bytes and 8 bytes separately and find the
largest affordable size. Give preparation, indices
and all extra traffic away.

* Keep the same 36-bit split history, 290,326 free
  labels, common J and parity model. Count active
  split-led labels Z at every q after the complete
  dyadic gate. For n charged labels bound the mean
  of \(\sqrt{Z/n}\) from two moments with a joint
  cap for at most 10,202 same or conjugate leading
  rows per label. Check the bound for all subsets
  in a small complete cyclic model. Use Hoeffding
  with absolute error 1/32,000 and a union over
  \(2^{9676776}\) possible selected subsets. Use
  the same prime count lower bound. Check the root
  pair count on small explicit tables.
* Take 524,288 independent proposals with replacement
  in the late k range from Python 3.12 Random(20261221611).
  Confirm all passing primes with FLINT. Estimate
  the total deterministic weight of the prime positions,
  treating composites as zero. Bound the normalized
  population mean from below by a one-sided bounded
  KL test at log risk −14, with directed arithmetic.
  Compute the same weights from the dyadic histogram
  and an independent scalar formula. No common-list
  or parameter selection using these proposals.
* For every integer b from 0 through 22 take the
  maximum of the proportional nonlinear price and
  explicit table traffic, allowing perfect overlap.
  Add the old non-screen and optimistic initial job
  floors including retry, proof and independent replay.
  Reject the respective budgets only when the minimum
  total over b exceeds the matched 50% reference.
  No extrapolation to streaming or compressed joins.

## Refinement fixed before sampling

Also test the prime-researcher's sharper bound
\(E Z^2\le n(n+g+276)/g^2\) for dyadic g. Use
the previous parity-class limits at divisors 2, 4
and 8 to bound the excess from distinct labels with
the same leader by 146 per label. A conjugate leader
pair has image index at most two, with index two only
when the cofactor norm kernels agree, costing at most
131 more. Keep the first bound as a control. Allocate
log risk −14 to each calculation and reuse the same
proposals. Check the conjugate difference law separately.

## Sign-fold sensitivity before replay

The full explicit 11- and 12-byte comparisons crossed
both prices. The [earlier sign fold](gfn_gaussian_conjugate.md#folding-the-two-target-signs)
can represent a pair of opposite roots with a single
comparison. Test it on full cyclic examples including
b=0 and all inverse keys. Reprice allowing the fold
at no cost, dividing the required target count by
two for positive b. Find the new per-record limits
and check widths 12, 13 and 14 bytes. Use the saved
histogram, without a new set of proposals. Keep the
original result restricted to explicit ordered pairs.

## From powered keys to two tables

Write \(d=2^b\) and \(e=m/d\). Then \(z^m=-j\)
requires \(z^e\) in a coset of d roots. Every such
target has the same character tests of orders dividing
u, since they factor through \(z^m\). For Z active
labels at q, full explicit coverage requires at least
dZ ordered record pairs. This holds with any sharing
or decomposition that assigns each represented pair
to a single product and target. If the two tables
have l and r entries,
\[
 l+r\ge2\sqrt{lr}\ge2\sqrt{dZ}.
\]
The [small controls](gfn_gaussian_roots.py) split the
target exponents as a sum of low and high bits. They
checked 2,916 rectangular uses with 86 tight cases.
The assumption concerns explicit matching. Reusing
a record pair for several roots changes this bound.

## Counting labels with a passing dyadic tag

Fix n charged labels in a J-list. After granting the
[free rows](gfn_gaussian_parity.md#survival-with-dependent-orientations)
we have \(n\ge n_0=1280056\). Use
\(g=4\cdot 2^{v_2(k)}\), the full dyadic part of u.
Each label's tag matches with probability \(1/g\)
under the parity model. Two different leading rational
primes give joint probability \(1/g^2\). Condition on
all generators except the larger leader pair, which
is absent from the smaller row. For a common rational
leader, the joint probability is at most \(1/g\);
there are at most two groups of 5,101 labels each.
Thus \(EZ=n/g\) and \(EZ^2\le n(n+10202g)/g^2\).

A sharper bound uses the [parity difference
index](gfn_gaussian_parity.md#a-model-with-the-correct-norm-parities).
For a fixed label, distinct labels at the same leader
contribute total excess above one in the indices
of at most
\[
 (131-1)+2(7-1)+4(2-1)=146 .
\]
These are the only possible nontrivial dyadic
divisors 2, 4 and 8. For the conjugate leader the
differences at that split pair are 1 and −1, so
the index divides two. Index two requires the same
odd squarefree kernel of the cofactor norm. That
allows at most 131 more excess units. Including
\(g-1\) for the diagonal gives
\[
 EZ^2\le n(n+g+276)/g^2 .
\]
The small cyclic replay checked 56 conjugate laws
and all 762 nonempty subsets for six test panels.

Hölder gives \(EZ\le(E\sqrt Z)^{2/3}(EZ^2)^{1/3}\).
Consequently, for either \(K=10202g\) or \(K=g+276\),
\[
 E\sqrt{Z/n}\ge f(g)=1/\sqrt{g(1+K/n_0)} .
\]
The left variable lies in the unit interval. The log
risk for a downward mean deviation of \(1/32000\)
over the prime positions is at most
\(9676776\log2-2Q/32000^2<-1851029\) after the
union over all prospective lists. This is the same
event for both moment bounds. It protects the choice
of list after observing all tags and strikes.

## Weighted prime count

Take \(Y=2 f(g)\) for a prime proposal and zero for
a composite. Since \(g\ge4\), this lies in [0,1].
For independent draws the usual Bernoulli KL upper
tail applies by convexity of the exponential on this
interval. Round each summand down at \(10^{-12}\)
with integer square roots. Check the adjacent
population lower endpoints on this same grid by
160-bit interval arithmetic. The 524,288 proposals
gave 18,484 prime occurrences. The little-endian
unsigned 64-bit SHA-256 of accepted k in draw order was

~~~text
a418dde6263100ea3cbdc9f10a310963414155a9d4e4fdc2afd304a0fb7b3f19
~~~

| K | Observed Y | Lower mean | Record lower bound at b=0 |
| --- | ---: | ---: | ---: |
| \(10202g\) | .026490881955 | .025334116345 | \(2.06028481\cdot10^{19}\) |
| \(g+276\) | .027268957227 | .026095530992 | \(2.12235963\cdot10^{19}\) |

Writing P for the number of possible k, the record
bound at b=0 is \(2\sqrt{n_0}P(EY/2-1/32000)\).
This pessimistically charges the deviation even to
composite proposals, since \(Q\le P\). Multiply by
\(\sqrt d\) at other cuts. The two added KL debits
total \(2e^{-14}<.000001664\). Together with the
[previous allowances](gfn_gaussian_parity.md#common-inventory-across-all-positions)
and the .49 common deviation event this stays below
the .50 inventory gate.

## Off-chip prices and the sign control

At width w charge \(2w\) bytes per record. Divide by
\(320\cdot10^9\) bytes per second and 31,557,600
seconds per year for a nominal [T4 bandwidth
comparison](gfn_boundary.md). This applies to tables
written to and read from off-chip memory. Storage in
a cache, streaming, sharing the two tables or a smaller
key encoding can change the price. For each b take
the larger of this price and the [proportional
gate charge](gfn_gaussian_pivots.md#inverse-price-test)
at \(3176.120340\max(0,16.707-b)\) products, allowing
complete overlap. The fixed and initial terms total
109,744.777319 / 123,573.668554 T4-years including
retry, proof and independent verification. The screen
therefore has 2,608.845598 / 2,334.307361 T4-years.

For b at most 11 the gate price is at least
2,673.450247 T4-years. At b=12 the refined explicit
traffic alone costs 3,228.168888 / 2,959.154814 /
2,152.112592 for 12 / 11 / 8 bytes, and increases
thereafter. The largest possible affordable widths
are 9.697803 / 8.677269 bytes. The original loose
moment gives 9.989991 / 8.938708. For explicit
11- and 12-byte records the best lower price occurs
at b=11, **112,418.228 / 126,247.119 T4-years**.
That loses .057501% / .269358% (.999425× / .997314×).
The 8-byte case stays open.

With \(C(x)=\min(x\bmod q,(-x)\bmod q)\), one
comparison against \(C(r/y^e)\) covers a pair
\(r,-r\). At b positive both are targets and there
are \(d/2\) distinct folded keys. At b=0 the second
sign can require confirmation, so retain one key.
The test checked 446,464 comparisons over all nonzero
input pairs at three small primes. Use
\(\max(1,d/2)\) in the record bound. Granting this
fold for free raises the two width ceilings to
**13.714765 / 12.271511 bytes**.

| Folded width | Minimum lower price, T4-years | Earlier / slower price excluded |
| ---: | ---: | --- |
| 12 | 112,027.437 / 125,856.329 | Neither |
| 13 | 112,217.659 / 126,046.550 | Slower |
| 14 | 112,407.881 / 126,236.772 | Both |

The 12-byte lower price is only .290320% / .041020%
below the reference. This bounds possible savings
within the model. Actual gains would require a join
that realizes the sharing, handles indices and tag
setup, and preserves supply and prime density. The
explicit-table result alone cannot rule out the known
sign fold or a different assignment of b at each q.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_gaussian_roots.py
~~~

The main replay took 2.43 M4 CPU / 2.81 wall seconds.
The additional sign checks and prices reused the
saved histogram at .54 CPU / .71 wall seconds.
Peak RSS 53,903,360 bytes. A prime-researcher reviewed
the interpolation, pair counts, selection debit and
limits of the traffic model. No hardware benchmark
or target prime tests were performed.
