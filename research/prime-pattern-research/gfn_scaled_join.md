# Inversion-free screening of the two new GFN lists

## Protocol · December 21, 2026

The [shift-44](gfn_rectangle.md) and [shift-48](gfn_clipped.md)
projections require large joins through 77 and 76
bits. The existing [T4 screen](gfn_screen.md)
covers two direct bases through 72 bits. Test
a three-limb host extension on tiny controls.
At each \(q=1+2^{23}k\) put \(X_i=(2^s x_i)^L\),
\(Y_j=y_j^L\) and \(P=\prod_jY_j\). Compare
\(X_iP\) to the negative product omitting j.
This removes the need for an inverse in each
work group. Prove when the converse holds and
check all resulting matches directly, especially
for composite q.

* Use radix \(2^{29}\), three limbs and Montgomery
  scale \(2^{87}\). Require exact agreement with
  integer products, powers and complementary keys
  for both shifts. Cover bit lengths 73 through
  82, four positions at both endpoints and 32
  interior positions per band using Random(20261221459).
  Include zero, one, minus one, boundary limbs,
  large redundant inputs and random operands.
  Include composite moduli without assuming
  prime-only identities.
* For each band use the largest prime progression
  modulus under its ceiling. Plant at least two
  equal-power left entries and two equal-power
  right entries in distinct slots for both shifts.
  Also plant an unrelated negative. Require every
  true match and all repeated pairs to agree with
  direct integer products, with zero false matches
  after confirmation. For at least one composite
  force a nonunit and a false provisional hit.
  Record the operational path to avoid a quadratic
  blow-up on nonunits. Never exclude a candidate
  on a provisional match.
* Compare every key on one complete list per
  family at the selected 76 or 77-bit prime to
  independent exact powers and batch products.
  Collect only host correctness and operation
  counts. No large screen, device trial, target
  prime label, latency transfer or revised odds.
  Derive the work and storage needed per modulus
  and the next test to estimate actual cost.

## Exact identity and failure controls

For \(P_{-j}=\prod_{h\ne j}Y_h\), the difference
between the two keys is
\[
 X_iP+P_{-j}=P_{-j}(X_iY_j+1)\pmod q.
\]
A true hit therefore always matches, even for
composite q. A unit \(P_{-j}\) gives equivalence.
Use every index at each key and confirm each
provisional pair by the original direct power.
Apply the strip bounds, cohort membership and
deduplication before assigning any first strike.

A zero total can create many false matches.
At \(q=75557863725914331807745\), right inputs
\(q/5,5,1\) make the complement of the last
entry zero. Two left inputs giving X = 1 both
match it falsely at each shift. Even testing
that P is nonzero is insufficient. Take
\(p=167772161,\ c=2^{49}+1,\ q=pc\), right
entries 1 and c and \(x=3^{20}2^{-s}\bmod p\).
Since \(20L=(p-1)/2\), X is minus one modulo p,
and the factor c in P makes the first pair
match modulo q. The actual power cannot give
minus one modulo 3, which divides q. This gave
one false match per shift at a nonzero P.
The agent independently reproduced both aliases.

On the physical lists a nonunit P implies a
prime divisor of q divides some y. It is at
most 104,803, smaller than \(2L+1\), the
minimum possible prime divisor of any N here.
Thus **the whole position can be skipped** if
noninvertibility is detected on these inputs.
For a bounded implementation, check for this
before emitting a long collision list or on a
flagged overflow. For unit P replay any overflow
with all indices. No candidate may be discarded
on a key match alone.

## Three-limb host verification

The [C++ implementation](gfn_scaled_join.cpp)
uses \(W=2^{29},R=W^3\). Since q is one modulo
\(2^{23}\), \((q-1)^2=0\bmod W\), so the
additive reduction multiplier is \(q-2\bmod W\).
The three inner columns each add at most two
29-bit products and bounded carries, below
\(2^{60}\). With operands below 2q and
\(q<R/32\), the raw reduction is below
\(q+4q^2/R<9q/8\). One subtraction canonicalizes
both sides for comparison. Encode a seed with
a product by \(R^2\) or \(2^sR^2\) modulo q.
Compute these constants with staged shifts of
at most 44 bits and exact reductions, so no
temporary exceeds 128 bits.

The [driver](gfn_scaled_join.py) checked 46,400
products at 400 edge and interior positions.
All 8,000 ordinary axis powers and keys agreed
with Python integers. Among 800 shift-position
cases, 369 had at least one nonunit y. At the
largest eligible prime of each band, a quadratic
nonresidue a gives \(z=a^k\) with \(z^L=-1\).
The two signs of \(z2^{-s}\) against both signs
of one produced all 80 planted hits, and every
negative stayed negative. The nonunit examples
above created six provisional aliases, all
rejected before an exclusion could be recorded.

| Bits | Shift | k | a | x count | y count | Physical matches | Modular products |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 76 | 48 | 9,007,199,254,740,926 | 3 | 3,700 | 2,926 | 0 | 164,871 |
| 77 | 44 | 18,014,398,509,481,971 | 13 | 2,766 | 2,766 | 0 | 138,295 |

At these two prime positions a second inverse-key
join agreed on the full lists. Independent FLINT
and native powers reproduced the moduli and
positive controls. Two full lists at one position
each give no estimate of deep supply.

## Work and storage

For m left and n right inputs, conversions and
22 squares cost \(23(m+n)\) modular products.
A forward prefix takes \(n-1\), reverse suffix
and interior complements take \(2(n-2)\), and
the left scaling takes m. A balanced product
tree can achieve the same \(3n-5\) complement
count at depth at most \(2\lceil\log_2 n\rceil-1\)
by passing each root child its sibling. Relative
to ordinary batch inversion at \(3(n-1)\)
products and one inverse, the new path exchanges
one inverse for \(m-2\) products. It must earn
that extra work through parallel scheduling or
lower synchronization cost. Initialization,
grouping, probing, validation and transfers also
require time.

The reference stores m left, n right and n
prefix triples of 12 bytes. Even with streamed
left inputs the two right arrays alone use
70,224 or 66,384 bytes before a lookup table.
A GPU design needs a different layout. The next
test is a bounded group product scan and compact
index buckets with direct confirmation, including
a short chain fallback. Compare with verified
batch inversion on the same moduli. In particular
for prime q every Y satisfies \(Y^{2k}=1\),
so \(P^{2k-1}\) is an inverse that can be checked
by a single multiplication. A failed identity
with physical inputs proves q composite. Design
the complete prime-position coverage before
skipping such composite q.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_scaled_join.py
~~~

Two runs including the nonzero alias control
used 1.72 CPU and 1.89 wall seconds on one
low-priority M4 thread, peak RSS 100,532,224
bytes. The separate control calculation took
.07 CPU seconds. Retain 123,831.96 T4-years
at shift 48 with 1% primary premium and four
screening units and 124,636.58 at shift 44
with 2% and four units. Device throughput and
deep survival remain unmeasured. No accelerator
work or new target prime label.
