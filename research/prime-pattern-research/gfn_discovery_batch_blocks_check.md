# Independent checks on sampled exponent blocks

## Scope and comparison

The [block protocol](gfn_discovery_batch_blocks.md) fixes
the first fourteen accepted draws and the binary threshold.
Reconstruct all accepted indices independently from the raw
numbers. Before the parent began its physical extraction,
reconstruct the **first two** accepted blocks by a different
calculation. Require matching indices, products, block
numbers, mark counts, numbers of distinct 25-bit words and
hashes. Check both sides of the one-sided population bound
by integer arithmetic. Audit the signed extension algebraically.
No candidate primality labels enter the checks.

## Input and bit extraction

The [checker](gfn_discovery_batch_blocks_check.py) reconstructs
the two axes by factoring the small integer keys with FLINT
and choosing the required 2,400 entries by largest prime
factor. Both archived axis hashes agree. It classifies
\(1+2^{24}j\) by FLINT primality for every \(1\le j<65536\),
then uses 23 successive modular squarings at the resulting
4,882 primes. It requires the minimum first-axis key
representing a product, the frozen endpoint, and primitive
odd support. All fourteen accepted draws, products and block
indices agree with the parent series. In particular draws
one and two are both eligible.

For the fixed [side omissions](gfn_axis_separation.md#scope-and-maximum-prefixes)
write \(H=d^L/W\), \(L=2^{23}\), with W the product
of the first powers reaching \(2^{37}\) of the retained
odd primes. Confirm exact divisibility with \(d^L\bmod W\).
For offset \(z=131072j\), the desired integer is the low
131,096 bits of \(\lfloor H/2^z\rfloor\). Enclose the current
power in \([u,u+v]2^s\), starting at \(u=d,v=s=0\).
A square changes the lower mantissa to \(u^2\), the width to
\(v(2u+v)\) and the scale to \(2s\). Trim the lower mantissa
to at most \(L\,\mathrm{bits}(d)-z+64\) bits. When dropping
t positive bits, round the lower endpoint down, use one
above the floor at the upper endpoint and add t to the scale.
At the end require \(s\le z\) and both endpoints to yield
identical floors on division by \(W2^{z-s}\). The first
two intervals dropped 127,504,079 and 79,311,910 low bits
respectively. The floors matched exactly. All 26 small
blocks checked against untrimmed powers agree, including
18 with nonzero truncation.

Count literal three-bit substrings that are nonconstant
at every update with at least seven more updates in the
block. Count distinct length-25 substrings with the last
bit at the current update and 24 preceding bits, including
the preceding block's input to the first 24 tags.

| Draw | x | y | Block j | Marks | Distinct tags | Singletons | Twice | Three times |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 242609 | 227543 | 993 | 98,378 | 130,740 | 130,409 | 330 | 1 |
| 2 | 243886 | 219883 | 628 | 98,269 | 130,826 | 130,583 | 240 | 3 |

Both SHA-256 hashes over 16,387 big-endian bytes match the
parent receipts. The independent full-width check covers
these two slices only. The remaining twelve receipts share
the parent's extraction implementation.

## Population inversion and price

The population consists of
\(P=3600000\cdot1855=6678000000\) row-blocks. Each has one
raw representative after the minimum-key restriction.
Independent uniform raw draws with replacement are uniform
on the retained population conditional on each acceptance.
Conditioning on the vector of acceptance indicators leaves
the accepted draws independent. In particular stopping at
fourteen or requiring fourteen successes within 64 raw
draws does not change their conditional distribution.

For n passing tests in n accepted draws, reject population
counts through \(\lfloor(P^n/20)^{1/n}\rfloor\), at one-sided
risk at most .05. The exact first unexcluded count at n=14
is **5,391,575,620**. Removing 1,855 blocks for every
omitted row leaves at least **1,611,872,140 / 1,641,175,575**
passing blocks simultaneously in all filled sublists of
1,562,424 / 1,578,221 rows. This inference requires no
independence within a row. The cost confidence event is
separate from the campaign discovery probability.

The [variable-batch capacity](gfn_discovery_batch_pauses.md#in-place-replacement-across-a-boundary)
is \(39C-21\) retained marks per admission at C slots.
The prescribed binary gate supplies at least 90,000 per
passing block. Replacing its 398 allowance by the actual
\(2C\) further increases this bound by \(16(199-C)\)
for \(C\le199\). At 199 slots this gives 18,742,699,303 /
19,083,436,919 admissions, 3.848656 / 3.918624 T4-years
at 6.480089 ms per admission, or one-year limits 1.683728 /
1.653664 ms. The price remains a transfer assumption.

At 32 slots, one write of 85,983,232 bytes per admission
at 320 GB/s gives 1.006673 / 1.024974 T4-years before
refinement, 1.036560 / 1.055404 after refinement. The
maximum C in this test is 32 or 33, respectively, for
both lists. Even the refinement at thirteen successes
would give only .979957 / .998801 years at C=32.
The floor is monotone in the sample size at all passes.
Thus fourteen successes suffice and thirteen do not
at the fixed threshold. The write price assumes actual
external writes of entire records. Implicit updates,
different state representations, early exits and storage
outside the cache can change the model.

## Signed boundary refinement

Suppose a suffix of j signed digits remains with
\(|d_i|\le K\), and the terminal integer is exact.
Let \(\delta\) denote signed prefix minus ordinary prefix.
The remaining ordinary suffix minus the signed suffix
equals \(2^j\delta\), so \(1-K\le\delta\le K\). On an
update with ordinary bit b and signed digit d,
\(\delta'=2\delta+d-b\).

The [two orders over three](gfn_discovery_batch_frontier.md#seven-consecutive-global-transitions)
start equal when at least seven steps are global, since
their difference doubles at every step and their individual
magnitudes are at most 51. The common final valuation has
magnitude at most 25. For eight global updates and ordinary
word \(32\le w\le223\) it would equal
\(256(v-\delta_{\rm start})+w+\delta_{\rm end}\).
For \(K\le2\) this is impossible. Further, at a defect
receiving eight marks, with target valuation v, the next
seven ordinary bits u have
\(\left|128(v-\delta')+u+\delta_{\rm end}\right|\le25\).
Thus either \(\delta'=v\) and u starts with 00, or
\(\delta'=v+1\) and u starts with 11. The defect starts
a mark itself, forcing b to be one or zero respectively.
Consequently \(d=v+1-2\delta\) and at most \(K+1\)
incoming digits per target can receive eight marks.

Every prime divisor of the candidate sees its base with
order \(2^{24}\). Since the Jacobi symbol of three is
negative, some such prime has three a nonsquare, forcing
the order of three there to contain \(2^{24}\).
On a fixed lane, a common source residency therefore
implies a common signed prefix residue r modulo \(2^{24}\).
A repeated directed use has the same digit since any two
possible digits differ by less than \(2^{24}\). The ordinary
tag is \(2r+d-\delta'\) modulo \(2^{25}\). Two uses with
the same digit give tags at cyclic distance at most \(2K-1\).

Discard every tag with any earlier neighbor within that
distance in the block. Remaining tags are pairwise
separated by at least \(2K\). From a single source
residency with arbitrary allowed digits, they lie in the
cyclic interval \([2r-2K,2r+2K-1]\). At most **two**
fit, including across wraparound. Hence **\(2C\)** is
a sufficient boundary allowance for **both** signed gates.
Keep the earliest marked occurrence of each directed pair
of residencies for the lane. A surviving tag lost to an
earlier use in a previous block must have its source
resident at the entrance. This proves the allowance.
Keeping the heaviest occurrence instead can only increase
the retained mark total over all blocks. The same argument
permits an arbitrary mutually separated subset of tags,
choosing one representative from it per directed pair.

The checks include 960 cyclic exclusions of a third tag
in the reduced modulus 32 and 2,346 feasible maximal-mark
parity cases. These refinements were proposed after the
binary protocol. For secondary gates use the intersection
of prior and added conditions for each row-block. For
fixed nested gates, an erroneous population-floor claim
for any gate requires n passes at the most inclusive gate
whose true population is below the floor. Its probability
is at most .05. Interpretation of the signed tests also
depends on retaining their definitions independently of
the observed input keys.

## Replay and costs

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_batch_blocks_check.py --physical
~~~

Omit the flag to verify the small cases, bounds, draw
identities and saved receipts. The two physical slices
together took 2.10 M4 CPU / 2.30 elapsed seconds, peak
469,549,056 bytes. The extraction was run before adding
the receipt comparison and small checks. The final
default run took .45 CPU / .48 elapsed seconds, peak
55,066,624 bytes. Including a price pilot and an earlier
default test, total 2.86 CPU / 3.12 elapsed. No accelerator,
training, cloud work or target primality tests.

Keep the [full campaign](gfn_skip_weave.md#campaign-sensitivity)
at 112,524.879600 / 113,642.206628 T4-years for
50.008836246% / 50.008867697% modeled discovery and proof,
including generation, screening, transport, retries, recovery,
proof, independent replay and audit. The 3,129,803 survivors
through 46 bits are measured. Later survival, density and
delivery are projections. Credited saving 0%, 1×. An
explicit representation and a measured admission price
are needed to turn these costs into a hardware decision.
