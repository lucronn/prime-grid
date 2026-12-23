# Mixed-exponent recovery at full digit width

## Protocol · 2026-12-20

Test the [proposed three rows](gfn_bases.md#mixed-exponent-error-checks)
at \(D=90{,}999{,}989\), \(B=2^{53}D\), \(L=2^{22}\), \(N=B^L+1\).
This 100,301,039-digit test input has prime D and survived the
40-bit screen. Use a single short supervised T4 trial. Release
the assignment after its report or on failure. Reconcile an
incomplete attempt before considering any further trial.

* Generate a 413-bit prefix of \(D^L\) with the archived interval
  routine and compare with a 200-decimal-digit logarithm. Start
  both arithmetic engines from three and process the 28 bits
  after the leading one. Checkpoint both the six lazy fields and
  parity at step 28. Compare the seed and the next five 16-bit
  transitions with the ordinary six-field engine, using exact
  equality modulo N. After the seed, the expected chunks in hex
  are BC1E, 30B7, 540C, E3E6, 3831. Use their immutable values
  for the checker. Confirm the initial wide seed against direct
  GMP powering if the short execution budget permits.
* Test a dense unequal product of the residues at steps 76 and
  92 against an independent host GMP multiplication and modular
  divisibility test. Check reversed order, equal operands against
  a square, malformed field and parity, unequal inputs, and the
  zero endpoint rejection. Allow a product destination to alias
  either operand only after the forward transforms have read both.
* Retain all six widened states for the trial. Check three
  independent rows with \(b=16,T=5,k=0,1,2\). Their corrections
  use \(E_k=\sum_{i=1}^5 c_i 2^{k(5-i)}\), giving 154872,
  1087429 and 13718601. For the two direct rows inject the seed
  at the top of the 16-bit run of ones. This small span uses
  single-bit products. Production pricing continues to use the
  longer [cached runs](mersenne_direct_checks.py).
* In a separate replay toggle only the last bit of each of the
  last two chunks during execution. This inserts errors 3 and
  \(3^{-1}\), so the left side divided by the right in the three
  rows must be 1, 3 and 27. Match those ratios by multiplication,
  require failures exactly on rows 1 and 2, and require a wrong
  endpoint. Restore the checkpoint on detection, replay the clean
  span and require all three passes and the independent endpoint.
  Reject the arithmetic trial for any discrepancy or missed control.
* Time four pairs of 64-step mixed and plain blocks in alternating
  engine order, comparing both engines after every block. These
  extra blocks are timing patterns. Only steps through 108 follow
  the actual exponent. Time batches of products, widenings and
  comparisons and the entire small check and recovery. Use maximum
  block means, including the older paired lazy maxima as floors
  for pricing the main power. Price the check with the larger
  ordinary square time, 3,784,224 squares, 511,904 products,
  explicit sample conversion and comparisons, plus ten seconds
  per span. Retain the 10% overhead provision even on a faster
  result. Flag any excess over that provision, or loss of the
  advantage against 189,180.39 T4-years. The odds, quotas,
  reserves and other costs follow the [prior model](gfn_bases.md).
  These short blocks test implementation and price assumptions.
  A complete power, long-run fault rates, independent proof and
  actual supply after 61-bit screening remain separate questions.

## Full-width trial

The [CUDA trial](gfn_product.cu) passed on a Tesla T4. The
[host oracle](gfn_oracle.cpp) unpacked signed digits with GMP,
checked the step-27 value by direct powering and the transition
to step 28, and checked the unequal product at steps 76 and
92. It consumed 60.476 s of the 63.286 s trial, running
concurrently with the timed GPU work. All six clean checkpoints,
the restored endpoint and the eight further timing blocks agreed
between the distinct 30- and 31-bit field sets. Both engines
share transform design and input bits. A separate implementation
must confirm a winning power.

The [conversion and comparison kernels](gfn_bridge.cuh)
reconstruct signed digits from three fields, check the other
three and check the lazy parity. For two regular representations
of the same residue, the digit differences obey
\(\delta_i+c_i=Bc_{i+1}\) with \(c_L=-c_0\) and
\(|c_i|\le 2\). Divisibility by eight recovers these carries
locally. This permits redundant representations of the same
residue to compare equal. The [small host replay](gfn_bridge.py)
passed 517 digit conversions, 64 comparisons and 30 malformed
cases. The separate host oracle controls passed 100 reduced
products and rejected 2,100 corrupt controls.

The ordinary product uses the two forward transforms before
overwriting either input. For pairs \((a,b),(c,d)\) at the last
butterfly, the first inverse gives \(2(ac+w^2bd),2(ad+bc)\).
The alternating sign of \(w^2\) is read from the parent level.
The regular six fields use the same coefficient bound as the
square since each negacyclic coefficient sums L signed products
of bounded digits. The lazy square's diagonal parity shortcut
does not apply to unequal products.

With 80 mixed steps after the checkpoint, computing and saving
the five widened samples took **466.046 ms**. The three rows
took **1,317.762 ms** for this intentionally short interval.
They used 131 ordinary squares and 45 products. Faults on
transitions four and five changed the endpoint by a multiplier
of \(3^{65535}\). Row zero still passed. The other rows failed
and matched their predicted ratios of 3 and 27. Restoring
the in-memory checkpoint, recomputing, checking all rows and
matching the reference took **1,807.307 ms** after detection.
Zero, invalid field and bad parity controls all triggered.
This measures one pair of deliberately opposing faults. It
does not estimate their frequency or exercise storage restarts.

| T4 operation | Maximum observed batch mean, ms |
|---|---:|
| Paired mixed step | 5.924422 |
| Paired plain step | 5.898946 |
| Ordinary square, either mode | 6.885231 |
| Unequal product | 11.020750 |
| Widen | 0.917122 |
| Equality | 0.803926 |

## Cost implication

The [receipt replay](gfn_product.py) checks the T4 report,
source digests and [regenerated schedule](gfn_prepare.py).
The [long schedule](gfn_checks.py) uses 318 intervals, with
up to 512 transitions of 2,048 steps each. It streams the
interior samples because retaining 513 ordinary states would
take 48.09 GiB. Under the proposed cached-run schedule,
widen the seed and all endpoints on every interval. Charge a
zero test and three comparisons each time. With times in ms,
the projected checking cost in seconds is

\[
3784.224 S + 511.904 P + 163.010 W + 1.272 C + 3180
=35{,}027.35 .
\]

This gives **1.6793%** of the earlier 2,085,772.63 s price.
Using the small trial's single-bit products for long runs
would give **2.3411%**, with 3,743,583 squares and 1,789,650
products. Both fractions extrapolate primitive timings. The
80-step interval itself spends 2.83 times as long checking as
computing. A real long interval with streamed inputs, cached
runs, restart storage and independent exponent integrity checks
remains to be measured.

Both new primary maxima are below the older rates. The larger
ordinary rate applied throughout gives 26.55 days for a wide
power against 32 reserved. With the registered floors and 10%
overhead, the original 61-bit quota costs 156,481.13 T4-years.
The [partial-supply model](gfn_depth_mix.md) gives
**145,261.22 T4-years** at .500087572854, saving **23.2155%**
against 189,180.39. The combined stress with resized quotas
gives 148,092.63. The gain relative to the earlier 61-bit
quota comes from the deeper screen, supply model and allocation.
No additional throughput gain is credited for this trial.
A separate review matched the source and report digests,
operation counts and prices. The available supply at 67 bits,
screen cost, conditional hit rates and sustained device speeds
remain assumptions. No full target Euler power or prime result.

## Receipt and reproduction

The [supervisor](gfn_t4.py) used one assignment for 86.86 s,
including 12.998 s of compilation. There were 28 meter checks
and the final meter read zero assignments and zero CU/hour.
The time-based ceiling estimate was 0.031848 CU, metered
charge zero. The local controller used 12.25 CPU s, 87.59
wall s and peak RSS 89,964,544 bytes. The final offline replay
used 4.72 CPU s, 4.77 wall s and peak RSS 298,024,960 bytes
on one low-priority M4 thread. Earlier preflight, compilation
and smaller replays are outside those timings.

Archive under RACE/cuda-gfn-product/0dd9cb74464e466892f5a16c3584cf16.
Report SHA-256 c35f40ec37d6c19c57b33d8c095963a2bd653d7ef35508941ab691410b25d615.
Replay offline from the research directory.

~~~sh
rtk proxy nice -n 19 python3 -B gfn_bridge.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_product.py 0dd9cb74464e466892f5a16c3584cf16
~~~
