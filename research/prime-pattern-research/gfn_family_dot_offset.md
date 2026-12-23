# Folding one terminal dot with an initial offset

## Protocol before host evaluation · December 23, 2026

The current [B middle](gfn_family_column_middle.md) accumulates
the second octet on top of the first. Recovering their difference
costs three native operations per row and some rows still have
separate low and high additions. The [prior combined finish](gfn_skip_middle_scout.md#native-comparison)
used a different terminal square. Test both changing the finish
and removing the 64-bit join on B.

* In all new variants reduce a signed dot v with the signed low
  word of (2−q)v and the high word of v plus its product by −q.
  Compare retaining the dependency between dots, adding and
  subtracting independent dots, and reducing the two dots before
  adding them. The first two must reproduce B's signed words.
* In the third variant initialize each negative octet row to
  2^61. This adds 2^29 to the reduced word at no additional
  source operation if the first product accepts a constant
  addend. Let u be this shifted result. A shift by 30 and an
  offset of 2^29 in the quotient of the fold recover the ordinary
  centered fold of the unshifted value. Check against explicitly
  folding just the negative dot. Check whether B's 64-bit
  difference path goes away. Also test the explicit centered
  fold as a control. Retain the same centered terminal input,
  wrap constants and first inverse operations.
* Confirm signed integer bounds at all 64 field moduli and reuse
  the existing inverse range and carry certificate. Test the
  full generated terminal against the production reference on
  every physical selector in those fields using low-priority
  Clang with undefined-behavior checks. Include boundary, sparse
  and seeded dense inputs, direct polynomial squares, half ties,
  omission of each offset separately and damage to the correction.
  Verify signed equality wherever required and every modular
  equality. Stop a failing implementation.
* Compile passing kernels offline for sm_75 with the pinned CUDA
  compiler. Start with d = 484. Recheck d = 538 for any improvement
  in both visits and spacing. Require matched reference code, two
  independent disassemblies and matching resource contracts. Count
  spills, barriers, register pressure, high and wide products, carry
  chains, waits, root requests and visits through EXIT. A timing
  candidate should beat B on both visits and spacing, add no root
  traffic and fit three resident blocks. Charge both full interval
  lengths and both boundary models before a timing proposal. Review
  any new waits or arithmetic aliases first. Static counts are diagnostic
  only. Use one low-priority CPU thread and a temporary single-core
  1 GiB compiler guest. No GPU allocation, new candidate tests
  or reserved outcomes. Keep the current discovery estimate.

## Identities and ranges

Let R = 2³², K = R/4, L = R/2 and b = K/2. For a signed
64-bit accumulator v write c for the signed low 32 bits of
(2−q)v. Since q ≡ 1 mod 2¹⁹, q(2−q) ≡ 1 mod R. The low
words of cq and v agree, so subtracting introduces no borrow.
Thus

    F(v) = floor(v/R) − floor(cq/R) = (v−cq)/R.

The final high multiply-add uses −q and addend v. The sign
choice retains the original signed result even when c = −L.
In the chained version the negative octet starts from P, the
positive subtotal. This gives S = P+N directly and D = 2P−S.
The independent version computes P and N separately and takes
S = P+N, D = P−N before reduction.

The other two versions use an extra reduction on F(N) to keep
both the sum and difference in signed 32 bits. An explicit
fold returns F(N) − q floor((F(N)+b)/K). Instead start the
negative octet with bR. That changes no correction bits,
so u = F(N+bR) = F(N)+b. Compute the low word

    u − q (floor(u/K)+b).

Since b(q−1) ≡ 0 mod R this returns the same signed folded
value. It lets the first wide product carry the initial bias
and the quotient shift carry the compensating offset. The
chained and independent versions match B word for word.
The two separately folded versions match each other exactly.
Modulo q all four give the same result because F is linear
modulo q and every fold subtracts a multiple of q.

For h = floor(q/2) let z = floor((qL+h²)/R). The inputs are
centered and a wrapped multiplier has magnitude at most z.
At most seven of the eight ordered terms wrap, so each partial
dot has magnitude at most H = h(h+7z). The largest corrected
wide magnitudes are 2H+qL for the joined rows and H+bR+qL
for the biased independent rows. Both stay below 2⁶³.
Use both endpoints of every occupied rounding bin for the
[folded bound](gfn_half_fold_check.py). The first inverse fold
and product accept the resulting signed sums and differences.
The [existing inverse and carry bounds](gfn_discovery_terminal_bridge.md#exactness-on-the-last-split)
then apply.

| Largest bound across 64 fields | Magnitude |
| --- | ---: |
| Joined numerator | 7,789,684,708,048,109,568 |
| Biased numerator | 7,385,695,016,263,352,320 |
| Separate F | 1,182,745,212 |
| Separate F plus b | 1,719,616,124 |
| Separate join after centering one input | 1,749,500,541 |
| Joined finish | 1,813,677,304 |
| Later inverse | 2,141,433,607 |
| Carry input | 826,942,377 |

The [host replay](gfn_family_dot_offset.cpp) tested every
one of 8,388,608 physical selectors on a dense vector and
2,048 additional boundary and sparse inputs. All **134,250,496**
output residues agreed for each replacement. Of these, 1,153,104
changed signed representatives with separate folding. The
independent ordered polynomial check recovered 163,840 output
words on both child evaluations. All half ties, fold transitions,
omitted offsets and wrong-sign controls gave the expected results.
The first compile found the original header beside the checker.
Using the generated include directory for that header fixed it.

## Native comparison and decision

The chained finish removed 16 instructions through EXIT,
11 counts of encoded spacing and one wait site in the
middle kernel. It reproduced the reference signed outputs
exactly. All three middle images compiled twice matched
byte for byte across the two builds of each variant, including
schedule controls and padding. The [audit](gfn_family_dot_offset.py)
pins each linked module after normalizing its build-specific
symbol tag. It requires the eight planned modules and checks
the regenerated sources, the two disassemblies, the listing
bytes against each binary and all seven exterior kernel images
against B for that parameter.

| Per warp in the middle | Builds d | Visits | Spacing | Wait sites | High products with register addend | Extended adds |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| B | 484, 538 | 1,286 | 2,746 | 55 | 64 | 22 |
| Chain | 484, 538 | 1,270 | 2,735 | 54 | 80 | 22 |
| Independent | 484, 538 | 1,266 | 2,736 | 57 | 80 | 24 |
| Explicit fold | 484 | 1,275 | 2,830 | 52 | 80 | 8 |
| Offset fold | 484 | 1,290 | 2,796 | 55 | 80 | 16 |

All variants have 194 signed high and 82 signed wide
multiply-adds. The finish uses a register addend in 16
additional high products. The offset version compiled into
eight extended additions carrying the initial bias and
eight further negations. The hoped-for free offset failed.
The independent version saves four additional visits over
the chain at the price of three extra wait sites and a
slightly longer spacing sum.

The middle uses 80 registers per thread, 17,408 shared bytes,
two block barriers and zero stack, local or spill bytes in
all eight modules. This permits three blocks of 256 threads
by the static resource limits. Before caches, every variant
requests 42 root sectors per warp and 440 root bytes per lane
with 4, 5 and 24 loads of width 4, 8 and 16 bytes respectively.

The [parity schedule model](gfn_discovery_parity_work.py)
includes the other kernels and interval boundaries. Positive
values are percentage reductions relative to B. Both values
of d give identical results for the two promoted versions.

| Version | Squares | Boundary | Visits | Spacing | Wait sites |
| --- | ---: | --- | ---: | ---: | ---: |
| Chain | 1,537 | Sum | 0.508007% | 0.158939% | 0.615490% |
| Chain | 1,537 | Peak | 0.475979% | 0.151240% | 0.584310% |
| Chain | 1,584 | Sum | 0.508007% | 0.158939% | 0.615489% |
| Chain | 1,584 | Peak | 0.475978% | 0.151239% | 0.584308% |
| Independent | 1,537 | Sum | 0.635009% | 0.144490% | −1.230980% |
| Independent | 1,537 | Peak | 0.594974% | 0.137491% | −1.168621% |
| Independent | 1,584 | Sum | 0.635009% | 0.144490% | −1.230977% |
| Independent | 1,584 | Peak | 0.594973% | 0.137490% | −1.168617% |

Retire both separate folds. Retain the chain as a candidate
for a combined trial with the [column change](gfn_family_column_middle.md).
Its middle instruction SHA-256 is
`d732156ab76b0c4eccc66041bacb858d99917035e63ad51c9d707bac72a78558`.
Recheck the combined images before any device trial. These
figures use the parity exterior and describe static instruction
counts. Actual device timing, complete production execution
and independent hardware replication remain open. Assign zero
time credit to this experiment.

## Reproduction

Use the [offline run_native environment](gfn_family_gauge_native.md#reproduction)
and the same pinned Linux ARM64 CUDA 13.0.88 toolkit.

~~~sh
trial_dir=$(mktemp -d /tmp/prime-dot.XXXXXXXX)
run_native gfn_family_dot_offset.py host "$trial_dir/host"
rtk proxy /usr/bin/time -l nice -n 19 clang++ -std=c++20 -Wall -Wextra -O2 -fsanitize=undefined -fno-sanitize-recover=all -I"$trial_dir/host" gfn_family_dot_offset.cpp -o "$trial_dir/check"
rtk proxy /usr/bin/time -l nice -n 19 "$trial_dir/check" < "$trial_dir/host/fields.txt"
run_native gfn_family_dot_offset.py stage "$trial_dir/staged"
~~~

Transfer the staged tree and the two build modules
`gfn_direct_sass.py` and `gfn_discovery_parity_native.py`
to /var/tmp in the compiler guest. Run in that directory.

~~~sh
env LIBRARY_PATH=/var/tmp/gfn-cuda/lib nice -n 19 python3 -B -u - <<'PY'
from pathlib import Path
import gfn_discovery_parity_native as native
for case in ("484", "538"):
    modes = ["shared_both", "chain", "independent"]
    if case == "484":
        modes.extend(["explicit_fold", "offset_fold"])
    for mode in modes:
        folder = Path("staged") / f"{case}_{mode}"
        native.build(folder.resolve(), Path("/var/tmp/gfn-cuda"), arms=("parity",))
PY
~~~

Copy back the staged tree including the two unbuilt source
directories to a fresh `$trial_dir/final` on the host. Run
`run_native gfn_family_dot_offset.py audit "$trial_dir/final"`.

| Low-priority M4 runs | CPU seconds | Elapsed seconds | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Generate headers | 0.90 | 1.17 | 78,954,496 |
| Compile C++ | 0.82 | 0.85 | 168,935,424 |
| Replay | 1.71 | 1.72 | 18,644,992 |
| Stage sources | 0.95 | 1.13 | 80,068,608 |
| Final audit | 1.66 | 1.87 | 94,404,608 |

The five d484 builds used 17.021976 compiler child CPU seconds
and the three d538 builds used 8.965255. Peak child memory
was 352,884 KiB on one core in a temporary 1 GiB Debian 13
guest. Setup, the initial header conflict, preliminary audits,
inspections and transfers are additional. The guest was stopped
and removed. Zero GPU time, Colab units or new candidate tests.
