# Fewer array passes in the full-length prime test

## Protocol set before building or timing · December 24, 2026

The [periodic screen](gfn_family_four_stream.md) removed millions
of early checks. Its measured share suggests very little leverage
over total search time. Test the repeated squaring itself. Use the
fastest scalar [consecutive carry](gfn_family_four_sign_seam.md)
for both controls and alternatives on a single low-priority M4
thread. Keep the actual prefix of each fourth-power exponent, all
eleven fields, the two multiplier values, draws, state format,
parity and protection checks. No new GPU work or primality labels.

The current host transform reads and writes all coefficients after
every **two** layers. Combine three or four layers inside one
register group. The first and final two layers are special and
stay paired. At the full length $n=2^{21}$, the remaining 16
layers split evenly at the end of the folded coefficients. Test
three schedules against the original 18 array passes for the
forward and inverse transforms together.

| Mode | First eight interior layers | Last eight | Total passes |
| --- | --- | --- | ---: |
| 0 | 2+2+2+2 | 2+2+2+2 | 18 |
| 1 | 3+3+2 | 3+3+2 | 14 |
| 2 | 4+4 | 4+4 | 10 |
| 3 | 3+3+2 | 4+4 | 12 |

The savings range from 704 to 1,408 MiB of logical coefficient
access per square. Additional simultaneous streams, spills and
root loads may dominate on the M4. The hybrid avoids 16 streams
at the longest strides. Separate timing from the T4 pricing.
The [measured GPU kernel](gfn_family_join_warm.md) already groups
four layers in part of its arithmetic.

* Check the new field calculations against each step in the
  original paired schedule and against an independent scalar
  transform at completion. Cover all shapes from 64 to 2,097,152
  words, including incomplete groups at shorter lengths, all
  eleven fields, folded and ordinary roots, signed edge words,
  dense inputs, and deliberate faults. Require the existing
  undefined-behavior checks and short direct integer comparisons
  for connected steps, both mixed digits, midpoint edges and
  a damaged restart.
* Use the three existing scalar controls. Pilot on index 1 with
  131,072 words, 30 warmup steps, then eight blocks of four
  steps on all four arms. Repeat in the opposite order. Require
  the same state and parity on every block and a halfway
  checkpoint on every arm. Among alternatives that beat the
  control on both clocks in both orders, pick the lowest pooled
  CPU time. If none qualify, take the smallest pooled CPU as a
  scale check only if within 5% of control. Otherwise stop.
* Freeze the choice and compare it to the control at 2,097,152
  words on indices 0 and 2. After 30 warmup steps, 12 alternating
  pairs of four steps per case. Require lower CPU and elapsed
  in each case and lead order, at least 9 of 12 elapsed wins
  per case and a pooled saving of at least 5% on each clock
  before spending more resources on full protected intervals.
  Include a conservative comparison charging common setup and
  warmup and each arm's restart. Inspect any agreement failure
  before accepting results. A machine-specific advantage needs
  separate evidence to affect the search price.

## Follow-up fixed after the first pilot

All three wider schedules exceeded the 5% slowdown limit. End
that comparison. Test a separate use of the existing two-layer
schedule. Its last split and first inverse both visit groups of
32 words. Each group contains exactly one four-lane signed
octet terminal, so each can pass directly through the square.

* Retain the paired opening and all outer layers. Compare the
  same control with (1) blocks of 128 groups spanning the last
  two splits, terminal and first two joins, (2) one group at
  a time with two explicit four-by-four transposes in each
  direction and (3) the same register path with shorter
  arithmetic in the five folded filters. For that last path
  omit centering the four odd coefficients before paired
  addition. Drop the bypass selection only where that field's
  four scalar projections are all nonzero. Prove the range
  and congruences, compare every resulting field and test a
  deliberate zero projection. Keep the original last layers
  for the short folded shapes where scale corrections overlap.
* Use the previous two-order pilot and full-size decision
  thresholds with these three alternatives. Only the existing
  131,072-word pilot is used for selection. A full-size comparison
  after a marginal pilot is exploratory. At the terminal compare
  agreement modulo each field and require exact canonical output
  and equality at connected state boundaries. This arithmetic
  can legitimately change signed representatives.

## Arithmetic and coverage

The primary chain computes an Euler power for
$P=(4z^4)^{2^{21}}+1$. In the [existing scalar representation](gfn_family_four_sign_visits.md)
each update squares, optionally triples, and reconstructs the
digits from eleven modular transforms and a parity channel.
All comparisons start at three and use leading bits of
$(P-1)/2$ for the specified z. Shorter rings use the same
leading bits as an arithmetic fixture. Full-width trials cover
only prefixes. The primality of the candidates stays open.

### Visiting a group of layers together

Let m be the number of octets, g the current number of groups
and $c=2^k$ the number of rows used in one pass. Within group j,
position i in stride $D=n/(cg)$ visits

$$
  (cj+r)D+i,\quad 0\le r<c,\quad 0\le i<D.
$$

The [implementation](gfn_family_four_sign_passes.h) takes four
successive i values per vector. Its first split pairs r with
$r+c/2$ in the other half. Subsequent splits recurse into
the two halves independently. The forward root index $h=g+j$
has children $2h,2h+1$. The inverse root index $s=2g-1-j$
has corresponding children $2s+1,2s$. Reversing the visitation
order for the inverse thus uses exactly the original operands
and signed-rotation order within each butterfly.

For the five folded fields the preweighted prefix has length
$L=n/\min(m,1024)$. Each pass ends at or before the cut or
starts beyond it. Before the cut $D\ge L$, so for each node
only its first pair at $i<L$ takes the lane-specific multiplier.
The same holds for the opening factor and final inverse
correction at g = 4. The first and last two levels, octet
squares, scale and carry use the original implementation.
This preserves the [signed bounds](gfn_family_four_sign_single_center.md).
An unpaired remaining level uses the existing binary edge.

One read and one write of $11\cdot2^{21}$ four-byte words
cost 176 MiB of logical access. The table at the top counts
these complete passes, excluding the common octet and carry
operations. It says nothing about cache hits or register spills.

### Joining the two layers around the square

When $g=m/4$, the final [paired split](gfn_family_four_sign_radix4.h)
covers four adjacent octets. The [terminal](gfn_family_four_sign_lanes.h)
also works on those same 32 words. The first two joins invert
the split on the same set. These groups are disjoint, so the
three operations can finish together in blocks of 4,096 words
or one group at a time. The latter [variants](gfn_family_four_sign_ends.h)
transpose two sets of four vectors into the eight coefficient
vectors, then transpose back. This avoids two complete passes
through the coefficient arrays, 352 MiB per full square at the
source level. The layout requires a paired last split and all
prefix adjustments to be complete. The old path handles other
lengths and short folds.

In the last variant let $q<1.104\cdot10^9$ be a field prime
and $R=2^{32}$. The [signed dot bound](gfn_family_four_sign_lanes.md)
gives $|D|<2.795q^2$ and the correction r has $|r|\le R/2$.
Thus for each odd coefficient its unrecentered quotient satisfies

$$
 |(D-rq)/R| < (.5+2.795q/R)q < 1.219 q.
$$

The adjacent even coefficient is centered to at most $.545q$.
The sum fits in a signed word since $1.764q<2^{31}$. The
rounded shift center $C(x)=x-q\operatorname{round}(x/2^{30})$
has $|C(x)|/q\le.5+1.764|1-q/2^{30}|<.553$. Adding two such
pairs stays below $1.106q$, within the original range for the
rest of the filter. Each odd term occurs only in its pair sum
when the projection is nonzero. All operations remain congruent
modulo q. In each quarter the correction is either identically
zero or $t/(t-\delta^8)$ with nonzero t and denominator. Testing
one value per quarter therefore suffices to route a zero to
the original filter. With five nonzero filtered fields this
removes 1,310,720 four-lane centers per square and the lane
selection for the bypass.

### Checks

The [field comparison](gfn_family_four_sign_passes.cpp) took a
deterministic mixture of signed edges, half ties and dense
pseudorandom inputs. It checked each wide pass against individual
binary layers in the original arithmetic. Across 16 lengths
and 11 fields, 3,190 intermediate arrays matched exactly
(1,345,322,880 words). Swapping the first two terminal octets
at target length changed the answer 33 times out of 33.
The separate canonical scalar reference used ordinary modular
forward layers, direct octet products, the unfused filter where
applicable and an ordinary inverse. At the applicable lengths
the three terminal alternatives agreed on 92,208,384 output
words including the extra zero-projection control. Even the
signed final representatives matched on this sample.

For each experiment the [driver](gfn_family_four_sign_passes.py)
reuses the earlier [connected checks](gfn_family_four_sign_seam.cpp)
with an explicit mode substitution in a temporary directory.
Each UBSan build passed 384 connected steps including fallback
cases. The optimized timing runs repeat those short controls.
No fresh primality classifications or reserved holdouts enter
these comparisons.

### Validation at the first active folded length

The short direct integer comparisons cover 64–512 words, so
the end variants use the existing code for folded fields there.
The separate field comparison exercises the shortened folded
path at lengths 32,768, 131,072, 524,288 and 2,097,152. The
UBSan build initially caught a signed overflow in the field
fixture. I had converted a random sample from a range of
$2q-1$ values to a signed 32-bit word before subtracting
$q-1$. The test now subtracts in 64 bits and checks the
resulting bounds. The optimized and sanitized field runs
then agreed on all 17 output rows. The prefix timer gets
its inputs from the independent exponent generator.

## Timings and decision

Each row of the pilot table covers two runs of 32 timed
updates apiece on $z=589428981388$ at 131,072 words. Within
each run, all four paths occupied each timing position twice.
Each one took its own state through the comparison. Ratios
use totals and each experiment's own control. Positive values
in the last columns are **additional time**.

| Change | CPU s | Wall s | CPU increase | Wall increase |
| --- | ---: | ---: | ---: | ---: |
| Original paired pass | .364339 | .369149 | | |
| Three layers where possible | .405334 | .412959 | 11.25% | 11.87% |
| Four layers where possible | .402346 | .454595 | 10.43% | 23.15% |
| Three outer and four inner | .395621 | .406326 | 8.59% | 10.07% |
| Original terminal | .334329 | .338472 | | |
| Groups of 4,096 words | .338900 | .341928 | 1.37% | 1.02% |
| Direct transpose | .342191 | .345736 | 2.35% | 2.15% |
| Transpose and shorter filter | .340436 | .343149 | 1.83% | 1.38% |

The shorter filter saved .17% CPU and 1.00% elapsed in the
first run, then lost 3.90% CPU and 3.86% elapsed in the second.
The blocked version lost 2.97% CPU in the first run and saved
.29% in the second. Neither met the two-order criterion.

The assembly also challenges a premise of the first comparison.
Apple Clang 21.0.0 emitted separate column functions. Counting
its static folded spill and reload annotations gives the
following counts for forward and inverse functions respectively.

| Column shape | Forward spills / reloads | Inverse spills / reloads |
| --- | ---: | ---: |
| Eight ordinary | 2 / 2 | 2 / 2 |
| Eight adjusted | 18 / 23 | 22 / 27 |
| Sixteen ordinary | 20 / 20 | 22 / 23 |
| Sixteen adjusted | 63 / 69 | 84 / 91 |

Some annotations describe register saves outside loops. They
establish that the source-level byte count misses stack accesses.
Dynamic counts, cache behavior and the cause of the timing losses
are open.

### Exploratory full width

The 4,096-word grouping qualified only for a scale check.
Both exponent prefixes had 79 bits including the initial one.
For each z the table covers 48 measured steps per arm at
2,097,152 words after the common 30-step start. All 24 state
and parity comparisons passed. The grouping won nine elapsed
pairs out of 24 and missed both per-case criteria.

| z | Control CPU s | Grouped CPU s | Control wall s | Grouped wall s | Elapsed wins |
| --- | ---: | ---: | ---: | ---: | ---: |
| 609837546164 | 5.030343 | 5.298926 | 5.135230 | 5.599175 | 4/12 |
| 589422391597 | 4.959215 | 5.265838 | 4.994585 | 5.394120 | 5/12 |
| Both | 9.989558 | 10.564764 | 10.129815 | 10.993294 | 9/24 |
| With setup, warmup and restart | 16.462191 | 17.051908 | 16.763980 | 17.648048 | |

The grouped primary path took 5.758% more CPU and 8.524% more
elapsed time, a .9215× elapsed speedup ratio. With the common
setup and warmup charged to both and individual restarts, the
elapsed penalty was 5.274%. The time comparison covers the
primary prefix with restart. It excludes the two full verification
rows and independent replay. The measured losses end these six
host variants here.

Keep **93,490.705158 conditional T4-years** at the modeled
discovery and delivery target .500089126765061. These
comparisons use the same candidates, exponents, checkpoints
and number of large squares. There is no evidence of a saving
to apply to [the search model](gfn_family_join_height.md).
For the device worker the [previous warmed comparison](gfn_family_join_warm.md)
already supplies five verified checkpoints for each control on
the common bit script. The next direct check is to separate
time spent in the middle transform from time spent in the
surrounding work on that script, then verify the actual
fourth-power script with independent checkpoints before
pricing any arithmetic change.

## Reproduction

Use the [single-thread M4 environment](gfn_family_four_flags.md#reproduction)
with Apple Clang and GMP. The last command fixes the original
selection even when local timing changes the pilot order.

~~~sh
probe gfn_family_four_sign_passes.py --check
probe gfn_family_four_sign_passes.py --ends --check
probe gfn_family_four_sign_passes.py --fields --check
probe gfn_family_four_sign_passes.py --fields
probe gfn_family_four_sign_passes.py
probe gfn_family_four_sign_passes.py --ends
probe gfn_family_four_sign_passes.py --ends --full 1
~~~

For the assembly counts run this in the same Python environment
with the same compiler and flags. The symbol names and annotation
format are specific to the toolchain.

~~~python
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory
from gfn_family_four_sign_passes import build_source

with TemporaryDirectory() as tmp:
    source = build_source(Path(tmp), False)
    asm = check_output(["clang++", "-std=c++17", "-isystem",
                        "/opt/homebrew/opt/gmp/include", "-O3", "-S",
                        str(source), "-o", "-"], text=True)
    for function in asm.split("; -- Begin function ")[1:]:
        name = function.splitlines()[0]
        if "sign_passes7columns" in name:
            body = function.split("; -- End function")[0]
            print(name, body.count("Folded Spill"), body.count("Folded Reload"))
~~~

| Run including build | CPU s | Wall s | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Wide direct UBSan | 4.91 | 5.48 | 294,174,720 |
| Terminal direct UBSan | 4.47 | 4.74 | 284,950,528 |
| All fields UBSan | 7.62 | 8.22 | 198,475,776 |
| All fields optimized | 4.14 | 4.43 | 173,441,024 |
| Wide pilot | 6.07 | 6.44 | 225,001,472 |
| Terminal pilot | 5.63 | 6.27 | 220,381,184 |
| Full-width pair | 31.14 | 31.96 | 357,793,792 |
| Assembly inspection of both builds | 4.56 | 4.85 | 225,116,160 |

Each used one low-priority thread. Development, failed inputs
and separate verification runs are extra. The work used no
GPU time or Colab credits.
