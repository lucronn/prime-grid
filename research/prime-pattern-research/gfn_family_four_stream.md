# Can regular spacing cut the cost of generating the screening primes?

## Protocol before the timing runs · December 24, 2026

The [13-cell predictor](prime_thirteen_four_fresh.md) had little
advantage on fresh labels. A [deeper exact sieve](gfn_family_four_axis.md)
did help on some small powers. Try a related idea one stage earlier
in the 100-million-digit search. The [159-start grid](gfn_family_four_trio.md)
visits possible screening primes $q=1+2^{24}t$. Every small odd
prime deletes one periodic sequence of t values. Apply this rule
across consecutive blocks before any Euler powers. This targets the
cost of generating the q stream. The final candidates are
$(4z^4)^{2^{21}}+1$, where $z=xy$.

* Compare the archived serial gate with the same $2^{13}$ cutoff
  in a batched sieve, then increase that cutoff to $2^{16}$,
  $2^{18}$, $2^{20}$ and $2^{22}$. Use the same three Euler
  branches, the 159-start join and synthetic multiplier 20.
  Preserve target labels, all reserved sets and window panel 9.
* Check bits and ordered passes independently with Python and GMP.
  Include both ends of the valid range, unaligned windows and both
  arithmetic transitions. Use the published shallow hit list,
  deliberate damage controls and undefined-behavior checks.
  Require identical pass lists, probe counts and hits on paired
  runs. A difference in the pass lists needs separate investigation
  since Euler can admit composites.
* Use 16 consecutive blocks of 8,192 per sample. Warm every arm.
  On panel 32, visit every arm twice per start with mirrored order,
  rotating the first arm. Pick the least pooled gate CPU time among
  the five alternatives, breaking ties toward smaller cutoffs.
  Freeze that decision before measuring complete screens.
* On disjoint panels 33 and 34 use ABBA or BAAB per start with
  the archived order bit. Retain all windows. Require lower complete
  CPU and elapsed totals in **each panel** after adding one full
  sieve setup per panel to the new arm. Record the gate fraction,
  counts, wins, width variation, setup and host cost to generate a
  packed mask for a full $2^{22}$-position window. Widths refer to
  q, two bits above the archived schedule labels.
* Reprice 49 depths under each warmed pricing rule at the two
  previous yield assumptions. Keep setup, retries, proof and
  independent verification. Test how much cheaper complete windows
  must become to reduce job count or total cost. Treat all transfers
  from host to GPU as sensitivities. The [96-start experiment](gfn_family_four_trio.md)
  improved host time and lost on the device.
* Use one low-priority M4 thread per run and public data. Require
  independent replication before treating any host result as stable.
  Retain the 93,490.705158 conditional T4-year reference at modeled
  discovery and delivery probability .500089126765061 pending
  device, stock and yield evidence.

## Archived-window protocol set after the pilot and before the new replay

The pilot chose $2^{22}$. Check the observed data from the
[previous T4 trial](gfn_family_four_trio.txt) directly. Independently
generate complete masks at both cutoffs across all 16 archived
scored windows on panel 8. Compare every byte to the C++ mask,
check both Euler lists against each other and compare the counts
and ordered checksums against both archived visits of both
fourth-power arms. Compare the observed change to the density over
a complete period. Use this as a correctness and work-count
replication only. The earlier device timed the original mask.

## What the spacing predicts

The 13-prime line supplied a testable ranking. Among 1,537 prize-size
Mersenne exponents on complete lines, the first 384 by prime
neighbors at spacing 30,030 produced 283 early survivors against
283.07 expected. Those are survival counts. Their giant numbers
would still need primality proofs. A separate four-direction
ranking found 4,379 proved primes against 4,354.41 expected in
96,962 fresh smaller examples, with one-sided p = .34685.
[Line data](prime_thirteen_predict.md#prize-sized-picks) ·
[Fresh classification](prime_thirteen_four_fresh.md)

The grid example illustrates the cost of a cutoff. For
$p=334{,}424{,}399$ the original screen ended at $k=25{,}000$.
The published divisor $d=17{,}055{,}644{,}349{,}001=2p\cdot25{,}500+1$
gives $2^p\bmod d=1$, which I rechecked directly. Since
$1<d<2^p-1$, this settles that 100,671,776-digit example.
The [Miller calculation](mersenne_miller_depth.md) also explains
the limits of using GRH here. It bounds the bases to try. The
usual shifted check still takes $p-1$ squarings per general base.

There is a different, exact use of spacing for the fourth-power
family. Put $C=4z^4$ and $N=2^{21}$. At any prime divisor q of
$C^N+1$, C has order $2N$. Thus $q\equiv1\bmod 8$, two has a
square root, and $C=(\sqrt{2}z)^4$ in the field. An element
whose fourth power has order $2N$ has order $8N$ here. Therefore
$q=1+2^{24}t$. Also $2^{(q-1)/2}\equiv1\bmod q$. This last
necessary condition is the Euler check used by the screen.
[Family and divisor proof](gfn_family_four_twist.md#why-the-divisor-progression-works)

For any odd prime r below $2^{22}$, the progression hits a multiple
of r exactly when

$$
 t\equiv-2^{-24}\pmod r.
$$

All q in this experiment exceed $2^{40}$, so every removed q is
composite. A genuine prime divisor remains eligible. The [C++ sieve](gfn_family_four_stream.cpp)
gets the residue by halving $r-1$ modulo r 24 times and verifies the
congruence. It copies a repeated 15,015-byte pattern for 3, 5, 7, 11
and 13, then marks the remaining progressions once per span. Byte i
starts at residue $8i\bmod15015$. Three modular halvings of the
start give the correct phase even at unaligned boundaries.

On a complete common period, the Chinese remainder theorem
gives the exact fraction of previously retained positions removed,

$$
 1-\prod_{\substack{2^{13}\le r<2^{22}\\r\ \mathrm{prime}}}
       (1-1/r) \simeq 40.85512\%.
$$

The extra 294,919 primes give a prediction to check on shorter
windows. This identity requires neither a distribution assumption
on the final candidates nor GRH.

## Replay of the 16 archived T4 windows

| Quantity counted once per position | Original | Deeper |
| --- | ---: | ---: |
| Progression positions | 67,108,864 | 67,108,864 |
| Euler checks needed | 8,354,985 | 4,937,661 |
| Passed to the grid | 2,440,735 | 2,440,735 |
| Euler checks that failed | 5,914,250 | 2,496,926 |

The deeper mask skipped **3,417,324 Euler checks (40.90162%)**.
Window savings ranged from 40.803% to 41.045%. The two CPU lists
agreed byte for byte in order. Every count of passing positions
and every ordered checksum agreed with all four corresponding
archived GPU visits. Both complete masks also matched independently
generated Python masks and their concatenated 16-block pieces.
The ordered, little-endian 64-bit positions in panel order have
SHA-256 **d7419ff40a26beff02568e3cfcb110204e4c9bf1e6f58157e58ba4b87e97d1f3**.
[Window replay](gfn_family_four_stream_trial.py) ·
[Independent arithmetic](gfn_family_four_stream_check.py)

The speed test uses synthetic high-window grid arithmetic. The
progression and Euler tests use the actual q. Matching lists mean
the join did the same work. Euler pseudoprimes could make other
windows differ. The small-divisor argument certifies the safety
of each new exclusion, while the full primality proof is still
required for a prize claim.

## Matched M4 timings

The [driver](gfn_family_four_stream.py) checked 30 independent
masks and Euler lists, rejected 60 damaged controls and recovered
all 461 shallow synthetic hits with each arm under UBSan. Reference
mask and pass SHA-256
**99be0a3eabad13f6a8499ae683d0cead6f1c7518033b5bf83b3b3f6e27fb294e**.
The pilot counts refer to a single sweep. Timings cover two.

| Pilot cutoff | Euler calls | Setup CPU ms | Gate CPU s | Gate wall s |
| --- | ---: | ---: | ---: | ---: |
| Original | 261,084 | Common setup | .446058 | .477725 |
| 13 | 261,084 | .148 | .436727 | .506082 |
| 16 | 212,396 | .271 | .359385 | .399529 |
| 18 | 188,990 | .657 | .323835 | .355777 |
| 20 | 169,994 | 2.198 | .302612 | .396406 |
| 22 | 154,496 | 8.463 | .284067 | .454606 |

The CPU rule picked 22. Wall time alone favored 18. In the two
following panels all 32 spans improved gate time on both clocks.
Together they covered 4,194,304 distinct positions, with Euler
calls falling from 522,329 to 308,941, a 40.85318% reduction.
Both arms passed the same 153,074 positions, made 3,366 exact
probes and reported zero synthetic hits per sweep.

| Panel and clock | Original gate s | Deeper gate s | Original complete s | Deeper complete s | Complete time saved |
| --- | ---: | ---: | ---: | ---: | ---: |
| 33 CPU | .428476 | .280015 | 12.753289 | 12.351065 | 3.154% |
| 33 wall | .449070 | .295971 | 13.514224 | 13.126204 | 2.871% |
| 34 CPU | .416935 | .268727 | 11.949261 | 11.829026 | 1.006% |
| 34 wall | .429360 | .274062 | 12.324255 | 12.327169 | −.024% |

Complete means the host mask, Euler checks and full serial join
through confirmation. The extra setup charge per panel was 9.066
and 7.156 ms CPU respectively. The archived plan and original
mask table were common inputs. Timings exclude output transport
to Python. Pooled gate CPU fell **35.092% (1.541×)**. Complete CPU
fell **2.115% (1.022×)**, elapsed **1.490% (1.015×)**. The second
panel missed the preset elapsed criterion by 2.914 ms.

Of 32 spans, 23 improved complete CPU and 21 improved elapsed
time before setup. Across physical widths the worst pooled CPU
change was a .739% loss at 76 bits and the worst elapsed change a
2.017% loss at 78. At widths 84 and 85 the CPU savings were 1.509%
and .592% respectively. Just four spans per panel represent these
two widths, which make up about 59.75% of late windows in the
nominal plan. Only .296669 of the .522459 CPU seconds saved came
from the changed code. The rest came from timing differences in the common join.

## What this could save across the entire search

The measured gate used 3.42236% of host CPU. Holding the common
join fixed gives a **1.20097%** window reduction. The actual T4
share is unknown. The [price replay](gfn_family_four_stream_price.py)
applies flat perturbations to the timed part of the warmed 159-start
screen. It recomputes all 49 cutoffs at each of two price rules
and two yields. A second calculation verifies the physical widths,
setup, retries, proof and independent replay. Conditional discovery
and delivery must reach .500089126765061. The [40-bit census](gfn_family_four_even_census.md)
contains 4,093,353 distinct products. The estimated later supply
and terminal yield depend on the [existing model](gfn_family_join_height.md).

For nominal yield and width-specific prices the matched
[warmed baseline](gfn_family_join_warm.md) has 1,475.54 conditional
T4-years of timed late screening, 1.601% of its total. Keep its
60.69 T4-years of batch setup in every baseline comparison and
recalculate setup whenever the depth moves.

| Assumption for timed windows | Depth in bits | Full tests | Conditional T4-years | Saved | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 84.3125 | 1,549,682 | 92,165.830 | 0% | 1× |
| Transfer only the gate change at its host share | 84.375 | 1,548,532 | 92,147.674 | .01970% | 1.000197× |
| Gate takes 5% and gets the measured improvement | 84.375 | 1,548,532 | 92,139.146 | .02895% | 1.000290× |
| Transfer the entire observed CPU difference | 84.375 | 1,548,532 | 92,133.594 | .03498% | 1.000350× |
| Remove all gate time at its host share | 84.375 | 1,548,532 | 92,113.456 | .05683% | 1.000569× |
| Remove all timed late work through 85 bits | 85 | 1,537,119 | 89,993.450 | 2.35703% | 1.024139× |

At fixed depth the saving in giant tests is **zero**. The 1,150
fewer tests in the second row require spending part of the
hypothetical time saving on deeper screening. At .99 relative
yield the same gate change saves zero jobs under both pricing
rules. The modeled saving in cost is then .01987% by width
or .01956% at uniform prices.

| Yield and rule | Window reduction to first tie with fewer tests | For .1% total saving | For 1% total saving |
| --- | ---: | ---: | ---: |
| 1 by width | .53009% | 5.95507% | 47.17710% |
| 1 uniform | .29706% | 6.04693% | 47.53600% |
| .99 by width | 3.76033% | 5.94681% | 47.26174% |
| .99 uniform | 3.86400% | 6.04457% | 47.59336% |

At nominal width prices, cutting gate time by 35.092% can save
.1% overall only if the gate takes at least 16.97% of the timed
window. On panel 33 generating a 524,288-byte mask
for a full window took 5.160 ms mean CPU and 5.328 ms mean wall
(maximum 6.119 and 6.541 ms). The archived T4 visits averaged
72.944 ms. At the host share even a free gate would release
only 2.496 ms of that time. A serial mask upload from a similar
host would already lose before transfer. A device implementation
or concurrent preparation would need independent measurement
including setup, transfer and any resource contention.

Keep **93,490.705158 conditional T4-years** as the project estimate.
Retire further tuning of this host mask as a major search shortcut.
The [full-test arithmetic study](gfn_family_join_warm.md#arithmetic-needed-for-a-5-total-reduction)
places the next high-value target at 4.14–5.36% less time per mixed
step for its modeled 5% reduction. The measured mask gain belongs
to screening and provides no evidence of a higher prime yield.

## Reproduction and resources

Use the [pinned environment](gfn_direct_sass.md#reproduction),
google-colab-cli 0.8.1 for archived imports, Clang and the
[public census inputs](gfn_family_four_even_census.md#replay).
Use single-threaded numerical libraries. The commands run offline.

~~~sh
nice -n 19 python -B gfn_family_four_stream.py --pilot-only
nice -n 19 python -B gfn_family_four_stream.py --fixed 22
nice -n 19 python -B gfn_family_four_stream_trial.py
nice -n 19 python -B gfn_family_four_stream_price.py live.bin ranks.bin check-ranks.bin --ratio 0.9788499972674883 --gate-ratio 0.6490831086891463 --share 0.03422363278285036
~~~

| M4 task including build where used | CPU s | Wall s | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Pilot | 9.47 | 10.73 | 133,038,080 |
| Two panels | 57.34 | 61.04 | 133,218,304 |
| Archived windows | 14.99 | 15.94 | 136,216,576 |
| Prices | 19.16 | 19.88 | 254,509,056 |

Additional verification runs are separate. No new GPU or Colab
usage. The $150,000 award for at least 100 million decimal digits
requires a specific prime, a reproducible deterministic proof
and prior publication in a qualifying refereed journal. Priority
among valid claims follows the earliest verifiable discovery.
[EFF awards](https://www.eff.org/awards/coop) ·
[Official rules](https://www.eff.org/awards/coop/rules)

In the public checkout the pilot again picked 22 bits and matched
the control digest (7.11 CPU / 7.54 wall seconds). Replaying the
same 16 archived windows reproduced every count and checksum
(13.57 CPU / 14.23 wall seconds). Using the independently
generated check-live.bin in place of live.bin reproduced all 50
lines of the pricing output (16.93 CPU / 17.39 wall seconds).
