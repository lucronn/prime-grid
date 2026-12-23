# Fixed-depth cost for the 5,300-key octet grid

## Protocol before pricing · December 21, 2026

Use the [frozen fixed-T population](gfn_aligned_octet_axes.md#fixed-t-grid-at-5300-keys)
and the conservative 1,632,829.50 conditional mean at depth
81.773, rounded upward to a complete \(2^{22}\)-position
window. Hold the depth fixed. Require the same nominal and
.99-density [historical scores](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds).
Check the exact canonical and 32-bit survivor extrema, the
terminal-power schedule, available proof and replay budget,
expected shortage, retry starts and scores at adjacent quotas.
Reject either plan on an insufficient score or infeasible
quota. Use the 4,301,440 distinct survivors only once.

Price unchanged arithmetic and the alternating forward
641/643 and local 650/652 virtual instruction ratios against
720/721, using the earliest paired rates. Report the maximum
full-screen multiplier and the high-band multiplier with
the early fee held fixed. Also report the cost at the prior
.75 high-band target. Keep setup and proof costs explicit.
No elapsed-time credit, tuning on screen timings or GPU work.

## Proof and survivor checks

The [driver](gfn_aligned_octet_quota.py) rebuilt the 5,312,089
canonical cells from the [fixed grid](gfn_aligned_octet_axes.py).
For the 96 shallow primes, invert the powered fields separately,
using zero for a nonunit. Join the nonzero triple powers to
the negative inverse of each shifted pair power. Every row
was intersected with its canonical mask. This independently
reproduced the 4,301,440 survivors and the [packed live digest](gfn_aligned_octet_axes.md#screening-cost-and-census).

Take the lowest and highest set bits in each row of sorted
triples and compare their products with the row's pair.
The first line below gives the canonical minimum S, the
second the surviving minimum and the third the common maximum.

~~~text
942856071999328764754674892209731916905054209
942856113619723935324372560386171812349739009
1136119556520794264209259743558914178603810817
~~~

The [five-factor order proof](gfn_aligned_octet_price.md#certificate-and-charges)
uses \(B=512S,\ n=2^{21},\ N=B^n+1\). Only distinct
five-sets enter the quota. The two axes overlap globally,
but each surviving cell still has five disjoint factors
above \(2^{28}\). Thus the same order index bound, fixed
witness allowance and twelve-field deterministic replay
capacity apply. Directed 160-bit logarithm intervals give
100,000,000 to 100,169,824 decimal digits. The main exponent
\(2^{9n-1}S^{n-2}\) takes 332,192,506 to 332,756,650
steps, of which 18,874,367 are plain. Charge 313,882,283
mixed steps on every primary.

Write a, b and c for the decreasing **squares** of the
triple primes and d, e for those of the pair. The binary
exponentiation calls on the two branches have exponents
\((abc,bc,a,c,b,c)\) and \((de,e,d)\). This includes
starting the opposite axis and completing the full sign
once. The two separate weighted maxima agree with the
prior recursive tree at 6.191499604 and 2.739037891
seconds. For each surviving row, take its most costly
admissible triple. The maximum joint charge is 8.919516745
seconds. Adding ten seconds and rounding upward gives
**18.919517 seconds** per copy, three copies per primary,
terminal retry and independent replay.

Each replay costs 2,895,175.813121 seconds including
26,160,953 window products, squares, the terminal copies,
setup and the existing margin. Pay for all 164 replays,
41 protected recovery slots, 12,000 terminal retries and
100 T4-years of proof and audit reserve. The fixed fee is
119.026021694 T4-years. Primary and retry overheads are
51,811.767820 and 4,708.239229 seconds respectively.
These charges transfer earlier arithmetic timings. Physical
proof generation and replay on these fields remain untested.

## Quota at 81.773 bits

Round \(2^{81.773-44}\) upward to 234,858,361,249 windows.
The effective depth is 81.77300000000408 bits. The
[precision run](gfn_aligned_octet_axes.md#conditional-means-and-uncertainty)
at \(82+\log_2(5/4)\) gives the lower mean
\[
 4{,}301{,}440\exp\left(-\frac{51\cdot79584\cdot1024}
                              {2^{22}\cdot1023}\right)
 =1{,}632{,}829.505994\ldots .
\]
By monotonicity use 1,632,829.50 here. The sign experiment
has combined sampling risk below \(10^{-10}\). Its original
lower-precision check missed both mean gates. The model
still assumes fresh independent higher lifts and a
conditional prime floor after earlier misses.

Use the variance ceiling 1,075,360 and bound expected
shortage at m primaries by \(1075360/[4(1632829.50-m)]\).
Apply the [same prefix recovery and debits](gfn_aligned_octet_price.md#supply-and-quotas).
The second row has mean slack of only 16,640.50 positions.
The requested targets are .500088250031 and .500088407582.

| Density | Primaries | Retry starts | Shortage cap | Score one below | Score |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,600,015 | 3,187,215 | 8.193 | .5000881831424 | .5000884002518 |
| .99 | 1,616,189 | 3,219,357 | 16.156 | .5000882350210 | .5000884497323 |

## Break-even screening price

At the original rates, the early charge E is 58.675 years.
The late charge L is 2,590.840402893 years, using
\(1.25\cdot.278581776\) seconds per window above \(2^{48}\)
raw k. Reserve another three days outside the screen. After
subtracting primary and retry arithmetic, all overheads and
fixed charges from the earlier paired total, let H denote
the balance. The maximum full-screen factor is \(H/(E+L)\).
Keeping the early charge fixed gives \((H-E)/L\) on the
high bands alone. Apply the [alternating count ratios](gfn_aligned_octet_frontier.md#from-instruction-counts-to-rates)
to the phases separately. Charge each retry at the slower
adjusted phase. The comparison totals are 112,353.622917
and 113,470.930130 T4-years respectively.

| Density | Carry | Full factor | Late factor | Years at full fee | Years at .75 late | Saved at .75 | Speedup |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | Unchanged | −.103421 | −.128411 | 115,277.155 | 114,629.445 | −2.02559% | .980146× |
| 1 | Forward | .755744 | .750212 | 113,000.783 | 112,353.072 | .00049% | 1.000005× |
| 1 | Local | .656680 | .648905 | 113,263.255 | 112,615.545 | −.23312% | .997674× |
| .99 | Unchanged | −.110960 | −.136120 | 116,414.437 | 115,766.727 | −2.02325% | .980169× |
| .99 | Forward | .756890 | .751384 | 114,115.054 | 113,467.344 | .00316% | 1.000032× |
| .99 | Local | .656824 | .649052 | 114,380.180 | 113,732.469 | −.23049% | .997700× |

The unchanged arithmetic already exceeds the historical
budget before screening. With forward carry and a .75
late ratio, the nominal margin is only **.550502 T4-years**
or **10.86 seconds per initial job**. At .99 density the
margin is 3.586332 years or 70.03 seconds per job. This
must cover candidate-specific table changes and all other
additional costs. Subsequent tests covered the
[fixed shift](gfn_aligned_octet_shift.md#results-and-reproduction),
[complete host screen](gfn_aligned_octet_screen.md#fresh-panel-results)
and [connected physical square](gfn_aligned_octet_connected.md#physical-result).
No training, predictive labels or measured speedup entered
these projections.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_aligned_octet_quota.py
~~~

The low-priority M4 run used 1.32 CPU / 1.42 wall seconds,
peak RSS 84,344,832 bytes. No GPU or cloud use.
