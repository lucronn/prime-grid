# Whole-slice timing thresholds for three shifted middles

## Frozen calculation before testing · December 21, 2026

Price the original integrated middle, fixed unpadded mixed and
fixed padded mixed on the same 5,300-key grid. Each must use its
own mixed and plain rates on identical scheduled input. Use
milliseconds per step measured across all 33 mixed or 32 plain
steps, including the initial forward, all middles, cooperative
boundaries, traffic, waits, standalone inverse and carry.
Use the [protected budget](gfn_discovery_direct_budget.md#tight-count-and-price-test)
with both full screens, 1 s per plan, 160.2131 ms per checked
import, 5 ms excess per redraw and export and a provisional 2 ms
per extra partial-slice exit beyond the fractional counts. Vary
this last charge from 0 to 5 ms. A full protected interval timer
would absorb its own extra exits.

Predict that a single complete-slice threshold can be recovered
for each density when the two phase rates agree, and that both
branches of the threshold with one phase fixed give the same
price at the crossing. Check both quota minimality and agreement
with the old protected static totals to \(10^{-40}\) T4-year
using their own surcharge. Construct controls where assigning
retries to plain exclusively or pooling benchmark timings in
33:32 proportions reverses the price decision. Reject the
calculation on failure of any control.

A trial needs lower campaign cost than its matched original
and the frozen 112,524.879600 / 113,642.206628 T4-year limits,
at nominal and .99 density separately, before any speed claim.
Use a single implementation throughout a comparison. Choosing
the faster phase from each trial would require an additional
registered switching experiment. Arithmetic thresholds apply
to both trials. They provide no evidence for selecting a winner.

## Campaign inversion

The same grid has 4,301,440 measured survivors at 32 bits and a
conditional mean floor of 1,632,829.50 at 81.773 bits. Replaying
the [fourth-moment supply rule](gfn_aligned_octet_moment.md) gives
1,600,003 / 1,616,167 jobs \(J\) and 3,187,191 / 3,219,313 retry
starts \(A\). The conditional scores are .5000883668069 /
.5000887236915. Removing one job falls below each matched target.
For \(a=1.05A\), define step exposures
\[
 M=313882283J,\quad P=18874367J,\quad R=2^{20}a.
\]
With one T4-year \(Y=31557600000\) ms and disjoint fees \(F\) in
years, the complete price is
\[
 F+\frac{Mm+Pp+R\max(m,p)}{Y}.
\]
Here \(m,p\) are the two measured phase rates in ms/step from
the same arm. A receipt in ms per slice must be divided by its
step count. Given a limit \(B\) in years, set \(L=Y(B-F)\).
Both linear forms in the maximum must fit. The mixed tie is
\[
 m_*=\min\left(\frac{L-(P+R)p}{M},\frac{L-Pp}{M+R}\right).
\]
Exchange \(M,m\) with \(P,p\) for the plain tie. Both branches
meet at \(t=L/(M+P+R)\). The allowable common rate multiplier
on any observed pair is \(L/(Mm+Pp+R\max(m,p))\).

Fees include original generation and ordering, both full screens,
setup, checking and bridge floors, the historic reserve, retries,
terminal work, 41 wide recoveries, 164 independent replays,
audit and three days. The integration stress adds \(J+a\) seconds
of plan setup, 160.2131 ms on each of \(318J+a\) imports,
5 ms on each of \(421206J+1367a\) redraws and exports, plus
\(\delta\) ms on \(13959J+683a\) extra exits. The 2 ms choice
rounds up the earlier 1.771114336092 ms sensitivity. Both are
assumptions. External device costs and sustained rate transfer
need direct validation. The candidate list and screen are
identical across arms. Feature generation, fitting and inference
have zero incremental cost.

| Quantity at \(\delta=2\) ms | Nominal | .99 density |
| --- | ---: | ---: |
| Disjoint charges \(F\), T4-years | 5,982.793091 | 6,015.253482 |
| Equal-rate tie, ms/step | 6.273712193 | 6.274210272 |
| Mixed tie if plain is 6.519932732 | 6.257186044 | 6.257717594 |
| Plain tie if mixed is 6.480088699 | 2.817673006 | 2.826512625 |
| Uniform reduction on that reference pair | 3.222207% | 3.214523% |
| T4-years per extra ms of \(\delta\) | .780165 | .788045 |

Even eliminating the timed arithmetic entirely would leave
the disjoint charges above. Changing \(\delta\) from 0 to 5 ms
lowers the nominal tie from 6.273804073 to 6.273574373 ms and
the .99-density tie from 6.274302152 to 6.274072453 ms. This
range is a sensitivity, with no sampling interpretation.

## Independent controls

The [earlier internal credit](gfn_discovery_dot.py) after
the wait stress equals \(g=(331.257624833\ldots-141\cdot
.660279)/1000\) ms. Let \(e\) be the earlier .5 ms exit
stress plus its .032956050 ms address debit. Recompose the
original phase prices \(v_m,v_p\) into complete synthetic
rates \(v_m+(e-32g)/33\) and \(v_p+(e-31g)/32\). Each
extra exit loses one internal credit, incurs the exit debit
and loses 1 ms of reuse, so \(\delta=1+e+g\). The two rates
6.265297514260 / 6.305871769170 reproduce the protected costs
112,425.139668251 / 113,532.915011183 T4-years to within
\(10^{-40}\) year using unrounded prices. The check shares
the historical fee and supply inputs. It independently prices
the timed arithmetic and its exit correction.

For both densities, invert each phase with the other fixed at
\(t-.1,t,t+.1\) ms. A 1 ns/step change either way moves the
cost to the corresponding side of the limit. Two failure cases
show why the campaign needs separate phase rates.

* At \(m=t+.05,\ p=t-.1\), pooling in the pilot's 33:32
  proportions gives an apparent nominal margin of 404.963
  years. The actual model misses by 705.573 years. Reversing
  both offsets flips both decisions.
* At \(p=t-.2,\ m=m_*(p)+.0003\), pricing retries at the
  plain rate gives an apparent 18.793-year margin. Charging
  the slower mixed rate misses by 4.808 years.

Every reversal also holds at .99 density. These are synthetic
arithmetic controls. The next test is a matched device replay
of both phases, then independent confirmation with the external
protection path included. No elapsed savings are credited.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_middle_rates.py
~~~

The M4 run used .94 CPU / 1.05 elapsed seconds, peak RSS
79,691,776 bytes. No GPU, Colab allocation or new labels.
