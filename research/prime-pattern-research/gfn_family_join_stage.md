# Which part of a mixed square can change the cost of the search?

## Protocol fixed before timing · December 24, 2026

The [warmed comparison](gfn_family_join_warm.md) gives a required
4.14–5.36% reduction in mixed-step time for 5% modeled campaign
savings across its four scenarios. The target varies with the screen price
and assumed yield. The [wider layers](gfn_family_four_sign_passes.md)
saved array accesses but cost more time. Measure the GPU time available
to save in each part of the existing implementation.

Use the earlier 100,042,392-digit composite with radix
$4(596303557241)^4$ and the same 6,365-bit d=484 control script.
Only this specific trajectory has the [independent ordinary
reference](gfn_family_join_warm.txt). Check its manifest, bit script,
fields, scaling, starting witness, log and five pairs of canonical
digests before use. Recheck the small ordinary ring against five GMP
powers. Retain the K startup and fault controls, both linked dispatch
tables and all 14 kernel pins. Skip the 275-second ordinary preheat.
This experiment measures a short shared script. The actual B proof
script differs.

* Each of eight draws supplies two visits to the same restored B state.
  Use B for the original worker and J for the same launches with timing
  marks. Use order BJ JB JB BJ BJ JB JB BJ. Check all 16 saved outputs
  and both starting images against the archived digests. Only the
  second ordinary output at each offset feeds the next offset.
* Use one opening column launch, 1,584 middle transforms, 1,583
  cooperative launches and one inverse and carry exit apiece. Each
  cooperative launch combines inverse columns, carry and the following
  forward columns. Group these launches by multiplier 1 or 3. The four
  spans have 800, 812, 801 and 800 threes and all end with multiplier 1.
  Reuse preallocated events on the default stream. Synchronize once at
  the end and read the events outside the timer. Require the six groups
  to sum to the outer GPU time within 0.02 ms.
* Exclude pairs 0 and 1 as warmup. Report ratios of pooled elapsed
  times, by order and by interval. Include both GPU and host clocks and
  complete boundary costs. Flag any scored reading below 74 °C, over
  2% half-to-half drift on either clock or over 1% absolute instrumented
  difference pooled or by order. Flagged results guide profiling only.
  Keep all pairs and all temperatures in the recording.
* Report middle and combined cooperative shares and their variation.
  Divide each target by each share for the reduction required if only
  that stage changes. Estimate the effect of making every triple
  pipeline as cheap as a single at the observed rates. The multiplier
  sequence is prescribed by the exponent. This hypothetical calculation
  tests whether reducing the extra cost could matter.
* Use one low-priority local process and one supervised zero-balance
  T4 request with automatic release and a 420-second work window. Keep
  the working estimate and all candidate labels fixed. A campaign
  saving needs a sustained independent test of a faster implementation
  with the actual workloads and matched proof, retry and delivery costs.

### Full script comparison specified before reading the timings

In the [21 released fixtures](gfn_family_four_connected.md), the
highest power of two dividing z determines the count of trailing
plain squarings. Check a separate effect. At fixed mixed length,
does the fraction of 1 bits vary enough to justify looking for cheap
scripts? Keep these fixtures distinct from the composite control.

Start with the balanced B control. If materializing the odd part of
its full exponent takes under 10 CPU seconds and the process stays
below 500 MiB, repeat for the middle z at each of the seven
valuations. For each input compare the high million bits with the
outward-rounded calculation, check the low million by independent
modular arithmetic and count all ones twice. Check the identity
$EW = 1 \pmod{2^{25}}$ for the odd part E. Record the fraction of
ones among mixed steps, excluding the leading bit. Compare with
the first $2^{20}$ steps. No search over z or proof of primality is
needed for this diagnostic.

Use the extremes among the seven ordinary fixtures for an optimistic
comparison. Exchange the highest and lowest observed triple densities
at equal mixed length. Price each step as the measured middle plus
the corresponding pipeline, ignoring all other costs and order effects.
Also bound the possible fractional saving for **any** common
nonnegative rates for singles and triples. Evaluate this on this
finite set only. If even the rate-independent bound misses 1%, retire
ordering these fixtures by weight as a source of substantial gains.
Leave the opening and two closing launches per slice and any correlation with
unseen primality outcomes outside the comparison.

## Full exponent results

The candidate is $C^N+1$ with $N=2^{21}$ and $C=4z^4$.
Write $z=2^a u$ with u odd. For each distinct prime dividing u take
its least power at least $2^{37}$ and let W be their product. The
[order proof](gfn_family_four_twist.md#proof-and-pricing) starts with
the exponent

$$
C^N/(2W)=E\cdot 2^{(2+4a)N-1}, \qquad E=u^{2^{23}}/W.
$$

For these inputs W divides $u^{16}$. Squaring any odd u gives
1 modulo 8 and each further square gains at least one power of two
in the difference from 1. Hence $WE\equiv1\pmod{2^{25}}$. Knowing
W fixes 25 low bits of E. The power of two outside E accounts for
the plain suffix of 4.19 to 54.53 million steps, a cost already
tracked by [valuation class](gfn_family_four_even_census.md).
A 1 bit after the leading bit of E calls for a square followed by
multiplication by 3. A 0 bit calls for a square alone.

The [full script check](gfn_family_join_stage_bits.py) constructed
the exponent for each case and counted all its bits. The mixed
column excludes the leading bit. First span covers the next
1,048,576 bits. Each row is the median z at that valuation in the
sorted list of 4,093,353 survivors through 40 bits.

| z | a | Plain | Mixed | Triples | First span | Whole mixed part |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 614396725355 | 0 | 4,194,303 | 328,500,793 | 164,240,146 | 49.98446% | 49.99688% |
| 614431186138 | 1 | 12,582,911 | 320,112,898 | 160,054,962 | 49.96157% | 49.99954% |
| 614389610860 | 2 | 20,971,519 | 311,723,477 | 155,872,277 | 50.08011% | 50.00338% |
| 614451429800 | 3 | 29,360,127 | 303,336,091 | 151,688,396 | 49.89548% | 50.00671% |
| 614430334768 | 4 | 37,748,735 | 294,947,142 | 147,480,002 | 49.99447% | 50.00218% |
| 614456045920 | 5 | 46,137,343 | 286,558,996 | 143,278,677 | 50.02146% | 49.99971% |
| 614621339200 | 6 | 54,525,951 | 278,173,652 | 139,066,165 | 49.96700% | 49.99257% |

The prefix with the lowest triple density, at a=3, has the highest
density over the full mixed script. The difference between its two
readings is .111232 percentage points. For the separate B composite
there are 164,075,605 triples in 328,139,056 mixed steps and 524,141
triples in its first span. These counts use B's own proof exponent.
The device comparison uses the archived control bits.

### A price bound independent of the hardware

Let $l,h$ denote the lowest and highest triple fractions. At fixed
length, write the average cost of a mixed step as
$f(x)=(1-x)A+xB$ for common nonnegative rates A and B, at least
one positive. The ratio $f(l)/f(h)$ is a weighted average of
$(1-l)/(1-h)$ and $l/h$ with weights proportional to $(1-h)A$
and $hB$. Swapping the endpoints handles the opposite ordering.
Since f is affine, any two of the seven densities give at most

$$
\max\{(h-l)/h,\ (h-l)/(1-l)\}
$$

in relative savings. Using only the first spans gives **.368672%**.
All mixed bits give **.028269%**, even if one kind of step were free.
This rules out a 1% improvement from reordering these seven by density
alone under the model. It leaves open different prices for runs of
consecutive bits, other inputs and different proof methods. The seven
are deterministic examples, with no new prime labels.

For all eight scripts, high bits agreed with integer enclosures and
directed MPFR, low bits with reduction modulo $2^{1048576}W$ before
division by W. GMP and Python bit counts agreed. A separate calculation
factored u by trial division, built $u^{16}/W$ first and multiplied
by $(u^{16})^{2^{19}-1}$. All eight little-endian digests, lengths
and counts agreed. Both full-size calculations used GMP.

## GPU results

The [paired worker](gfn_family_join_stage.py) passed both sets
of 24 fault injections and matched the 18 saved endpoint checks.
Its launch loop copies the existing host code and puts an event at
every internal boundary. The [timer](gfn_family_join_stage.cuh)
uses 3,169 such events between the two original outer events.
The maximum discrepancy between the summed groups and their
outer timer was .000243 ms over all eight visits. An independent
host check of the timer injected durations of 1, 2, 4, 8, 16 and
32 units in the six groups. All 25,360 synthetic intervals
accumulated in the intended groups.

The [recording](gfn_family_join_stage.txt) includes both warmup
pairs. On the six scored pairs B took 30,839.526368 GPU ms and
J took 30,847.074218 GPU ms, each for 9,504 steps. The inclusive
column charges the draw, refresh, publication and restore times in
addition to the host interval. Reading the event array and printing
the results took place outside these intervals.

| J time divided by B time | GPU | Host | Inclusive |
| --- | ---: | ---: | ---: |
| Pooled | 1.000245 | 1.000239 | 1.000276 |
| B first | 1.010109 | 1.010099 | 1.010163 |
| J first | .990520 | .990519 | .990530 |
| At offset 1,613 | 1.002167 | 1.002150 | 1.002217 |
| At offset 3,197 | 1.000367 | 1.000368 | 1.000366 |
| At offset 4,781 | .998360 | .998360 | .998405 |

**All three stability flags fired.** Scored readings were
720–1,230 MHz and 50–65 °C. Between halves B slowed by 7.28%
and J by 6.05% on both clocks. With B first, J took 1.011%
longer on the GPU. With J first it took .948% less. The pooled
difference of .0245% cannot separate event overhead and device
drift. The short test gives a profile during warmup.

| Timed group | Scored launches | Share of J | Range across visits |
| --- | ---: | ---: | ---: |
| Middle transform | 9,504 | 34.5700% | 34.4718–34.7225% |
| Inverse columns, carry and next forward columns | 9,498 | 65.3773% | 65.2222–65.4770% |
| Opening, final inverse and exit | 18 | .0527% | |

A **6.33–8.20%** reduction in time for the cooperative group alone
would give the 4.14–5.36% mixed-step reduction sought for a modeled
5% campaign gain if the shares and other costs hold. Changing the
middle alone requires **11.98–15.50%**. These shares include
the adjacent event boundaries. The 65.38% includes both column
transforms. The contribution of carry by itself is unresolved.

### Multiplier costs

The cooperative launches averaged 2.124156 ms on 4,672 singles
and 2.122449 ms on 4,826 triples. Equating the triple price to
the single price increases pooled GPU time by .02670% in this
calculation. The seven full scripts give only **.000007434%**
illustrative cost spread due to weight alone at those rates.

As a follow-up, compare the multipliers within each visit to
reduce the effect of different bit counts during warmup. The triple
premium varied from −.165% to +.054%, changing sign three times.
Within a visit, add the same per-step middle time to each rate.
Even the hypothetical difference between all triples and all
singles then reaches only .10804% of the higher price at most.
This extrapolation assumes linear costs independent of sequence.
The observations give no reliable cost advantage to either multiplier.

## Decision for the search

The [four-direction predictor](prime_thirteen_four_fresh.md) found
4,379 primes versus 4,354.41 expected in its top tenth. Its one-sided
p-value was .34685 on smaller powers. The [earlier neighbor experiment](prime_thirteen_survival.md)
found 3,504 versus 3,503.85 expected while a deeper direct screen
found 4,335 at the same 42,575 slots. These compare outcomes on
small numbers. The new full scripts measure work on real target
sizes. Neither observation supports raising any target's probability.

A [Miller replay](mersenne_miller_depth.md) again agreed for
17,140 base and exponent pairs. Even granting GRH, the cutoff on
base values is about 1.06 × 10¹⁷ for 100 million digits. For the
earlier exponent 334,424,399 a shifted check at one ordinary unit
base takes 334,424,398 squarings. Lucas–Lehmer takes 334,424,397.
The known divisor 17,055,644,349,001 already excludes that input.

Retire prefix-weight ranking on this sample. The next comparison
should hold the middle transform fixed and measure changes inside
the combined column and carry work with the same endpoint checks.
A warmed comparison on both actual proof scripts is needed before
adjusting the [campaign estimate](gfn_family_join_warm.md).
Keep **93,490.705158 conditional T4-years** at the modeled
discovery and delivery target of .500089126765061. The [EFF
award](https://www.eff.org/awards/coop) still lists $150,000 at
100 million digits. The [rules](https://www.eff.org/awards/coop/rules)
require a deterministic, reproducible proof and publication
before a claim. Checked December 24, 2026.

## Reproduction and resources

Use the [pinned packages](gfn_direct_sass.md#reproduction) with
google-colab-cli 0.8.1, the Clang preflight and the [40-bit
inventory](gfn_family_four_even_census.md#replay). These are
offline calls. The [reference check](gfn_family_join_stage_control.py)
pins the earlier source and log. The [reader](gfn_family_join_stage_score.py)
validates all 82 new trial lines and rejected 122 damaged logs.

~~~sh
nice -n 19 python -B gfn_family_join_stage.py
nice -n 19 python -B gfn_family_join_stage_score.py gfn_family_join_stage.txt
nice -n 19 python -B gfn_family_join_stage_bits.py
nice -n 19 python -B gfn_family_join_stage_bits.py live.bin --trial gfn_family_join_stage.txt
nice -n 19 python -B mersenne_miller_depth.py
~~~

* Source manifest SHA-256 `ef79df39fdbaced697ad2faa4969ed2c78185a778f7050b463d626a51129f161`
* Archived report SHA-256 `329c77061f033a33cce45fb2ebe645f3dc2283ba12018c7254ee5d1df3810db8`
* Public recording SHA-256 `a5f5529b36732c98ea10dea9628982066999750d257440ee625a1f5ab86abd37`

The source package was 146,672 bytes. Verification included all
14 kernel instruction hashes and constants, both dispatch tables,
the source set, the compiler command and the release meter. The
T4 took 28.319 s to build and 121.505 s for the trial. The report
arrived after 161.762 s. Release took place at 162.260 s with 40
meter checks, .059495 estimated CU and zero metered CU. A separate
query returned zero assignments, rate and balance.

| One low-priority M4 process | CPU s | Wall s | Peak resident bytes |
| --- | ---: | ---: | ---: |
| Local preflight | 9.90 | 11.56 | 207,093,760 |
| Request including preflight and release | 24.74 | 173.99 | 206,274,560 |
| Separate archive check | 1.62 | 1.88 | 97,337,344 |
| B control exponent | 2.11 | 2.27 | 366,198,784 |
| Seven full exponents | 8.06 | 8.20 | 400,506,880 |
| Separate reconstruction of eight exponents | 7.08 | 7.32 | 399,081,472 |
| Seven with the timing log | 8.23 | 8.58 | 401,063,936 |

Development, the small Miller replay and public replays are extra.
