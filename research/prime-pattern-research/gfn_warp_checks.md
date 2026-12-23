# Two weighted verification rows at the warp-exchange rates

## Protocol · December 21, 2026

The available [two-row scheduler](gfn_rectangular_buffers.md)
has separate arithmetic checks and bounded storage. The
[warp timing](gfn_warp_exchange.md#projection-at-equal-discovery-odds)
has its own measured rates. Test their price together,
conditional on sustaining both schedules and the original
incident assumptions. The earlier rectangular projection
used different quotas and external boundary charges.

An independent calculation suggests about 141 T4-years
of nominal slack against the published projection. It
also identified a timing-accounting confound. Test that
estimate and require a positive saving against a retuned
geometric check as well. Use the following controls.

* Keep the two existing powered lists, rates, retry counts,
  proof and audit paths from [the campaign calculator](gfn_inverse_price.py).
  Reproduce the two published geometric totals first.
  Compare exact draws and exports, actual valuation bounds
  and the best geometric cache widths for the original
  two rows. Optimize independently on mixed and plain
  spans and compare the original split cap to the combined
  retry cap. Also compute a lower bound outside the scanned
  widths. Favor the geometric control in any ambiguous fees.
* Keep the existing shifted widths 1986 and 2049 with
  radix 17. Recheck the correction support, charged operations,
  storage and terminal adjustments. Use the old two tails.
  Look for a counterexample to monotonicity of the charge
  for shorter lists. Include all external boundary fees
  in the comparison. Report margins against sustained
  overhead in the main loop and against verification
  overruns. Spend only local offline CPU time.
* Treat every derived price as conditional until a joint
  run measures sustained performance. No training, selection
  change or extra success probability is proposed.

## What changes at the original quotas

Consider the [shift-four population](gfn_shift_four.md)
\(N=B_0^L+1,\ B_0=16xy=2^{4+a}d,\ L=2^{23}\), d odd,
\(0\le a\le6\). The [paired screen](gfn_sign_pairs.md#repricing-after-the-44-bit-census)
has 3,271,642 measured 44-bit survivors from the first
3.6 million 40-bit survivors. Its conditional 79-bit
admission list and 83-bit paid cap, the hazard model,
supply and dependence bounds, confidence debits and
recovery assumptions enter through the [campaign replay](gfn_inverse_price.py).
Price the two phase rates as printed to nine decimal
places, 6.323952336 and 5.984668026 ms. One draw costs
23.203218 ms and one export 7.853344 ms. These starting
prices reproduce both [warp projections](gfn_warp_exchange.md#projection-at-equal-discovery-odds)
to the published .001 T4-year precision.

Each of the first 316 intervals has \(S=2^{20}\)
steps. There are at most two subsequent plain tails.
For a charge of m mixed and \(316-m\) plain spans,
count any crossing interval as mixed. The mixed prefix
has at most \(333192839-1-(4+a)L\) steps. Division by
the [retained proof powers and the additional correction](gfn_rectangular_checks.md#restoring-the-original-prime-decision)
only shortens it. Since \(L=8S\), rounding up gives
\(m\le286-8a\). In the inherited budget the bound was
310 mixed plus six plain and the maximum 683 draws
plus 684 exports on every interval.

The [conditioned discounts](gfn_progression_budget.py)
already bound the sum of \(3+a\) below by the field
called low. At paid cap J set \(E=\mathrm{low}-3J\).
Use \(286J-8E\) mixed and \(30J+8E\) pure intervals.
All four repriced schedules charge more for mixed spans.
The same list and the same event certify the two discounts
on phase steps and check costs. No independent gain is
assumed.

| Density scale | Intended | Paid cap J | Retry starts | E | Mixed | Plain |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1,653,856 | 1,578,477 | 3,144,414 | 1,615,998 | 438,516,438 | 60,282,294 |
| .99 | 1,670,641 | 1,594,479 | 3,176,214 | 1,664,004 | 442,708,962 | 61,146,402 |

A shorter list cannot cost more in this model. The
width credit increases by at most 742,662 steps per
new job and the block credit by at most eight, of
which at most five contribute to E. Even discarding
all plain steps and all overhead, the incremental
mixed charge on \(324804230-742662-8L\) steps exceeds
40 times the difference of mixed and plain check prices.
The script verifies this for each schedule. The earlier
2,300-job allowance for a minimum of two virtual discounts
belongs to a different quota calculation. The present
one has explicit increasing bounds for every list size.

## Optimizing the matched control

Use the [two geometric equations](gfn_discovery.md#two-intact-equations-or-one-good-equation)
with common spacing w after a first transition of width
\(f=S-nw,\ n=\lfloor(S-1)/w\rfloor\). Odd widths
are valid for these two rows. Charge each square and
product at 6.885231 and 11.020750 ms, each conversion
and comparison at .917122 and .803926 ms. Include
10 seconds of administration, \(n+2\) conversions,
three comparisons, a spare product and the full cost
of \(n+1\) draws and \(n+2\) exports. Give the geometric
control free copies and unrestricted clean cache lengths.

For row \(i=0,1\), take the top correction bit t from
[all saturated chunks](gfn_joint_rows.py) in a mixed
interval and \(t=-1\) otherwise. A cache of c ones for
\(1\le c\le w-i\) gives leading position
\(h=\max(f+in,w-c)\). With
\(w-i=qc+r,\ 0\le r<c\), the scan and cache use
\[
 c-1+\max(h,t)\quad\text{squares},\qquad
 \lfloor\log_2 c\rfloor+\operatorname{popcount}(c)-1+
 q+r+{\bf1}_{t\ge h}\quad\text{products}.
\]
The seed insertion and initialization cancel except
when the leading factor is the base three. The
accumulators cost another \(n-1\) squares and \(2(n-1)\)
products in total. A smaller c having no greater
base product count dominates a larger one, since
the square count and final indicator cannot fall as
c increases. Extend the cached search beyond 2,047
where needed. The two row prices can be minimized
separately at each width.

The 684-export cap forces \(w\ge1536\). The [integer
search](gfn_warp_checks.py) checks 1,536 through 3,499.
For all larger w the following lower bound in seconds
is increasing and exceeds 76.349386 s at 3,500.
Here s, p, v, d and e are the square, product, conversion,
draw and export prices in seconds.
\[
 10+(2w-3)s-p+(S/w-1)(s+2p+v+d+e).
\]
Indeed each row needs at least \(w-1\) squares, and
\(n\ge S/w-1\). Dropping cache products and fixed
boundary terms gives the displayed bound. Its derivative
is positive at 3,500 and increases. It exceeds both
winning prices even under the more restrictive cap.
This establishes the minima **within this scan design**
for the fixed rates.

Try both a separate 58.055970836 s cap on loaded wide
work and a combined cap allowing any split of that plus
21.219485190 s of boundary fees. The latter is available
because each retry already pays for both at a 5% premium.
Every row below fits that combined ceiling. The three
geometric controls also use the same original exponent,
tails, retry policy and terminal test.

| Check and phase | Width | Cache lengths | Squares | Products incl. copies | Exports | Loaded s | With boundaries s |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| Original mixed | 1584 | inherited | 4595 | 1403 | 663 | 57.710212359 | 78.277509747 |
| Original plain | 1537 | inherited | 3753 | 1388 | 684 | 51.766796169 | 72.986281359 |
| Separate mixed | 1873 | 48, 48 | 4966 | 1210 | 561 | 58.044081866 | 75.443609930 |
| Combined mixed | 2241 | 64, 64 | 5549 | 1018 | 469 | 59.857812315 | 74.400136675 |
| Both retuned plain | 2113 | 1056, 1056 | 4719 | 1018 | 498 | 54.169667123 | 69.612631781 |
| Weighted mixed | 1986 | 64, 64 | 4178 | 1185 | 529 | 53.313653184 | 69.719371264 |
| Weighted plain | 2049 | 512, 512 | 4128 | 1108 | 513 | 52.106119932 | 68.014933020 |

### Terminal and storage charges

For the last two rows use the [shifted schedule](gfn_rectangular_stream.md#moving-one-bit-to-a-level-boundary)
at radix 17. Include another second of administration
and charge 32 and 38 copies at the full product rate.
The [host scheduler](gfn_rectangular_buffers.md#whole-image-aliases)
needs 2,496 MiB on the wide side plus the primary
engine, witness and draw storage, metadata and external
checkpoints. The 66-limb words cover both schedules.
The selected pair gives 528 distinct columns, 139,128
nonzero pair determinants, at most 37 bits and dyadic
level 31. All 667 eligible odd primes passed the
support check. Here the 46-bit correction allowance
alone covers every determinant.

Apply the [terminal correction](gfn_rectangular_checks.md#equal-odds-cost-transfer)
to the three copies and retain the independent exact
replay path. Reserve 413 squares and 413 products plus
conversion, comparison and ten seconds **per copy**.
Adding 60 seconds per job gives 112.190673603 s.
The extra reserve for 12,000 terminal retries at 5%
and 41 recovery plus 164 independent paths at 10%
is 1,438,901.4842952765 s. Charge two microseconds
per initial job for rounding on every transfer. Keep
the original geometric tail checks throughout. The
remaining 842,003 or more plain steps clear all dyadic
errors permitted by the [two-row proof](gfn_rectangular_stream.md#error-bound-with-larger-determinants).
The trusted schedule, conditional incident law and
separate mutable states for both rows are necessary.

## Conditional comparison at equal odds

Let m and p be the two per-span prices with boundaries
and \(F=24906.123928344\) seconds the inherited budget
on the first 316 spans. The saving in seconds before
the extra terminal charges is
\[
         J(F-286m-30p-.000002)+8E(m-p).
\]
Deduct the per-job and fixed terminal charges only for
the weighted rows. Each starting estimate includes the
old retries, proof, confirmation, audits and screening.

| Scenario | Nominal T4-years | At .99 density |
| --- | ---: | ---: |
| Published projection | 110,002.951 | 111,097.320 |
| Original checks, actual counts and fees | 109,984.318 | 111,078.456 |
| Best geometric, separate caps | 109,938.495 | 111,032.164 |
| Best geometric, combined cap | 109,923.995 | 111,017.525 |
| Two weighted rows | **109,861.558** | **110,954.479** |

The nominal total consists of 107,004.962 initial,
1,162.898 retry, 119.171 fixed and 1,574.526 screening
T4-years. Modeled success is .500087958319 and
.500088064753 respectively. The nominal saving against
the published rate projection is **141.393 T4-years,
.128536%, 1.001287×**. Of this, 18.632 comes from
counting the original intervals and boundaries more
closely. Against the retuned combined geometric check
the weighted method saves **62.437 years, .056801%,
1.000568×**. At .99 density the corresponding reductions
are 142.841 years (.128573%, 1.001287×) and 63.046
years (.056789%, 1.000568×). An independent integer
calculation reproduced both differences within .000001
year, including a separate width search through 2,600.

Dividing the nominal savings by \(316J+1.05R\), R the
number of retries, gives 8.887 seconds per affected span
against the published projection and 3.924 against the
retuned control. Spread over every step these are
**8.475 and 3.742 microseconds**. Even a .06% slowdown
of the mixed primary arithmetic is about 3.79 microseconds
per affected step. Common rate changes affect both
arms, while a differential slowdown can absorb the saving.

Neither a joint device timing nor a measured incident
rate on this layout exists. Keep the published projection
as the device-informed comparison. No primality tests,
enrichment or new qualifying discoveries were obtained.
The next measurement would need a matched full-width
mixed span with all checks resident, a pure span, recovery
controls and sustained power rates. Measure the marginal
overhead before attributing any saving to the new schedule.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_warp_checks.py
~~~

One reduced readout and two complete offline M4 runs
took 4.93 CPU and 5.37 elapsed seconds, peak RSS
84,033,536 bytes. The final one-thread run took 1.97
CPU and 2.19 elapsed seconds. Independent controls
reported 7.98 CPU and 8.18 wall seconds, peak RSS
75,104,256 bytes. No GPU or cloud usage for this study.
