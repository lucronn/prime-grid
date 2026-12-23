# Pricing the link between the primary calculation and the verifier

## Protocol · December 23, 2026

The [four-span device trial](gfn_family_shared_device.md) returned both
public plans and passed the arithmetic and restart controls. Final
comparison took 2.900 to 3.970 seconds including transfers. The campaign
still assumes 0.803926 ms per local equality and 0.917122 ms per
conversion from a different radix. Reprice both operations before
accepting any savings. Use the measured full scan, including its existing
host endpoint comparison, as a separate charge for positive excess.

Test a parallel conversion and equality check on d = 484 and 538. Use
the existing eleven signed fields plus parity and twelve canonical
ordinary fields. Require exact input bounds, all residue checks, a
negative wrap, zero testing, both signs and the exceptional residue −1.
A failed conversion invalidates its output. An unequal pair must still
raise an error if a later word is malformed. Check independently by GMP
and use Clang undefined-behavior checks on the host before any device
trial. Test the device source locally for both compilation passes.
Check actual resources including registers, local memory and spills.

Use at most one initial successful measurement on a free idle T4 with
the existing watchdog, zero balance, metering and release protocol.
Use public synthetic operands only. Each of eight scored rounds per
plan times eight calls per arm after warmup. Charge synchronous status
checking and allocation. For each plan take the median of rounded-up
nanoseconds per call, then the worse plan for conversion and the worst
of all equality, inequality and zero cases across both plans for
comparison. Repeat with maxima. Reject a missed arithmetic control,
altered source, unresolved assignment or an increase over the historical
bill at either stress or typical prices. Also compare with individual
verification at the same rates. Retain all previous protection charges.
Check the cost boundary independently. Short public fixtures cannot
by themselves qualify sustained performance, reliability or protected
end-to-end delivery. Keep 93,490.705158 conditional T4-years pending
those checks.

## Local preflight · December 23, 2026

The [host checks](gfn_family_link_host.cpp) passed all eight public
plans in the [table generator](gfn_family_link.py) under Clang's
undefined-behavior checks. Each plan included 104 conversions,
21,032 positions, 321 comparisons and rejection tests for 49
compact and 114 ordinary malformed cases. The final host run
used 10.68 CPU and 13.32 elapsed seconds, with 165,576,704 peak
resident bytes. The device fixture passed local SM75 syntax checks
on d = 484 and 538. The timed inequality changes all digits and a
separate control changes only the final one. Actual T4 resources,
timings and the protected history test are pending.

The [conversion and comparison](gfn_family_link.cuh) reconstruct each
digit from six centered CRT coefficients, check the signed integer
bound, then require consistency with every other field and compact
parity where applicable. For Q the product of the six primes, each
40-bit rounded reciprocal incurs at most half a unit in its last
place. The generator bounds the sum of the coefficient magnitudes by
2⁴⁰/200, so the error in the sum of the scaled fractions is below
1/400. A valid digit divided by Q has magnitude below 1/10,000.
Rounding therefore chooses its correct multiple of Q. On other
inputs the computed integer still agrees with the six residues
when their encodings are valid. The exact limb bounds and other
planes determine acceptance, even near a rounding boundary.

The [pricing replay](gfn_family_link_price.py) pins the earlier
closed report and adjusts conversions, comparisons and reserves
on both schedules. Its offline checks included 530 comparisons
with an independent arithmetic oracle. The projected prices remain
conditional pending direct device measurements.

## Device record and independent check plan · December 23, 2026

The T4 returned report `81ca77382c6ecc135d4b76951ab8996aaed8d6cce4ab44cd4983ff75a41b8474`
on attempt `aced2f33eb18412c98e6b2352e0298d1`. Both plans passed.
The predeclared pricing intervals give 255.330–255.331 T4-years of
matched savings using medians and 257.984–257.985 using maxima.

Before relying on that estimate, recover the timings from the two
archived transcripts by separate integer parsing. Rebuild each
verification charge by counting the operations. Reorder the
3,603,715 public candidates at the new prices, check opposite
deadline traversals, and require the nominal totals to fall within
all four prior price bounds. Compare at the three existing yields
and both incident rates, with the full existing independent-power
reserve as a further stress. Also take the higher of each booked
and measured maximum price. Calculate the extra cost per group
and the slowdown on the affected primary steps that would erase
the saving. This is a pricing and robustness check. The two trials
on public data do not establish sustained protected throughput.

## Measured device costs and the full ranking replay · December 23, 2026

The [driver](gfn_family_link_t4.py) pinned source manifest
`298db23370c8d67270a189aac6f064b9669628b5fce929e8acdf6950c0055a3c`.
Both plans converted and compared 2,097,152 digits, including the
negative wrap, exceptional −1, signs, zero, stale and malformed
inputs. The [receipt checker](gfn_family_link_receipt.py) rejected
177 mutations. The device used 256 threads per block and 1,024
shared bytes. Conversion used 64 registers and admitted four blocks
per SM. Comparison used 66 registers and admitted three. Neither
kernel spilled or needed stack or local storage.

The watchdog released the lease after 99.816 s. Compilation took
10.379 s and the trial took 49.981 s. Ten meter readings accompanied
an estimated 0.036599146 units and a closed bill of zero. The T4
reported 585–690 MHz at 37–40 °C during this short trial. Rates
below combine the [earlier scan](gfn_family_shared_device.md) and
the link measurement. Each cell is in nanoseconds per operation.

| Pricing rule | Square | Product | Conversion | Comparison |
| --- | ---: | ---: | ---: | ---: |
| Worst plan median | 6,167,882 | 8,671,253 | 1,547,306 | 2,092,330 |
| Worst recorded block per call | 6,224,648 | 8,757,298 | 1,734,849 | 2,342,257 |
| Higher of booked and maximum | 6,885,231 | 11,020,750 | 1,734,849 | 2,342,257 |

The [independent cost replay](gfn_family_link_replay.py) verified
both archives, recounted operation charges and used the greater of
25.725833174 s and the arithmetic tariff for each complete final
scan. It checked both directions of rank selection on 3,603,715
public jobs, repeated the historical 93,201.854887 grouped bill,
and passed the prior nominal interval checks. At median rates the
four individual checks cost 331.135908 s and the combined work
247.262664 s. The campaign also pays for additional jobs, recovery,
protected staging and proof. The nominal grouped plan uses 1,582,593
jobs and 3,189,459 retry grants at 50.0089133% modeled delivery.

| Nominal yield and incidents | Individual T4-years | Grouped T4-years | Matched saving | With all independent powers retained, total |
| --- | ---: | ---: | ---: | ---: |
| Medians | 93,392.028 | 93,136.697 | 255.331 | 93,143.718 |
| Maxima | 93,400.128 | 93,142.143 | 257.985 | 93,149.164 |
| Booked price floor | 93,499.463 | 93,208.676 | 290.788 | 93,215.697 |

The median matched reduction is 0.2734%, or 1.00274×. The
18 combinations of 100%, 99% and 95% relative yield, nominal
and 5% higher grouping incidents and the three price rows all
passed with the full independent reserve. The tightest margin
against the lower of the matched and historical bills is 187.301
T4-years at nominal yield, higher incidents and median prices.
That allows 50.470 extra seconds per four spans, or 0.22839%
of the cost of four times 1,048,476 primary steps. This denominator
includes every step after the first 100 in each grouped span.
At nominal incidents and median prices the limit is 66.911 s,
or 0.30279%. Any competing change to primary throughput or
staging must fit inside the same margin.

Reproduce offline with the two archived reports, the pinned Python
environment with google-colab-cli 0.8.1, and assertions enabled.
The [device verification](gfn_family_link_t4.py) takes
`--verify aced2f33eb18412c98e6b2352e0298d1`. Run
`python -B gfn_family_link_replay.py` for all 18 prices. The
standalone verification used 2.29 CPU / 5.90 wall seconds on
the M4. The final replay used 26.96 CPU / 37.79 wall seconds
and 460,095,488 peak resident bytes. The online driver used
16.10 CPU / 112.18 wall seconds. Development runs were additional.

Keep 93,490.705158 conditional T4-years pending sustained timing of
protected primary work, staged verification and recovery under load.
The current evidence prices short synthetic checks.
