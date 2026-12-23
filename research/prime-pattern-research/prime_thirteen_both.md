# Can matching two 13-row lines pick a 100-million-digit prime?

## Protocol before scoring · December 23, 2026

Use the same displacement 30,030 on both lines. For each prime
exponent p, inspect positions −6 through +6 except the center.
The first twelve flags say whether the numbers around p are
prime. The other twelve say whether the numbers around
N = 2^p − 1 avoid all prime divisors through 43. They do not
decide the primality of those neighbors. The two sets can be
computed before testing N. Require the template and candidate to
have the same p modulo four. Score a match by the number of
identical flags, including blanks. For a single nomination prefer
the smallest exponent among the highest scores.

### Replay on known prime discoveries

Use the [earlier split](prime_thirteen_pixel_forecast.md#follow-up-protocol-before-comparing-discovery-neighborhoods)
with eight known reports from 500,000 to below 19 million.
In each residue use only its **largest** reported exponent in
that interval as the template. Leave the next million unused.
Test on 20 million to below 84 million, keeping every prime
exponent clearing the existing k = 16 screen. This is a
retrospective comparison on twelve previously studied discoveries.
The templates cannot depend on those outcomes.

* Compare identical flags on both lines with just the first
  line, just the second line, uniform selection, and direct
  screening through k = 32. Use a quarter of each million ×
  residue, averaging ties. Report discoveries per p² log₂ p
  work relative to uniform. Use the earlier exact upper tail
  for uniform report locations within winning groups and the
  whole-million bootstrap with 19,999 draws and seed 2026122361.
  Require a tail below .025, ≥1.05× uniform, a lower 95% endpoint
  above one and higher yield than all controls for follow-up.
  Report the first discovery rank under the single nomination
  rule separately in each residue, and how many candidates had
  a higher score or tied it. Check a shuffled control by drawing
  one location per winning group 19,999 times, seed 2026122362.
  This tests enrichment on the known reports, with a fixed
  split and no retuning. It does not model the whole search cost.

### Exact copies among prize-sized exponents

* Use the [pinned streams](prime_thirteen_coverage.md#reproduction)
  of 5,107,068 exponents from 333 million to below 450 million
  clearing k = 32. Allow all 21 known templates above 500,000
  for this separate check. Require exact agreement on both
  lines and the residue. Count passes through k = 128 and verify
  every recorded rejection among these copies by modular powering.
  Leave passes unresolved. Compare at identical quotas within
  each million and residue with uniform draws, draws among
  exponent-only matches, and direct screening through k = 64.
  Also compare at fixed p modulo 4,620 and 27,720. The latter
  determines every second-line flag. Within each million and
  exponent signature compare with random choices from that
  signature, to isolate any increment from the second line.
  Report whole-million bootstrap intervals, seed 2026122363.
  This endpoint can only indicate earlier exclusion of composites.
* For one concrete forecast take p = 136,279,841 as the model.
  Use the December 19 unassigned inventory in the above interval
  with the same residue modulo four. Apply the single nomination
  rule, verify the winning match independently and look up its
  public status only after fixing the choice. Use the project
  model for its generic odds at the reported trial depth. Give
  no probability bonus for the match. The example illustrates
  what the rule would choose regardless of the replay result.

Use the existing public data on one low-priority CPU thread.
Leave reserved outcomes sealed and spend zero GPU time.

### Follow-up after the nomination

The best score in the snapshot was 23 out of 24, achieved twice.
Reconstruct this nomination separately and count all scores at
least this high in the larger k = 32 pool with the same residue
as 136,279,841. For the first twelve in increasing exponent
order, check public PrimeNet status and verify any published
divisors. These cases were selected after seeing the score.
They can disprove a guarantee but cannot measure enrichment.
Independently check the 309 exact two-line copies of the 21
reports and the earlier historical ranking by reconstructing
the positions using the archived prime list. Use the same
public outcomes and just one low-priority CPU thread.

## The six closest matches

The rule nominated **2^437086193 − 1**, which has 131,576,055
digits. Two of 1,180,697 eligible entries in the December 19
inventory scored 23/24, and the smaller exponent won the tie.
Both had trial factoring through 2^76 and open primality status
on December 23. The [project heuristic](mersenne.py#L87)
at this depth is 75/(γp), with γ the Euler–Mascheroni constant.
It gives about one in 3,363,907 for the first and one in
3,446,377 for the second. These are generic estimates at the
stated sizes and trial depths. The replay supports no increase.

Across the broader set of 2,601,341 exponents in the same
residue class as the template that passed k = 32, six tied at
23. Four are proven composites. The table gives all six in
order. Each position is measured from the center in steps of
30,030. An entry marked N compares the small-divisor flags
even when the primality of both neighboring values is unknown.

| Exponent and public record | One different position | Verified divisors or status on December 23 |
| ---: | --- | --- |
| [370,042,601](https://www.mersenne.org/M370042601) | p at −6 | 895,665,173,079,239 |
| [380,785,297](https://www.mersenne.org/M380785297) | N at −5 | 207,214,219,780,273 and 755,519,915,630,671 |
| [422,465,873](https://www.mersenne.org/M422465873) | N at −4 | 18,810,396,921,929,759 |
| [430,981,393](https://www.mersenne.org/M430981393) | N at −5 | 1,273,722,408,872,201 and 209,035,608,901,096,337 |
| [437,086,193](https://www.mersenne.org/M437086193) | p at −2 | Primality untested |
| [447,801,889](https://www.mersenne.org/M447801889) | N at −5 | Primality untested |

In particular, **447,801,889 has exactly the same 24 flags
as two proved composites**. Each flag is 1 for a prime
neighbor of p or a neighbor of N that clears the screen.

~~~text
offset / 30,030   −6 −5 −4 −3 −2 −1 +1 +2 +3 +4 +5 +6
p = 136,279,841    1  1  1  1  0  1  0  0  0  0  0  1
p = 437,086,193    1  1  1  1  1  1  0  0  0  0  0  1
N at either p      1  0  0  1  1  1  0  0  1  1  1  1
~~~

All six reported divisors satisfy 1 < q < 2^p − 1 and
2^p ≡ 1 modulo q by both Python and FLINT. Changing q by two
breaks each equality. The four exclusions illustrate why the
score cannot certify a prime. They give no empirical success
rate for the other two. The original inventory specifically
selected candidates that had escaped known exclusions.

## Replay results

Among 3,165,379 historical candidates the rule retained **2.796
of 12 discoveries** on average over boundary ties. A random
quarter expects three. The exact upper tail under independent
uniform placements in the winning groups was .532213.
In 19,999 shuffles, 10,658 reached this yield. Intervals below
describe resampling whole millions on the same reports.

| Rule | Discoveries | Discoveries per work relative to uniform | 95% interval |
| --- | ---: | ---: | ---: |
| Uniform | 3.000 | 1 | |
| Both lines | 2.796 | 0.932 | 0.092–1.918 |
| Exponent only | 3.299 | 1.100 | 0.133–2.181 |
| Mersenne value only | 1.718 | 0.573 | 0.075–1.336 |
| Direct through k = 32 | 3.086 | 1.029 | 1.027–1.030 |

The first discovery in each queue was far down the list even
allowing the most favorable ordering of ties. The last column
uses the specified smaller-exponent tiebreak.

| Earlier template | Pool | First choice | First actual discovery | Strictly ahead | Tied | Rank |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 13,466,917 | 1,612,223 | 22,365,037 | 77,232,917 | 46,569 | 79,781 | 118,021 |
| 1,257,787 | 1,553,156 | 26,952,379 | 20,996,011 | 25,809 | 48,271 | 26,599 |

## Exact copies at prize size

Among all 5,107,068 prize-sized candidates after k = 32, the
exponent flags and residue matched one of 21 known reports
39,866 times. Requiring both lines reduced this to **309**
exact matches to 15 distinct reports. Thirteen had verified
divisors through k = 128. For example, p = 340,509,929 matched
the known prime exponent 3,021,377 on all 24 flags and the
residue. Yet 86,489,521,967 divides its 102,503,703-digit
Mersenne number.

The other 296 cleared that early screen. Use each million's
matching quota in the stated groups. Every 95% interval for
the ratio of 296 passes to a control includes one.

| Selection within each million | Expected passes | Two-line / control | 95% interval |
| --- | ---: | ---: | ---: |
| Random at fixed p mod 4 | 292.31 | 1.0126 | 0.9893–1.0337 |
| Random exponent matches at fixed p mod 4 | 292.71 | 1.0112 | 0.9874–1.0331 |
| Direct through 64 at fixed p mod 4 | 300.85 | 0.9839 | 0.9612–1.0044 |
| Random at fixed p mod 4,620 | 292.35 | 1.0125 | 0.9893–1.0337 |
| Random at fixed p mod 27,720 | 292.31 | 1.0126 | 0.9905–1.0334 |
| Random within each exact exponent signature | 294.28 | 1.0059 | 0.9835–1.0262 |

At fixed p modulo 27,720 the N flags are constant because the
orders of two at the odd screening primes divide 27,720.
At fixed exponent signature the comparison measures how much
those N flags add. The observed difference was fewer than
two early passes. This score fails the historical discovery
criterion and earns zero campaign savings.

## Reproduction

Use the [pinned Python environment](prime_thirteen_survival.md#reproduction)
and set coverage to the directory containing the
[verified streams](prime_thirteen_coverage.md#reproduction).
Both scripts also accept the original snapshot directory
via the --archive option.

~~~sh
run13 prime_thirteen_both.py "$coverage"
run13 prime_thirteen_both_check.py "$coverage"
~~~

The [first pass](prime_thirteen_both.py) used segmented sieves
and a periodic table. The [second pass](prime_thirteen_both_check.py)
used membership in the archived prime list with FLINT at the
outer edges, powers of two modulo the product of the primes
from 17 through 43 and a full sort. Both matched the historical ranks,
tie-averaged hit count, exact copies, rejection count, and
nomination. On one low-priority Apple M4 thread these runs
used 3.41 and 3.26 CPU seconds with peaks of 535,035,904 and
469,221,376 resident bytes. Development checks added about
5.5 CPU seconds. No GPU or Colab allocation and no full-sized
primality tests.
