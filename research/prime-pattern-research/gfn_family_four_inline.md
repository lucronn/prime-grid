# An exact first tag and a bitmap over the remaining links

## Protocol before the frozen tag replay · December 24, 2026

The [three-bit filter](gfn_family_four_filter.md) gives 20
unused bits in each 32-bit list head. The rounded tag inside
its bucket fits exactly there. A pilot with independent tags
suggests that exempting one row per bucket from the bitmap
can reduce first-pass warp link iterations from about 2.63
to 1.77. Fetching the top tag separately costs a full head
read even on misses. Count that cost. Keep the original
1,024 buckets, 2,675 positions per side, full 12-unit interval,
32,388 shared bytes and one atomic exchange per left row.

* Freeze three arms on the same keys. A uses the timed
  8+8+16 filter and its boundary bypass. B packs a full
  head tag and ORs only displaced rows into the bitmap,
  with the same filters and bypass. C uses B with only
  the high two groups required when bits 0–11 cross to
  the next cell, bypassing the whole mask only on crossing
  a 16-bit boundary. For comparison also charge C's exact
  same boundary rule to A. A separate threshold of two
  data-dependent masks is outside this experiment.
* Reuse the 64 synthetic first-pass fixtures from panels
  8 through 11 as development data. Require the archived
  SHA-256, original counts, every matching left index by
  a sorted circular search, direct hits at every boundary,
  duplicates and corruption rejection. Use also reverse
  insertion and separate shuffled orders with Random seed
  202612240711. Reject a gain if either half saves less
  than 5% of the sum over warps of issued shared reads
  in B versus A or C versus its matched corrected control
  in any order. Include head, bitmap, final sentinel and
  both bucket passes. Measure links, admissions and exact
  comparisons separately. Report the extra scalar work.
* On a pass take a disjoint second sample of the **last**
  passing position of each synthetic window using the same
  159-start graph, distinct from all first positions. Use
  the same price and gates. No unreleased physical outcomes.
  Any surviving implementation needs actual device costs,
  exact confirmations and a full replay before time credit.
  Use one low-priority M4 thread. No device allocation.

## Why the table preserves the matches

Let \(h=v\mathbin{\gg}22\) and \(s=v\ \&\ (-4)\).
The unsigned 32-bit word \(((v\gg2)\ll12)\mathbin{|}i\)
keeps bits 2–21 and the row rank i. Its top twenty bits
together with h recover s exactly. Only the word 4,095
means empty. No row uses that rank. Each insertion exchanges
the packed word into its head and writes the returned word
to its own link. A nonempty returned word contributes its
signature to the bucket bitmap by atomic OR. The high ten
bits are immaterial to this signature.

For any serialization of the exchanges at one address, every
row except the last is displaced exactly once. All ORs finish
before the existing block barrier releases lookups. Each
bitmap therefore represents precisely the tail, even when the
OR order differs from the exchange order. Walking follows
strictly earlier exchanges. Reject a rank outside the table or
a walk longer than the number of rows. The head is tested
directly when present. On a tail admission the first follow
loads the second row or the sentinel. For a nonempty chain
of length d this costs d link reads, counting the sentinel.

For C and its control A′, a rounded hit lies in the same
4,096-value cell as r when \(r\bmod4096\ge12\). Otherwise,
if \(r\bmod65536\ge12\), it still lies in the same 65,536-value
cell. Thus the upper two marks remain necessary. If both
boundaries are crossed use a zero mask. Test the buckets of
r and \(r-12\) with unsigned wrap. Each covered interval is
inclusive. The original exact tag and final multiplication
are still necessary.

## Frozen and disjoint-position results

The [host model](gfn_family_four_inline.py) reproduced the
original 159-start plan and SHA-256 of all 64 first positions.
It compared every matching pair of indices to a sorted search
on the doubled circle. The second sample used 64 disjoint
last positions from the same windows. Its SHA-256 was
`0ac5fb8a26d3c814c437d19b802273e56c960fa23d0aaba31aed7c4c495ce0e1`.
Each sample has 171,200 queries, three orders and four arms.
All arms returned the same three pairs on the first positions
and one on the last. The second sample contains one second
bucket pass. The separate controls checked every cell in a
bucket, all four low-bit choices, unsigned wrap, duplicates,
lost marks, invalid ranks and a cycle.

| Sample | Arm, increasing order | Bitmap reads | Head reads | Admitted lanes | Lane links | Warp link maxima | Tag comparisons | Total warp reads |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| First | A | 5,376 | 2,980 | 4,291 | 18,590 | 14,016 | 18,590 | 22,372 |
| First | B | 5,376 | 5,376 | 2,482 | 11,328 | 9,586 | 167,665 | 20,338 |
| First | A′ | 5,376 | 2,781 | 3,847 | 17,510 | 13,484 | 17,510 | 21,641 |
| First | C | 5,376 | 5,376 | 2,021 | 10,197 | 8,851 | 166,950 | 19,603 |
| Last | A | 5,377 | 2,992 | 4,251 | 18,490 | 14,110 | 18,490 | 22,479 |
| Last | B | 5,377 | 5,377 | 2,422 | 11,099 | 9,428 | 167,147 | 20,182 |
| Last | A′ | 5,377 | 2,794 | 3,814 | 17,382 | 13,564 | 17,382 | 21,735 |
| Last | C | 5,377 | 5,377 | 1,969 | 9,942 | 8,641 | 166,408 | 19,395 |

| Sample | Insertion | B vs A, first / second half saved | C vs A′, first / second half saved |
| --- | --- | ---: | ---: |
| First | Increasing | 8.59% / 9.60% | 8.90% / 9.94% |
| First | Decreasing | 10.74% / 9.34% | 11.08% / 10.10% |
| First | Shuffled | 8.66% / 8.78% | 9.15% / 9.44% |
| Last | Increasing | 10.79% / 9.63% | 11.65% / 9.85% |
| Last | Decreasing | 10.70% / 10.00% | 11.31% / 10.88% |
| Last | Shuffled | 10.61% / 9.21% | 11.15% / 9.72% |

Both gates passed. Increasing order on the last sample gives
1.114× and 1.121× by reads. But lane comparisons rise 9.04×
and 9.57×. The first and last positions issue 110,524 and
110,516 displaced-row bitmap updates versus 171,200 for the
controls. The updates now depend on the exchange result.
Head decoding, the sentinel check, tag reconstruction,
subtraction and comparison occur on nearly every lane.
The extra boundary rule adds a second threshold and mask
selection. Bank serialization, overlap and instruction costs
are absent from this metric.

The [independent binomial calculation](gfn_family_four_inline_bound.md)
predicted 9.60% and 10.06% fewer issued reads. A second exact
head with indirect bitmap costs more. Labeling the oldest
entry can save a sentinel load but incurs additional atomic
attempts and depends on execution order. The next test should
use the upper head bits to reject more probes before any
linked comparison, pricing the insertion work and bank access.

## Scope and reproduction

Run the following in the [offline environment](gfn_family_four_filter.md#reproduction-and-resource-use)
including the archived graph inputs.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_family_four_inline.py
~~~

One low-priority M4 thread, 2.34 CPU / 4.40 wall seconds,
113,852,416 peak resident bytes. The original host routine
generated synthetic multiplier-20 tags. This replay models
table operations on them, without a device trial or a full
physical replay. It leaves 4,093,353 public 40-bit fourth-power
survivors and all fixed-depth proof and independent replay fees
intact. No measured elapsed reduction or change in discovery
probability. Retain the [separate conditional budget](gfn_family_intervals.md#recount-of-the-existing-schedule)
of 93,490.705158 T4-years at .500089126765061 delivery.
