# Combining the grouped powers with fewer grid keys

## Protocol before the combined timing · December 23, 2026

The [serial shared-multiplier benchmark](gfn_family_four_prune_host.md)
saved 3.8992% CPU per window after trimming to 2,448 keys.
It used a batch inverse on the CPU. The [grouped power design](gfn_family_four_roots.md)
uses 96 ladders on the GPU schedule and was already faster
in a serial replay. Measure both changes together in one
executable. Use the same [frozen deletion](gfn_family_four_prune.md)
and the current 82 forward seeds in every arm.

* Compare the 159-ladder full grid, the 96-ladder full grid
  and the 96-ladder reduced grid. In the reduced schedule keep
  all internal products, conversion slots, and barrier order.
  Take only the retained terminals and coordinates from each
  list. Check the plan lengths. Require three successful Clang
  sm_75 frontend builds, 13 barriers, a launch bound of two
  blocks and no explicit local storage for the reduced join.
* Run an instrumented reduced replay. Reproduce the ordered
  hit digests of the [filtered host screen](gfn_family_four_prune_host.py)
  over the two public bands. Require a direct check of every
  sampled key and the shallow synthetic hits including the
  altered and positive controls. Freeze the same pass counts
  and positions in all arms. Compare timed probes against
  the instrumented reduced replay and check that deleting
  terminals cannot add probes.
* Time high synthetic 5C panels 28–31. Verify all 64 windows
  are disjoint from panels 0–27. Warm all arms. Rotate the
  order of three arms, use each scheduled direction and
  then its mirror. Invert the initial direction for the
  second panel pair. Require lower pooled CPU and elapsed
  times in both halves against each control. Use the actual
  ratio to the ungrouped arm for each grouped plan in the
  [matched price model](gfn_family_four_prune_price.md).
  Check the least favorable individual panel and width
  for the incremental change as well. Use one low-priority
  M4 thread with the archived offline packages. Keep real
  candidate data at or below 40 bits.

## Results

The [three-way replay](gfn_family_four_prune_group.py) used
the same 64 synthetic windows for all three arms. Grouping
alone cut CPU time by 23.6821%. With both changes together,
the CPU saving against the 159-ladder control was **26.8376%**.
Relative to the full grouped grid, removing terminals saved
**4.1346%** of CPU time and **4.8279%** of elapsed time.
It improved on the grouped control in 61 of 64 windows on CPU
and 60 of 64 on elapsed time. Both halves passed on both clocks.

| Panel | Full 159 CPU µs | Full 96 CPU µs | Trim 96 CPU µs | Full 159 elapsed ns | Full 96 elapsed ns | Trim 96 elapsed ns |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 28 | 607,504 | 463,175 | 445,606 | 609,334,042 | 465,687,169 | 448,101,335 |
| 29 | 598,691 | 459,611 | 440,265 | 603,838,420 | 465,111,208 | 445,053,042 |
| 30 | 594,281 | 455,158 | 429,893 | 598,220,333 | 471,364,538 | 432,393,124 |
| 31 | 584,527 | 442,240 | 429,162 | 585,294,166 | 442,279,539 | 429,847,088 |
| Total | 2,385,003 | 1,820,184 | 1,744,926 | 2,396,686,961 | 1,844,442,454 | 1,755,394,589 |

| Trim 96 / full 96 | First two | Second two | Pooled | Maximum panel | Maximum width |
| --- | ---: | ---: | ---: | ---: | ---: |
| CPU | .959996 | .957273 | .958654 | .970428 | .984572 |
| Elapsed | .959557 | .943738 | .951721 | .971890 | .989216 |

The last panel had the smallest incremental gain. The least
favorable width was 83 bits on both clocks. The three arms
used 288,961 / 218,115 / 214,750 CPU µs and 290,943,001 /
219,114,376 / 216,751,544 elapsed ns at that width.
The [campaign calculation](gfn_family_four_prune_price.md)
uses the two ratios to the 159-ladder control from each
same set of measurements. The earlier CPU batch-inverse
comparison used another implementation.

### Checks on the reduced plan

The [original packing](gfn_family_four_wave_plan.py) places
the 5,350 output instructions after 2,459 words. Each
instruction reads existing slots and emits its own key.
The 96-ladder schedule uses the same packing followed by
the grouped tables. For each axis select the 2,448 retained
instructions and their original numerical inputs in the same
order. The deleted instructions have no further consumers
except insertion and lookup. A shortened chain preserves
every matching pair among retained keys. The shared index
limit of 4,095 still accommodates the renumbered positions.

This removes 908 words from the 82,708-byte plan and 227
links from the block table. At thread counts 256, 320 and
384 the Clang frontend emitted 31,480 shared bytes, 13 block
barriers, two requested resident blocks and zero explicit
local storage for the join. Actual allocation and timing
on hardware remain unmeasured.

The [instrumented replay](gfn_family_four_wave_host.cpp)
passed the wraparound, linked-list and overflow controls.
It reproduced ordered digests for 635,958 confirmed address
hits at 36 bits and 1,259,254 at 40 bits. The two planted
controls at 85 bits gave the expected opposite answers.
Over one shallow and 64 high synthetic windows, all 318,240
sampled terminal values matched direct integer powers.
There were 397 confirmed synthetic shallow hits and zero
high hits. In one high sweep, the 19,099 positions that
passed the gate led to 404 probes in each full plan and
330 in the reduced plan. All position lists, the full-arm
probe counts and the reduced counts in both builds agreed.

~~~text
Compact plan   c615d269502bf828c4fc143a09556e61f26ab121a51cb1a30e3b29adac691122
Replay bytes   24249176
Replay SHA-256 8803cc1aa19ea23752b8741cc76c56d498941dcf1c5a8865eb3592db059dc5d1
~~~

The public checkout repeated the 64 windows on the same M4.
CPU totals were 2.341232, 1.781284 and 1.707305 seconds,
respectively. Elapsed totals were 2.342065543, 1.782154705
and 1.708089458 seconds. The combined screen saved 27.0766%
CPU against 159 ladders and 4.1531% against the grouped
control. All 64 windows improved on both clocks against
both controls. The compact plan and complete replay digests
matched. Separately, the original full-sized 96-ladder
regression reproduced its 27,080,216-byte archived output.
The repeat took 13.26 CPU / 13.84 elapsed seconds, and
the full-sized regression took 11.16 / 11.61. Prices use
the first run's ratios throughout.

### Reproduction

Use [the public 40-bit inventory](gfn_family_four_even_census.md#replay)
and the existing offline toolchain. One low-priority M4
thread used 13.80 CPU / 14.95 elapsed seconds, with
354,713,600 peak resident bytes. Construction and selection
took .762631 CPU seconds and loading the three plans and
masks took .000658 CPU / .001280 elapsed seconds. Warmups,
compilation and audits are outside the per-window totals.
Repeated runs are additional. No GPU or cloud session.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project \
  --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 \
  --with google-colab-cli==0.8.1 --python 3.12 python -B -u \
  gfn_family_four_prune_group.py live.bin
~~~
