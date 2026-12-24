# Prime search and grid experiments

[Search milestones](https://lucronn.github.io/prime-grid/milestones/) · [Main search tracker](research/README.md) · [Try the dashboard](https://lucronn.github.io/prime-grid/) · [Latest changes](https://github.com/lucronn/prime-grid/commits/main/) · [Dashboard verification runs](https://github.com/lucronn/prime-grid/actions/workflows/pages.yml)

## Prime shortcut research

The search aims to find and prove a prime with at least 100 million decimal digits. We look for substantial, reproducible reductions in the GPU time needed for a 50% chance of success. The public tracker follows two research journals. Git history for the grid began on December 20, 2026. The December 21 research import includes earlier entries under their original dates. [Browse the research chronology](research/INDEX.md)

### Current search estimate

**December 24, 2026.** The fourth-power search projects **91,888 T4-years** for a 50.00893% chance of discovery and proof. It budgets 1,545,020 primary tests and 3,077,925 retry grants. The projection assumes sufficient supply, prime yield, correlations, field GRH and sustained throughput. A separate T4 trial on known composites averaged 0.33% less GPU time but won only four of eight pairs. We credited zero savings from that trial. [Costs and assumptions](research/prime-pattern-research/prime_thirteen_magic_wheel.md#search-cost) · [View the estimate](https://lucronn.github.io/prime-grid/milestones/#current-cost)

### A 100-million-digit magic square

The construction preserves 41 positions through 115 million on every board. Each of the next 41 prime divisors can mark a different position. Try keeping only the middle column, then flip the square. Every corresponding number keeps its first and last 15,000 digits. Its prime status still needs a proof. [Keep the 13](https://lucronn.github.io/prime-grid/magic/#only13) · [Prediction results](https://lucronn.github.io/prime-grid/magic/#prediction) · [Proof of the construction](research/prime-pattern-research/prime_thirteen_magic_wheel.md)

### December 23 estimate

**December 23, 2026.** The generalized Fermat search projected **93,491 T4-years** for a **50.00891%** chance of discovery and proof. The estimate includes screening, retries, recovery, proof and independent verification. It depends on how many candidates survive deeper screening, their prime rate and sustained GPU performance. [View the comparison](https://lucronn.github.io/prime-grid/milestones/#dec-23-cost)

Two T4 trials compared a screen using six products with the previous cached calculation across 32 synthetic windows of 4,194,304 positions each. The new screen won all 64 paired timings. Total screening time fell from 4.8873 to 3.9612 seconds, **18.95%**. Both methods found all 6,482 known hits in the control.

| Search plan | Primary tests | Projected T4-years |
| --- | ---: | ---: |
| Previous estimate | 1,591,069 | 95,750.485 |
| Faster screen at the same depth | 1,591,069 | 95,491.952 |
| Faster screen at 82.6875 bits | 1,582,313 | 95,411.991 |
| Same screen with shared memory for arithmetic | 1,582,313 | 94,033.005 |
| Faster arithmetic in more blocks | 1,582,313 | 93,923.732 |
| Reuse roots in the middle transform | 1,582,313 | 93,537.531 |
| Count each primary candidate once | 1,582,313 | 93,512.260 |
| Count possible checkpoints for each candidate | 1,582,313 | 93,490.705 |

The deeper screen trades extra checks for **8,756 fewer full tests**. The two screening changes together save **338.494 T4-years** in the model. Shared memory saves a further **1,378.987 T4-years** at the same odds. [December 22 research index](research/INDEX.md#2026-12-22)

### Shared checks

**December 23, 2026.** Each span covers 1,048,576 steps. Four spans can share the most expensive part of their final check while keeping an individual check at each boundary. Saving progress less often then becomes cheaper. We compared 6,592 spacings for each group size from three to twelve. [Compare the proposals](https://lucronn.github.io/prime-grid/milestones/#shared-check)

| Final check | Steps between saves | Projected T4-years saved against December 23 |
| --- | ---: | ---: |
| Separate | 2,442 | 109.35 |
| Shared across four spans | 1,584 | 109.79 |
| Shared across four spans | 2,442 | 268.60 |
| Shared across four spans | 3,102 | 288.85 |

Each row compares a complete proposal with the same baseline. At 3,102 steps the model projects **93,201.855 T4-years** for a 50.00891% chance of discovery and proof, including 1,582,593 primary tests and 3,189,459 retry grants. A slowdown of 0.352% in the affected arithmetic would consume the entire projected saving of **0.309%**. The December 23 estimate stayed at **93,490.705 T4-years** pending GPU timing, memory and recovery tests. [Current estimate](#current-search-estimate) · [December 23 research index](research/INDEX.md#2026-12-23)

### Interrupted checks

**December 23, 2026.** At the new spacing the scan began at bit 438 and skipped a required term at bit 3,030. In 112 tests with zero correction, 64 answers matched direct arithmetic. Starting at the highest required bit brought that count to **112 of 112**. The revised calculation passed all 560 comparisons across seven small moduli. [Compare the results](https://lucronn.github.io/prime-grid/milestones/#recovery-check)

A CPU replay interrupted each of 19 cases at nine points. All **171 restarts** produced the expected result. A separate check recovered from 16 cases with two injected faults each. These trials used small numbers or tracked the powers symbolically. Full-size GPU recovery is still untested. [December 23 research index](research/INDEX.md#2026-12-23)

### Checkpoint spacing

**December 23, 2026.** Between saved states, the GPU can run more steps at the cost of a longer verification. Of 3,464 spacings evaluated, **2,442 steps** gave the lowest combined cost. The model changes the first 298 fully mixed spans of each primary test. Each span covers 1,048,576 steps. [Compare the three schedules](https://lucronn.github.io/prime-grid/milestones/#checkpoint-spacing)

| Steps between saves | States saved | Verification (s) | Verification, transfers and startup adjustment (s) |
| ---: | ---: | ---: | ---: |
| 1,584 today | 663 | 57.710 | 88.955 |
| 2,442 proposed | 431 | 61.337 | 81.637 |
| 3,168 | 332 | 67.996 | 83.914 |

The **7.318 seconds per span** would save 109.35 T4-years across 471,529,274 spans, about 0.117% of the whole search. A CPU replay checked all 1,048,576 steps of a test input at each spacing. Independent arithmetic checks reproduced the endpoints for four small moduli. A 0.133% slowdown on the affected GPU arithmetic would erase the saving. The current estimate excludes it pending GPU timing and recovery tests. [December 23 research index](research/INDEX.md#2026-12-23)

### Checkpoint reserve

**December 23, 2026.** The earlier estimate charged every candidate for the longest checkpoint schedule. Counting the possible saves, reloads, checks and partial intervals for each candidate lowered the reserve by **21.554671 T4-years (0.023%)**. The same tests take the same time to run. The model still covers 1,582,313 distinct primary tests, 3,152,037 retry grants and independent verification. [Compare the three scenarios](https://lucronn.github.io/prime-grid/milestones/#checkpoint-reserve)

| Assumed prime rate | Primary tests | Previous T4-years | Revised T4-years |
| --- | ---: | ---: | ---: |
| Expected | 1,582,313 | 93,512.259829 | 93,490.705158 |
| 1% lower | 1,598,296 | 94,439.063616 | 94,417.313549 |
| 5% lower | 1,665,597 | 98,342.373155 | 98,319.794839 |

The recount checked all 1,537 ways to split a short final span, plus 42 boundary cases. Two independent calculations agreed on the budget across 14 screening depths and the two lower prime rates. The lowest nominal cost still occurs at 82.6875 bits, 0.693 T4-years below the next option at 82.625 bits. [December 23 research index](research/INDEX.md#2026-12-23)

### Reading packed data

**December 23, 2026.** Grouping four jobs let a writer save one 32-byte memory request across two rows. A replay of 684 groups showed that different groups of GPU threads needed parts of the same block. Reads rose from 16 to 30. Combined requests rose from **32 to 45**, even though the data fit in the available memory. The search keeps the current layout. [Compare reads and writes](https://lucronn.github.io/prime-grid/milestones/#packed-reads)

### Packing GPU data

**December 23, 2026.** Packing 11 pairs of remainders into 21 words instead of 22 preserved every value across two implementations and 32,768 test values. The simulation counted the 32-byte memory requests for 11 groups of 512 values, one group per field. Each narrow field needs 60 requests and each wide field needs 61, compared with 64 before packing. [View the memory comparison](https://lucronn.github.io/prime-grid/milestones/#memory-packing)

With aligned groups, six to eight wide fields bring the count down from 704 to **666–668 requests**. In the current GPU routine, each column job sends only 16 words to any one reader. Sharing a 32-byte block saves a write but requires another read. With fixed addresses and independent fields, the transfer still needs at least **5,767,168 reads and writes**. This result adds zero speedup to the search estimate. [December 23 research index](research/INDEX.md#2026-12-23)

### Testing a prime pattern

**December 23, 2026.** The test squares the polynomial with coefficients from row (N − 1)/2 of Pascal’s triangle. For prime N, the coefficients of the square alternate between 1 and −1 modulo N. At the composite **266,257**, the actual square missed that pattern at all **4,041** positions around the center. [Compare the four rows](https://lucronn.github.io/prime-grid/milestones/#pattern-check)

Three constructed rows preserved the known ends and the sums of the even and odd coefficients. Their middle coefficients were 0, 2 and 266,256. All three matched the alternating pattern and a second product identity at every tested position. That gives 24,246 successful checks across three different answers. The shortcut leaves the middle coefficient undetermined. [December 23 research index](research/INDEX.md#2026-12-23)

### Search reserve

**December 23, 2026.** The earlier budget repeatedly charged the most expensive eligible candidate in each block. Each primary test uses a distinct candidate. Applying that rule to both recovery scenarios reduced the budget from 93,537.531109 to **93,512.259829 T4-years**. The difference of **25.271280 T4-years (0.027%)** comes entirely from the reserve. Running the same tests saves zero GPU time. The estimate includes 1,582,313 primary tests, 3,152,037 retry grants and 442,688,211,600 screening windows. [Compare the scenarios](https://lucronn.github.io/prime-grid/milestones/#search-reserve)

Two independent calculations agreed across all 14 screening depths and two lower prime rates. Screening to 82.6875 bits costs the least at the assumed prime rate. The runner-up at 82.625 bits requires 1,197 additional tests and costs 0.707365 T4-years more. In a separate check, reverting to the earlier routine for the 37,368 eligible candidates with multiplier d = 512 adds 9.122681 T4-years. [December 23 research index](research/INDEX.md#2026-12-23)

### Middle transform trials

**December 23, 2026.** The revised GPU routine computes the negative modulus directly and reuses values from a table of roots of unity. It won all 12 paired comparisons on the same known composite, with 9,504 scored steps per method in each trial. The second run reversed the order and used a different seed. All 36 saved states matched an independent reference. [Compare both trials](https://lucronn.github.io/prime-grid/milestones/#middle-transform)

| Trial | Previous GPU time | Revised GPU time | GPU time saved | Elapsed time saved with recovery |
| --- | ---: | ---: | ---: | ---: |
| First | 35.8445 s | 35.6161 s | 0.6371% | 0.6273% |
| Reversed | 30.5865 s | 30.0633 s | 1.7105% | 1.6977% |
| Combined | 66.4310 s | 65.6795 s | 1.1313% | 1.1201% |

The weakest timing group saved 0.46565%. Applying that gain only to eligible mixed steps and charging the higher setup cost reduced the original benchmark by **386.201 T4-years (0.411%)**. Counting each candidate once on both sides puts the same improvement at **401.620 T4-years**, from 93,913.880 to 93,512.260. Both comparisons assume the gain extends to other inputs and full runs. Each Colab session closed with zero billed units. [December 23 research index](research/INDEX.md#2026-12-23)

### Longer trial of the 130-round schedule

**December 22, 2026.** On the same known composite, the 130-round schedule lost **all six** longer NVIDIA T4 comparisons. Each method completed 9,504 scored mixed steps, including repeated intervals. The test reached step 6,364 with three cold restarts. All 18 saved states matched the reference. [View the comparison](https://lucronn.github.io/prime-grid/milestones/#long-trial)

| Clock | 142 rounds | 130 rounds | Extra time |
| --- | ---: | ---: | ---: |
| GPU | 33.948 s | 34.325 s | 1.11% |
| Host with redraw and checkpoint recovery | 34.159 s | 34.544 s | 1.13% |

The new schedule took 1.13% more GPU time when the existing method ran first and 1.08% more in the opposite order. Removing any one pair left a slowdown of 1.04% to 1.19%. The model retains the 142-round timings. [Current estimate](#current-search-estimate)

### Screening depth and mixed-step time

**December 22, 2026.** A replay of 3,603,715 candidates compared 14 choices for how far to check for small factors before the main tests. Holding other rates and fees fixed, a **1.648883%** reduction in eligible mixed-step time makes the first two choices tie. Reducing the depth from 82.6875 to 82.625 bits then saves enough screening work to offset 1,197 extra tests. [Explore the scenarios](https://lucronn.github.io/prime-grid/milestones/#screen-depth)

| Hypothetical reduction in eligible mixed time | Best depth in bits | Projected T4-years | Saving from changing depth alone, T4-years |
| ---: | ---: | ---: | ---: |
| 0% | 82.6875 | 93,923.732 | 0 |
| 5% | 82.625 | 89,775.634 | 2.107 |
| 50% | 82.232432 | 52,345.398 | 157.754 |
| 100% | 82.232432 | 10,707.206 | 386.898 |

The last row sets the cost of eligible mixed steps to zero. The model still charges for screening, plain squaring, other intervals, retries, recovery and independent verification. [December 22 research index](research/INDEX.md#2026-12-22)

### Short trial of the 130-round schedule

**December 22, 2026.** On a known composite, the 130-round schedule won **10 of 12** paired timings in each phase against the existing 142-round schedule. The NVIDIA T4 and host clocks agreed on the win counts. All 36 state comparisons and both wrap checks passed. [View the short trial](https://lucronn.github.io/prime-grid/milestones/#short-trial)

| Operation | 142 rounds, GPU µs/step | 130 rounds, GPU µs/step | Time saved |
| --- | ---: | ---: | ---: |
| Squaring with occasional ×3 | 3,149.540 | 3,032.011 | 3.73% |
| Plain squaring | 3,140.159 | 3,028.005 | 3.57% |

An independent recount confirmed that the new schedule saved time in both orders. With the existing schedule first, it saved 69.647 µs per mixed step and 64.241 µs per plain square. In the reverse order, the savings were 165.411 and 160.067 µs. The subsequent longer trial reversed the mixed-step result. [Longer trial](#longer-trial-of-the-130-round-schedule)

### Fewer GPU rounds

**December 22, 2026.** Eight of the 40 GPU blocks now process an additional eight columns each in the main rounds. Each block keeps one table of arithmetic constants in shared memory. The schedule covers all 15,360 operations in **130 rounds**, down from 142. All 92,274,688 signed values matched in a CPU replay of the column arithmetic with both multipliers. The check detected all 96 deliberate errors in the tables. [Compare the schedules](https://lucronn.github.io/prime-grid/milestones/#fewer-rounds)

| Per square | Current schedule | Revised schedule |
| --- | ---: | ---: |
| Synchronization points across all blocks | 141 | 129 |
| Copies of tables in shared memory | 78 | 40 |
| 128-byte line touches in the column passes | 5,767,168 | 6,287,360 |
| 32-byte sector touches in the column passes | 11,534,336 | 11,534,336 |

Replaying the compiled instructions over 1,584 steps with one successful poll per synchronization gives **2.33% fewer instructions**. The narrower groups of columns touch more memory lines per instruction. These counts include repeated requests before cache reuse. [Short T4 trial](#short-trial-of-the-130-round-schedule) · [December 22 research index](research/INDEX.md#2026-12-22)

### Column timing

**December 22, 2026.** Reusing a base address for each group of memory accesses brought the two column passes down from 1,232 to 1,150 instructions per group of 32 threads. All **36 state checks** passed in a short NVIDIA T4 trial on a known composite. [View the trial](https://lucronn.github.io/prime-grid/milestones/#column-timing)

| Operation | Existing method, µs/step | Revised method, µs/step | Mean time saved | Paired wins |
| --- | ---: | ---: | ---: | ---: |
| Squaring with occasional ×3 | 2,907.436 | 2,881.878 | 0.88% | 8/12 |
| Plain squaring | 2,906.640 | 2,866.121 | 1.39% | 9/12 |

The revised method took 17.019 µs longer per mixed step when the existing method ran first and saved 68.136 µs in the opposite order. The trial required at least nine wins in each phase and a consistent advantage across both orders. The search projection still uses the sustained results. [Sustained GPU trials](#sustained-gpu-trials)

### Column exchanges

**December 22, 2026.** Two ways of exchanging data between GPU threads eliminated 48 instructions that select between values. Both matched **92,274,688 signed values** in separate arithmetic checks. The compiler generated more instructions to calculate memory addresses. The smaller increase was 113 instructions per group of 32 threads, or **9.17%**. [Compare the compiled code](https://lucronn.github.io/prime-grid/milestones/#column-exchanges)

| Method | Inverse pass | Forward pass | Instructions across both passes |
| --- | ---: | ---: | ---: |
| Current method | 641 | 591 | 1,232 |
| Sign during multiplication | 698 | 647 | 1,345 |
| Sign after rounding | 698 | 655 | 1,353 |

The counts cover the usual execution path in code compiled for the NVIDIA T4. Two disassemblers agreed across nine builds covering three known composites and both multipliers. Both alternatives exceeded the instruction budget, so we stopped before GPU timing. [December 22 research index](research/INDEX.md#2026-12-22)

### Wider rows

**December 22, 2026.** An offline replay compared two layouts for the same 2,097,152 values. For each read or write in a column, a group of 32 GPU threads accessed two 128-byte lines in the original layout and one in the wider layout. The counts below include repeated accesses to the same line. [Compare the layouts](https://lucronn.github.io/prime-grid/milestones/#wide-layout)

| Rows × columns | 128-byte line touches per square | 32-byte sector touches per square | Peak storage for intermediate values |
| --- | ---: | ---: | ---: |
| 512 × 4,096 | 5,767,168 | 11,534,336 | 2.78125 MiB |
| 256 × 8,192 | 2,883,584 | 11,534,336 | 3.5625 MiB |

The wider layout fits the existing 142 rounds. With at most L live buffers, the first and last four rounds each hold at most L + 22 jobs. The other 134 rounds hold at most 40 each. Scheduling all 5,632 jobs therefore needs at least **114 buffers** of 32 KiB. The replay attained that bound.

The follow-up arithmetic check matched **69,206,016 signed values** across three checkpoints. The two column passes dropped from 1,232 to 993 instructions per group of 32 threads. The middle stage rose from 1,327 to 1,643.5 instructions on average. Together that adds **3,491,840 instructions per square** across 45,056 groups. With two blocks resident, the compiled code also wrote eight bytes per thread to local memory and read them back because it ran out of registers. We stopped before GPU timing. The search projection credits neither layout change with a saving. [December 22 research index](research/INDEX.md#2026-12-22)

### Paired memory access

**December 22, 2026.** Reading two values per access reduced the instruction count. A short NVIDIA T4 trial on the same known composite compared it with the existing shared-memory method. All 36 state comparisons passed. [See the timing criterion](https://lucronn.github.io/prime-grid/milestones/#paired-access)

| Operation | Existing GPU µs/step | Paired GPU µs/step | Mean saving | Paired wins |
| --- | ---: | ---: | ---: | ---: |
| Squaring with occasional multiplication by three | 3,505.076 | 3,479.914 | 0.72% | 8/12 |
| Plain squaring | 3,511.555 | 3,487.204 | 0.69% | 8/12 |

Both phases fell short of the required **9 wins in 12 pairs**. When the existing method ran first, the savings fell to 1.826 and −0.062 microseconds per step respectively. The estimate uses the earlier sustained results. [December 22 research index](research/INDEX.md#2026-12-22)

### Faster arithmetic in more blocks

**December 22, 2026.** Each test divides the work into blocks of up to 1,048,576 steps. Some steps square a number and may multiply it by three. Later steps only square it. The earlier schedule counted the minimum number of blocks for each phase separately. Those minima occur on different candidates. Checking the phase lengths of all **3,603,715** candidates showed that the two phases together always support at least **315 blocks** of faster intervals, up from 299.

The revised model uses the measured shared-memory rate for eligible intervals in the first phase and the earlier GPU rate for eligible intervals in the second. It counts 315 blocks for 2,508,986 candidates and 316 for 1,094,729. The same 1,582,313 primary tests and 3,152,037 retry grants now cost **109.272 fewer T4-years** in the model, a **0.116%** decrease. Two independent calculations agreed. [Compare the schedules](https://lucronn.github.io/prime-grid/milestones/#coverage)

The compiler checks covered the smallest and largest surviving bases for each of 61 multipliers. Both longer shared-memory trials used the same known composite at multiplier 484. If the improvement disappears for multiplier 512 alone, at most 37,368 distinct tests are affected, adding at most 34.21 T4-years to a fixed list. The conservative budget allows each block of jobs to repeat its most expensive test. That allowance would rise to **95,372 T4-years** in this scenario.

### Sustained GPU trials

**December 22, 2026.** Keeping arithmetic tables in shared memory won **12 of 12** paired timings on two NVIDIA T4s. Both runs tested the same known composite through step 6,364 with three cold restarts each. Each method completed 9,504 timed steps per run, including repeated intervals. The second run reversed the order of each pair and matched all 18 saved states against the first run’s independently checked results.

| Trial | Control GPU seconds | Shared memory GPU seconds | GPU time saved | Elapsed time saved with checkpoints and recovery |
| --- | ---: | ---: | ---: | ---: |
| First | 36.203 | 35.498 | 1.95% | 1.92% |
| Reversed order | 30.246 | 29.581 | 2.20% | 2.16% |

The two compiled files initially had different checksums. Rebuilding in each original directory reproduced both files exactly. Only eight bytes in a compiler-generated file label differed. All instructions and constants matched.

The model uses the smallest improvement across groups of timings and the highest setup and recovery costs. Those costs add 67.108 T4-years, bringing the previous 95,411.991 estimate to 95,479.099 before the arithmetic saving. Applying the improvement to 312,013,152 steps per primary test gives **94,033.005 T4-years**, a **1.45%** reduction from the previous estimate. If the improvement disappears on longer tests or other inputs, the model gives 95,479.099 T4-years. [Compare the trials](https://lucronn.github.io/prime-grid/milestones/#sustained)

### Testing shared memory

**December 22, 2026.** On a second T4, loading arithmetic tables into shared memory won **24 of 24** short timing comparisons on a known composite. All 36 output checks passed, including warmup. An independent recount reproduced both savings.

| Operation | Original GPU µs/step | Shared memory µs/step | Time saved | Wins |
| --- | ---: | ---: | ---: | ---: |
| Squaring with occasional multiplication by three | 3,171.445 | 3,011.986 | 5.03% | 12/12 |
| Plain squaring | 3,157.727 | 3,013.909 | 4.55% | 12/12 |

The first pilot won 23 of 24 comparisons, saving 4.37% and 4.93% respectively. The compiler reversed two tables and emitted 16 extra byte loads. Fixing the table order restored the original control byte for byte. Two typed loads replaced the extra instructions. The search estimate uses the smaller gains from the sustained trials. [See the repeat](https://lucronn.github.io/prime-grid/milestones/#shared-memory) · [December 22 research index](research/INDEX.md#2026-12-22)

### Full-width parity checks

**December 21, 2026.** A parity-based squaring method took 66.537 seconds on a T4 versus 81.552 seconds for the previous implementation, a saving of **18.41%**. Each ran 18,726 steps using its own base and exponent. The parity input had 100,157,849 digits. All 38 full-width checks against the GMP arithmetic library passed. [December 21 research index](research/INDEX.md#2026-12-21)

**December 22, 2026.** A separate warm-start test on a 100,094,048-digit input reduced arithmetic corrections and cut the number of calls per interval from 48 to one. It won all 16 scored pairs, reducing time from 104.714 to 102.059 seconds over 24,968 steps per method (**2.54%**). All 44 GMP checks passed. The longest continuous check covered 4,780 of 332,504,890 steps. [December 22 research index](research/INDEX.md#2026-12-22)

### Matched search cost

**December 21, 2026.** A first trial of cooperative GPU squaring won 48 of 48 comparisons. Its 3.795% drift between halves exceeded the 2% limit. A longer experiment compared two implementations of the same arithmetic on two T4 allocations. Each scored interval used the faster of two control timings as the reference.

| Input digits | Control ms/step | Cooperative ms/step | Time saved | Wins | Maximum drift |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 100,251,899 | 6.920464 | 5.851803 | 15.44% | 144/144 | 0.38% |
| 100,076,932 | 5.578650 | 4.999562 | 10.38% | 144/144 | 1.57% |

Each method completed 9,360 scored steps across the two inputs. Independent arithmetic, recovery and endpoint checks passed. The combined timing saving was 13.18%. The search model uses the weaker of the measured improvements and includes screening, retries, proof and independent replay.

At a modeled **50.009%** chance of discovery and proof, the same schedule costs 125,907.976 T4-years with the matched control and 113,261.547 with cooperative squaring. Dividing the difference by the control gives **10.04%**. An earlier estimate using faster baseline timings was lower at 112,353.623 T4-years. The model assumes sufficient candidates, a prime density and sustained performance on full tests. A T4-year is a year of continuous work by one NVIDIA T4. [Ledger entries 1,165 and 1,179](research/INDEX.md#2026-12-21) · [Interactive comparison](https://lucronn.github.io/prime-grid/milestones/#search-cost)

### Candidate selection

**December 21, 2026.** Does a neighboring shift help rank candidates?

After an initial screen, the experiment ranked candidates by how often nearby shifts were divisible by small primes. It kept a quarter of each row. The two small test sets gave opposite signals. One returned 137 primes against 131.51 expected, the other 43 against 47.66 expected.

On the larger panel, both methods selected 255,566 candidates from 1,024,462 survivors of a common screen. The outcome was survival through another 64 primes. The timings cover the extra scoring or sieving step.

| Selection method | Survivors at the next screen | Extra CPU seconds |
| --- | ---: | ---: |
| Score nearby shifts | 241,397 | 0.1319 |
| Screen with 24 more primes | 248,707 | 0.0822 |

The direct sieve retained **7,310 more candidates** and used about **38% less CPU time** for that step. The research ledger reports an independent calculation that reproduced the counts. Survival here means that a number passed more small-factor checks. It still needs a primality test.

### Full-size squaring

**December 20, 2026.** A data layout change and two combined GPU operations reduced the time to square a 100,000,022-digit input. Each row compares the same arithmetic on the same input. The new program won 30 of 30 paired visits, and 45 full checkpoints matched a separate GMP calculation. [Ledger entries 866 and 870](research/INDEX.md#2026-12-20)

| T4 run | Original ms/square | Revised ms/square | Time saved |
| --- | ---: | ---: | ---: |
| Pilot | 22.679805 | 13.236806 | 41.64% |
| Repeat | 22.813614 | 13.627308 | 40.27% |
| Stress test | 22.728844 | 13.288148 | 41.54% |

### Search estimates

The December 20 Mersenne report projects 2,032,622 tests and 165,480 T4 GPU-years for a 50% chance before confirmation. It extrapolates a measured rate to larger inputs. A model that ranked historical candidates placed zero of twelve known winners in its first fourteen guesses.

The December 21 generalized Fermat model estimates 110,115.26 T4 GPU-years for 1,659,085 jobs including proof, capped retries and independent replay. It assumes that shorter surviving candidates are more likely to be prime in inverse proportion to bit length. That assumption saves about 0.104% against the same model at constant bit length. A relative drop of 1,066 parts per million in the assumed prime rate erases the gain.

These are projections for different candidate families and cost models. Both exceed the original one-year benchmark. [Follow subsequent research](research/README.md)

### Early experiments

| Date in 2026 | Experiment | Outcome |
| --- | --- | --- |
| [Dec 19](research/INDEX.md#2026-12-19) | Two filters on 42 positions | Trial division through 33,554,432 eliminated 35. Two of seven survivors matched the sign pattern. The proposed test agreed with all 360 small controls. |
| [Dec 18](research/INDEX.md#2026-12-18) | Locating a known prime | Of 3,060 overlapping replays, 2,160 retained at least one known prime. The procedure found one in each nonempty case given exact answers to group queries. The cost of obtaining those answers remained unresolved. |
| [Dec 17](research/INDEX.md#2026-12-17) | Repeating the same binary prediction rule | The first batch found 48 primes in 383 picks against 39.02 expected. The repeat found 28 in 384 against 29.60 expected. |
| [Dec 16](research/INDEX.md#2026-12-16) | Ranking small Proth numbers | In 882 tests per method, binary ranking found 213 primes, a random draw found 227 and sieving through 997 found 317. The random expectation was 217.83. |

### T4 baseline

**December 15–16, 2026.** Two T4 implementations of a Mersenne probable-prime test ran steps 15,479–17,527. PRPLL CUDA took 25.70 seconds and cuFFT took 89.86 seconds, including startup and file access. Their results matched the Mac calculations.

The next day five configurations ran two intervals of 2,048 steps each, excluding startup and warmup. The three fastest totals were 27.585 seconds for the original 9M plan, 28.834 for parity 8M and 29.159 for transform reuse. All ten endpoints matched the CPU results. The best rate of **6.735 ms per checked update** projects to 25.9 days before restarts, proof or confirmation. [Compare the timings](https://lucronn.github.io/prime-grid/milestones/#t4-baseline)

### Initial search

**December 9, 2026.** Of 2,409 prime exponents near the size threshold, the search verified divisors for 1,603 Mersenne numbers. PrimeNet marked another 299 composite and listed 212 unconfirmed composite reports. The remaining 295 had no known factor or recorded primality test at that time. The selected exponent 332,268,407 gives a 100,022,758-digit number. [PrimeNet record](https://www.mersenne.org/report_exponent/?exp_lo=332268407)

For an earlier candidate with exponent 344,700,023, an A100 averaged 2.3335 ms per Lucas–Lehmer step across 15,948 steps, compared with 56.211 ms on an M4 GPU. The A100 reached step 24,000. Five checkpoints through step 16,000 matched independent calculations, and the Mac resumed through step 24,002. [Explore the benchmark](https://lucronn.github.io/prime-grid/milestones/#a100)

## Prime Grid experiments

The December 18–19 entries draw on saved figures and the original dashboard.

### Two rank crossings

**December 23, 2026.** On two different sets of 13 primes, adding **4** to the fourth prime gives the very next prime in the ordered list. Both moves land exactly on the rank picked by the first fit below. The two fits still meet on row 7. [Compare the primes and move row 4](https://lucronn.github.io/prime-grid/milestones/#rank-crossing)

| | Original | New strip |
| --- | ---: | ---: |
| Starting column | 14,933,623 | 280,540,567 |
| Rows shifted right by 4 initially | None | 1, 3, 9, 11 |
| Row 4 before the move | 15,023,713 | 280,630,657 |
| Row 4 after the move | 15,023,717 | 280,630,661 |
| Middle prime | 15,113,803 | 280,720,747 |
| Middle rank | 977,585 | 15,263,189 |
| Rank fit, first rank and step | 966,695 + 1,815i | 15,253,967 + 1,537i |
| Value fit, first rank and step | 966,701 + 1,814i | 15,253,961 + 1,538i |
| Largest move under each fit | 22 ranks, 426 in value | 32 ranks, 550 in value |

Number the primes starting with 2 at rank 1. For row i + 1, start with the column number plus 30,030i and apply the shifts in the table. For each set choose a first rank and a positive integer step to minimize the largest change across the 13 rows. The first fit counts the change in places on the prime list. The second counts the change in the prime values. Each optimum is unique even when the starting rank, step and middle are all free. Subtract the second fitted rank from the first. The gap increases from −6 to +6 on the original line and decreases from +6 to −6 on the new strip.

**Four is the smallest possible spread** for a crossing with 13 primes outside the original set. Require different steps and both fits to pick the selected seventh prime. On the grid through 536,838,145, two columns separated by 2 give 7,583 mixed selections. All seven crossings use the original column. At separation 4 there are 7,226 mixed selections. Of 33 crossings, 31 use the original and two use the new strip. Those two differ only on row 4. The new strip has four or five shifted entries, so its successive prime differences vary.

This minimum holds even with every intermediate position available. Take the leftmost and rightmost columns actually used. Above 3, parity forces an even separation. For separation 4 the three odd choices cover every residue modulo 3. The step 30,030 preserves those residues. Both outer columns contribute primes, so the middle column is divisible by 3. If row 1 contains 2 or 3, row 3 would have to lie between 60,058 and 60,067, all composite. The original is the only complete single column at this step.

**Rows 2, 5, 11 and 13 suffice** to force both fits on the new strip. For example, relative to its middle rank, their ranks are −7,717, −3,043, 6,180 and 9,192. Within 32 places, rows 2 and 11 force a step of at least 13,833 / 9 = 1,537. Rows 5 and 13 bound it above by 12,299 / 8, below 1,538. Equality on the first pair fixes the starting rank. Reducing the budget to 31 breaks the lower bound. Each of the four rows is necessary for this unique rank fit. The original needs only rows 9, 10 and 13.

Two independent searches checked every pair of columns at separations 1 through 38 using a sieve over residues and a second sieve over all odd integers. One search bounded the step with rank intervals. The other enumerated possible endpoint pairs. Both returned 242 crossings among 214,938 mixed selections. Excluding the original primes leaves 76 selections with 21 distinct middle primes. Only one of those 21 allows row 4 to sit exactly one rank and four integers below its rank fit, just like the original. The comparison uses the known prime table and was chosen after inspecting the two examples.

### Eighteen square clues

**December 23, 2026.** Hide the starting number of the thirteen primes and keep the step of 30,030. At row i and column j, ask whether the column number is a square modulo the row number. The original line gives 87 positive answers off the diagonal. **Just 18 single out the line starting at 14,933,623 among 536,477,785 possible starts.** Every choice of 17 leaves another line. [Hide one clue](https://lucronn.github.io/prime-grid/milestones/#square-clues)

Row 2, column 9 is compulsory. A line starting at **139,300,327** passes the other 86. Its second term is 139,330,357, divisible by 83. Its ninth term leaves remainder 54 modulo 83, which no square can produce. Both prime divisors of the second term reject that column, so testing the combined Jacobi sign alone would miss the discrepancy.

Write the terms as A + 30,030(i − 1). The jth value reduces to 30,030(j − i) modulo the ith. For starts coprime to 30,030, stripping square factors from these signed gaps leaves 66 different tests. A root must exist at every prime divisor of the row. The gaps are units, so roots lift through prime powers. The displayed clues restrict the Jacobi signs to 180 residue classes modulo 120,120. Of 803,912 starts in those classes, only the original passes all 18 comparisons.

For a start divisible by a prime q in the step, one row class modulo q is divisible by q². The displayed clues include a comparison from every such class to a column divisible by q exactly once. This rules out all starts sharing a factor with the step. Two exhaustive searches checked that every shorter choice misses some rival even within the 180 classes.

**How far do the same 18 clues work?** The first list admitted a rival at 670,239,727. Five changes postpone that to **935,483,407**, covering 265,243,680 additional starts, a 39.57% increase. The two lists share 13 clues. Read each entry as a row and a column.

| Kept in both lists | Removed | Added |
| --- | --- | --- |
| (1,12), (2,9), (3,10) | (1,4) | (3,1) |
| (4,5), (6,13), (7,2) | (4,6) | (4,1) |
| (8,9), (9,12) | (5,8) | (5,10) |
| (10,4), (11,12), (12,13) | (7,8) | (7,4) |
| (13,5), (13,6) | (10,5) | (10,3) |

Every list that lasts at least as far as the first must exclude 1,004,355 other starts in the 180 classes. Two searches found the same 119 choices after merging square multiples. A further 33 fail on starts outside those classes. The remaining **86 choices expand to 1,723 lists**. Every one requires (2,9) and (13,6). All alternatives to the original choice change at least five merged tests. Only one merged choice reaches 935,483,407. The runner-up reaches 881,394,583.

For the full count, the row coverage check leaves five possible common divisors g of the start and the step, namely 5, 7, 11, 35 and 77. Divide the start and step by g and enumerate the reduced starts modulo 120,120 coprime to the reduced step. Wherever a reduced row is coprime to g, require a positive Jacobi sign for the original signed difference modulo that reduced row. Else each prime shared with g must divide the gap between row and column. These necessary conditions exclude every remaining case with a common divisor.

There are **12 equally good lists**. In row 4, column 5 can be replaced by 8 or 13. In row 8, column 9 can become 12. In row 13, column 5 can become 11. All 3 × 2 × 2 choices exclude the other residue classes and starts sharing a factor with the step.

The rival at 935,483,407 has ten primes. The first seven are consecutive terms of the progression. Rows 8, 9 and 11 have divisors 17, 19 and 67 respectively. The rival passes 75 of the 87 comparisons, including all 18 selected ones. This identifies a particular line on a finite grid. The tests give no time saving on the 100-million-digit search. [Research index](research/INDEX.md#2026-12-23)

### Six digits reveal the center

**December 23, 2026.** Pick any subset of the original thirteen, starting at 14,933,623 with step 30,030. Add the cubes of the chosen primes. The last six digits always tell you whether the set contains **15,113,803**. Every other prime can be hidden by a switch that keeps even the full cube total. This concerns subsets of these thirteen known primes. [Try the six-digit test](https://lucronn.github.io/prime-grid/milestones/#center-prime)

| Last six digits | One group of rows | Another with the same cube total |
| --- | --- | --- |
| 653488 | 1, 5, 8, 12 | 2, 3, 10, 11 |
| 396728 | 2, 6, 9, 13 | 3, 4, 11, 12 |

The first pair is symmetric about row 6½. In half steps the distances are 11 and 3 on one side of the equality, 9 and 7 on the other. Both squared sums are 130. Reflection cancels the odd powers around the midpoint, so the actual primes match in sums, squares and cubes. Moving both groups down one row gives the second pair. Together these switches touch every row except the seventh.

The two patterns are exhaustive. For each one you can add any subset of the five unused rows to both sides. This gives **64 pairs**. The other **8,064 subsets** each have their own six-digit ending. With five digits, 408 endings admit sets both with and without row 7. For example, rows 2, 3, 7, 9 give 268338 and rows 1, 4, 5, 11 give 468338. Both end in 68338.

**Why only those two patterns?** Number the positions 0 through 12. For two equal-sized selections with matching sums through cubes, put +1 on the first selection, −1 on the second and cancel common entries. Use these signs as coefficients of a polynomial P in position order. Matching powers gives a factor (1−X)⁴. Consequently P(−1) is divisible by 16 and has magnitude at most 13, so it vanishes. At a primitive cube root of unity, (1−X)⁴ is 9 times a unit. The three coefficient totals by residue modulo 3 must be congruent modulo 9. Their sum is zero and their absolute bounds are 5, 4 and 4, so each vanishes.

Modulo 5 the five coefficient totals by residue are equal modulo 5. Indeed the first four moment equations on residues 0 through 4 have rank four, and the constant vector solves them. The absolute bounds are 3, 3, 3, 2 and 2. Any nonzero solution summing to zero must, up to sign, have two totals of 3 and three of −2. Each full positive class contributes at least 50 in squares about position 6. The two short negative classes contribute 26 combined, and the other negative class contributes at most 53. This rules out equality.

Hence P is divisible by (1−X)(1−X²)(1−X³)(1−X⁵). This degree-eleven product has coefficients 1, −1, −1, 0, 1, 0, 0, 1, 0, −1, −1, 1. The quotient is at most linear, with both coefficients in {−1,0,1}. If both were nonzero their product with the polynomial would have a coefficient of magnitude two. That leaves precisely the two placements above, up to exchanging sides.

**Six-digit check.** We computed the cube ending of every subset including the empty set. All 8,128 distinct triples of totals have different endings. A separate calculation covered every signed difference of two subsets. The least modulus of the cube total that determines center membership is 23,035. Recovering the three totals requires at least 91,653, which also works. Both tasks take 19 low binary digits. The six-digit and modulus thresholds depend on these specific primes. The two quartet identities apply to every nonconstant arithmetic progression of length thirteen when comparing equal-sized subsets.

### Pin the thirteen primes

**December 23, 2026.** Allow any set of thirteen distinct primes with the original sum, sum of squares and sum of cubes. **Six changes are necessary and sufficient.** Exactly 13 sets change six primes, including four that break the mirror symmetry. Another 23 change seven. [Pin primes and inspect each move](https://lucronn.github.io/prime-grid/milestones/#three-sum-swaps)

| Original primes specified | Choices identifying the line | One alternative | Two alternatives |
| ---: | ---: | ---: | ---: |
| 6 | 1,608 | 102 | 6 |
| 7 | 1,703 | 13 | 0 |
| 8 | 1,287 | 0 | 0 |

Fix the first three and last three primes. Two alternatives remain. Add the center prime to leave just one. Add row 8 and the original is the only possible answer. The pins specify membership anywhere in the set. Two pairs of seven-change solutions reuse the same seven new primes by switching exactly the quartets above.

**Spacing.** Match removed and inserted primes in sorted order. The smallest possible largest move for six changes is 15,750, exceeding half a row by 735. For seven changes the minimum drops to 10,290. Exactly three seven-change swaps stay inside every original row. They all move rows 1, 5 and 7 and keep rows 10 and 13.

**Verification.** Subtract the middle prime from every number. If the largest absolute offset is B, the other offsets must cancel a cube of magnitude B³ and each has magnitude at most B. Their squares therefore sum to at least B². This gives B² ≤ 91 × 30,030² without assuming any interval. With at most seven replacements, the new offsets must be multiples of 210. To check this for p = 2, 3, 5, 7, normalize offsets by the inverse of the center modulo p. Residue −1 is forbidden. List the multisets with zero first three moments modulo p. At 3 any nonzero class would give three or six copies of 1, impossible for cubes modulo 9. At 5 and 7 the only nonzero pattern consists of p copies of one residue a, with the rest zero. Summing 3ax²−2x³ gives pa³ modulo p², contradicting the square and cube sums.

The bounds leave 724 new prime positions. One enumeration split the choices at residue classes modulo 11 and matched partial sums modulo 143, 143² and 143³. A second enumerated joint classes at 11 and 13 and solved the final pair using squares and cubes modulo 143². Both lists agreed exactly, and trial division verified the primes. These counts describe the original thirteen. They give no measured change in the cost of finding a 100-million-digit prime.

### The first four-sum swaps

**December 23, 2026.** Two lines of 13 primes let us replace three pairs, keep each pair's sum, and match the totals of squares, cubes and fourth powers while changing the fifth powers. The first line by final term ends at **3,433,270,787**. On both lines six is the minimum number of changes needed to match four totals, even allowing arbitrary integer replacements. [Toggle the pairs and see their spacing](https://lucronn.github.io/prime-grid/milestones/#four-sum-swaps)

| First prime | Step | Last prime | Start the swap at row | Result |
| ---: | ---: | ---: | ---: | --- |
| 466,787,267 | 247,206,960 | 3,433,270,787 | 5 | All six prime |
| 359,459,591 | 260,660,400 | 3,487,384,391 | 1 | All six prime |
| 14,933,623 | 30,030 | 15,293,983 | 3 | Five prime |

Count rows from 1. From the indicated row, measure each offset in **sevenths of a step**. The first pair loses 416 in the sum of squares. The others add 260 and 156. All three changes cancel through fourth powers.

| Original offsets | New offsets | Change in squares | Change in cubes | Change in fourth powers |
| --- | --- | ---: | ---: | ---: |
| 0, 56 | 4, 52 | −416 | −34,944 | −2,522,624 |
| 7, 28 | 2, 33 | +260 | +13,650 | +568,880 |
| 42, 49 | 36, 55 | +156 | +21,294 | +1,953,744 |

The fifth total rises by **1,965,600** in these units. By the binomial theorem the difference on the actual primes is 1,965,600 times the fifth power of the unit. Translation leaves the difference intact. Reflection reverses its sign.

**Why ten placements suffice.** Split the six original rows into three pairs. In doubled units write them as c ± d, so c is fixed by each pair's sum. The changes in the three squared distances must sum to zero and their dot product with the three centers must vanish. If all centers agree the fifth powers also match. If just two agree the third pair stays fixed. With three distinct centers the changes must be proportional to (c₂−c₃, c₃−c₁, c₁−c₂). Substitution in the fourth sum determines the only possible nonzero multiplier. Checking for three rational square roots across all 25,740 pairings leaves the pattern above, in five translations and their reflections.

**Range and verification.** These new offsets cover all six nonzero residues modulo seven. If the step has only one factor of seven, one new value is a multiple of seven larger than seven. We checked every 13-prime line with step divisible by 49 and last term at most 4,294,967,296. A forward sieve in columns of width 30,030 and a backward scan grouped by residues modulo 98 agreed on 1,444 lines. Both checked the exceptional start 13 separately. Of 14,440 placements, 46 gave five new primes and two gave six. Trial division verified all 19 primes for each success. This first occurrence is for three pairs keeping their individual sums.

With four or fewer changes, Newton's identities recover the entries from the four totals. For five changes the two monic polynomials differ by a constant. All new row positions then have the same reduced denominator, whose prime factors must be 1 modulo 5. The largest possible denominator on the 1,444 lines is 16,291. Counting roots of the polynomial modulo small primes forces a divisor of the scaled constant times the denominator larger than its possible magnitude on all 255 row shapes. Two independent checks cover denominators through 16,387.

**The original line.** Exactly 122 six-entry replacements by distinct integers preserve four sums. Only one gives five new primes. Its sixth entry is 15,135,253 = 7 × 17 × 193 × 659. The 112 replacements keeping five sums and ten keeping just four exhaust this line. The least common denominator divides 30,030, and the four sums rule out factors 2, 3 and 5. Testing every divisor of 1,001 leaves 39 swaps at denominator 7, 35 at 13 and 48 at 91.

### Six-prime swaps

**December 23, 2026.** Exactly 21 of the 596 lines let you replace six primes, keep seven, and preserve the sums of powers one through five. Every successful swap moves three pairs around one prime. Two overlapping lines share a swap, giving 20 distinct sets of six new primes. The census includes every increasing 13-term prime progression ending by 536,838,145. The replacement primes can lie anywhere. [Try all 21 swaps](https://lucronn.github.io/prime-grid/milestones/#prime-swaps)

Start at **17,746,277** and take steps of **6,726,720**. The tenth prime, **78,286,757**, stays fixed. Measure distances from it in units of 517,440, one thirteenth of a step. Replace the pairs at distances 13, 26 and 39 with pairs at 6, 31 and 37. In both triples the first two distances add to the third. The identity behind the swap is

~~~text
13² + 13 × 26 + 26² = 1,183 = 6² + 6 × 31 + 31².
~~~

For any distances u, v and u + v, put Q = u² + uv + v². Taking both signs gives square sum 4Q and fourth-power sum 4Q². The centered odd powers cancel in pairs. Expanding each power after adding the fixed prime shows that the first five ordinary totals agree too.

**Why the original line behaves differently.** Make that same move about the tenth prime on the line starting at 14,933,623. The five sums still agree, but 15,118,423 and 15,275,503 are divisible by 17. Choose the second line in the viewer to see the two failures. The earlier four-sum test proves that this particular line can be recovered even when all thirteen entries are hidden.

**How we checked every shape.** Cancel the seven shared primes. In row units, write F(X) for the monic polynomial with the six removed row numbers as roots. Newton’s identities force the six inserted positions to have polynomial F(X) − C. Its roots share a reduced denominator d that divides the step. Every prime dividing d is 1 modulo 6. The 1,489 possible step multiples of 30,030 give 577 possible denominators, including one.

Translation and reflection reduce the 1,716 ways to choose six rows to 416 shapes. For the 376 asymmetric shapes we paired roots modulo cubes of prime powers dividing d. Only one candidate pair in lowest terms survived. Its polynomial had just two rational roots. A separate calculation used polynomial splitting modulo primes through 113, then checked the one remaining shape by enumerating 2,402 triples. Both searches excluded every asymmetric swap.

For the 40 symmetric shapes the roots come in opposite pairs. The product (a+b+c)(−a+b+c)(a−b+c)(a+b−c) is fixed by the square and fourth sums of the distances. When this product is nonzero, take each prime power dividing the denominator in turn. Its fourth power must divide a single factor after scaling to integers. Two searches excluded all 34 shapes with nonzero product. The other six have a+b=c. Enumerating their equal-Q distances and checking the actual primes gives the 21 swaps above.

**If only four totals must match**, changing five entries is impossible on every one of the 596 lines, even with integer replacements. For six changes we found 7,507 rational swaps with any least common denominator through 1,489. Just ten change the fifth total, all translations or reflections of one pattern. Every one of the 5,960 placements on the recorded lines inserts at least one composite. Testing the higher prime powers allowed by the grid added 64 swaps, all keeping five totals. Larger denominators with several different prime factors remain open in general. [See the two successes beyond the grid](#the-first-four-sum-swaps)

### Four sums of thirteen primes

**December 23, 2026.** You can change every one of the 13 primes and keep the same sum, sum of squares and sum of cubes. On the board below we did that twelve times, using a fresh set of primes each time. All 169 primes are distinct. Column A starts at 14,933,623 and advances by 30,030. Each replacement stays within 14,610 of the original prime in its row. [Try the 79 matching paths](https://lucronn.github.io/prime-grid/milestones/#prime-paths)

Choose one prime in each row. Every number in the second column of the table counts paths satisfying that condition and all the ones above it.

| Condition | Paths remaining |
| --- | ---: |
| One choice per row | 302,875,106,592,253 |
| Sum of primes = 196,479,439 | 30,092,973,427 |
| Sum of squares = 2,969,715,662,360,317 | 79 |
| Sum of cubes = 44,888,658,676,306,153,618,351 | 13 |
| Sum of fourth powers = 678,550,821,526,548,913,068,213,241,453 | 1 |

The 79 paths are 66 that mix columns and 13 straight columns. Each mixed path uses at least six columns. The cube sum rules out all 66. The fourth sum selects column A. The viewer recalculates the four totals with exact integers whenever you change a prime. Expand a sum to compare the last digits.

**A three-bit check.** Among the 13 columns, divide the sum of fourth powers by seven. From A to M the remainders are **5, 6, 6, 3, 3, 6, 6, 6, 3, 6, 2, 3, 6**. Only A gives 5. Every smaller modulus has a collision. If you start from all 79 paths and skip cubes, the smallest modulus for the fourth sum is 61, with remainder 19. These short checks depend on the board.

**Construction.** Start at 15,113,803 and add six times each of the following offsets to get column B.

~~~text
−13,426   −9,864   274   9,316   13,700
±4,949    ±21,549    ±24,786    ±30,005
~~~

The first five offsets add to zero and their cubes add to zero. Opposite pairs cancel in both odd powers. All thirteen squared offsets add to 182 × 5,005², exactly as in A. Expanding the powers after adding the center proves the three equalities. Each new column uses a different set of five and four pairs.

**Checks.** We combined choices in the first six rows with choices in the other seven by matching the missing sum and square sum. Splitting by alternating rows and changing the origin gave the same 79 paths. We checked their remaining totals using the prime values themselves. Also, among all 78 pairs of columns, no proper nonempty subsets of equal size have the same first three totals. The spacing study concerns these ordinary primes. The prize search still needs a way to select likely primes at 100 million digits.

**What if every prime is hidden?** For this particular progression, the four exact totals identify the original set among all sets of thirteen distinct primes anywhere. The order of the primes is free. The board proves that even replacing every prime can preserve the first three totals.

The unrestricted test uses the mean 15,113,803. A bound from the first four centered sums and residue checks at 2, 3, 5 and 7 restrict every prime to a position 15,113,803 + 210y with |y| ≤ 1,011. There are 543 such primes. Earlier enumerations excluded any different set retaining two or more original primes. They also showed that any other solution has at most four positions of a given remainder modulo 11 in y, and at most two modulo 13.

Two programs checked the remaining cases by grouping whole remainder classes at 11 and at 13 respectively. The original y values are multiples of 143. After removing shared primes, the sum of the kth powers of the new y values must be divisible by 143 to the kth power, for k from 1 through 4. Both programs found identical lists of remaining choices.

| Originals shared | New sets before these divisibility checks | Passed all four checks | Can match the exact sum | Also squares | Also cubes |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 895,717,133,457,632 | 107 | 37 | 0 | 0 |
| 0 | 21,865,255,121,868,567 | 2,504 | 57 | 1 | 0 |

The sole disjoint list reaching the square sum is below. Its cube sum exceeds the required total by 974,918,916,972,000. Using the tenth original prime, 15,203,893, as the origin gives a further equality. The fourth powers of the distances to that prime add up to 12,549,181,484,668,939,110,000 for both lists.

~~~text
14,936,563   14,960,293   14,985,283   15,029,383   15,078,313
15,090,073   15,098,263   15,137,533   15,165,043   15,204,523
15,230,353   15,250,933   15,312,883
~~~

### Mirrored prime lines

**December 23, 2026.** Two more 13-prime lines have the mirror image of the original square’s five eligible columns. Each step is divisible by 30,030, so the primes 2, 3, 5, 7, 11 and 13 rule out entire columns. Reversing left and right on the two new squares aligns their five remaining columns with the original offsets −6, −2, 0, +4 and +6. [Flip the grids](https://lucronn.github.io/prime-grid/milestones/#prime-mirrors)

[![Three 13-prime lines and their overlays. Gold marks matching prime positions outside the center column.](docs/prime-mirrors.png)](docs/prime-mirrors.png)

| Sample leader | First center prime | Step down | Primes | Side sites left after screening through 719 |
| --- | ---: | ---: | ---: | ---: |
| Original | 14,933,623 | 30,030 | 35 | 26 |
| First panel | 2,829,529,607 | 19,549,530 | 30 | 29 |
| Second panel | 3,231,516,647 | 28,828,800 | 27 | 23 |

In the original coordinates the three common side positions are **row 7 at +4, row 8 at −6 and row 11 at −6**, counting from one. Ten side positions survive division through 719 in all three squares. Shuffling the prime labels among the surviving cells in each square gives 10 × (22/26) × (17/29) × (14/23) = **3.02 expected overlaps**. The exact chance of at least three is 65.09% under this model. We chose the squares for their density.

The two panels covered 2,684,190,726 through 3,221,028,870 and 3,221,028,871 through 3,757,867,015. Two traversals found 121 and 102 complete 13-term windows across all possible steps. We chose center columns coprime to 30,030 in increasing order, at least seven positions apart, then kept the earliest line per column. The resulting 47 and 39 squares had disjoint cells. Both the 23 and 719 divisor cutoffs ranked the densest retained square first in each panel.

Among squares tied on the number of surviving neighboring cells at 23, the deeper cutoff predicted the denser square 49 times and missed nine times in the first panel. It got 13 right and 16 wrong in the second. The remaining 46 comparisons tied. On a separate sample above 70 trillion the deeper ranking found 103 neighboring primes versus 93, with 308 versus 280 cells to check. The results give no consistent gain per primality test.

### Nine prime pairs

**December 23, 2026.** We checked every start from 1 through one trillion at the 13-prime line’s spacing of 30,030. Among pairs of columns up to 12 places apart, a single run reached eight rows. It continued to **nine**. Start with **713,747,849,123 and 713,747,849,131**. Add 30,030 to both eight times. These 18 primes are the only primes in the 13 × 13 square centered on 713,747,969,247. The left column breaks immediately above and below at multiples of 17 and 29. [Explore the nine pairs](https://lucronn.github.io/prime-grid/milestones/#nine-pairs)

The seven-row and nine-row examples both start at **1,583 modulo 2,730**. That remainder gives 8 modulo 105. From the left prime, offsets +2, +4 and +6 must be divisible by 5, 3 and 7 respectively. All four odd offsets give even numbers. Since 30,030 is a multiple of 2,730, the same argument proves the two primes are consecutive in every row of both runs.

[![Seven pairs and nine pairs eight apart. Every intervening number has a divisor shown in its cell.](docs/nine-pairs.png)](docs/nine-pairs.png)

| Gap | Runs of at least seven rows | Seven-row windows | Longest run |
| ---: | ---: | ---: | ---: |
| 2 | 2 | 2 | 7 |
| 4 | 3 | 3 | 7 |
| 6 | 1 | 1 | 7 |
| 8 | 7 | 9 | 9 |
| 10 | 3 | 3 | 7 |
| 12 | 3 | 3 | 7 |

Two sieves checked all six even gaps independently. One eliminated small divisors over repeated blocks of starts. The other built single columns first, matched them horizontally and sieved the remaining row indices. They agreed on all 21 seven-row windows. The nine-row run contributes three of those windows. Direct trial division verified every prime in the 19 runs. The first start in each window determines whether it falls within the trillion-start limit.

At this same spacing we found **11 single columns of 13** through one trillion starts, counting overlapping windows. The original 35-prime square still leads. The ten other centered squares contained 15 to 20 primes. The published minimum-spacing examples extend to 16 primes, the limit imposed by 17. We verified all 58 terms in the four examples of lengths 13 through 16. [Published starts](https://oeis.org/A033189) · [Minimum steps](https://oeis.org/A033188)

### Seven prime pairs

**December 23, 2026.** A full prime center column at spacing 30,030 rules out a second full column in the same 13 × 13 square. There are only six positions on either side of the center, and two full columns would have to be eight or ten places apart. The row divisible by 17 in a column starting at a has zero-based index 2a modulo 17. For 13 primes this index must be 13, 14, 15 or 16. Only gaps eight and ten among the six even choices shift that index by at most three places around the cycle. The exceptional start 17 fails at its fifth term, 120,137 = 19 × 6,323. [See the four forced breaks](https://lucronn.github.io/prime-grid/milestones/#thirteen-primes)

Across 1 through 536,838,145 the longest pair of columns at step 30,030 lasts **seven rows**. It occurs once, starting at 13,064,633 and 13,064,641. Every row adds 30,030 to both numbers. The primes in each pair are consecutive. Offsets +2, +4 and +6 from the left prime are divisible by 5, 3 and 7 respectively. Every other intervening number is even. [See all seven pairs](https://lucronn.github.io/prime-grid/milestones/#seven-pairs)

| Fixed prime positions within 13 columns | Longest run in rows | Occurrences at that height | Earliest start | Offsets |
| ---: | ---: | ---: | ---: | --- |
| 1 | 13 | 1 | 14,933,623 | 0 |
| 2 | 7 | 1 | 13,064,633 | 0, 8 |
| 3 | 4 | 13 | 264,881 | 0, 8, 12 |
| 4 | 3 | 2 | 8,096,107 | 0, 6, 10, 12 |
| 5 | 2 | 7 | 165,701 | 0, 2, 6, 8, 12 |

Two independent sieves checked all 28 possible patterns, combining columns first in one scan and rows first in the other. Each occurrence is identified by its smallest prime and its horizontal offsets. This counts arithmetic progressions even if they wrap on a particular display.

In two new ranges from 1,610,514,436 through 2,684,190,725 the scans found **3,484 four-row blocks**. Each range used 32 blocks of nearly equal length. All gaps used the same starts, with room for seven rows and twelve extra positions in each block. [Compare the gaps](https://lucronn.github.io/prime-grid/milestones/#pair-gaps)

| Horizontal gap | Predicted share of four-row blocks | First range | Second range |
| ---: | ---: | ---: | ---: |
| 2 | 10.41% | 192 | 159 |
| 4 | 10.39% | 180 | 161 |
| 6 | 21.81% | 405 | 340 |
| 8 | 17.56% | 334 | 313 |
| 10 | 19.85% | 384 | 352 |
| 12 | 19.98% | 368 | 296 |

The prediction weights each gap by how many starting residues avoid small prime divisors at every position. At gap eight the eight sites occupy just five different residues modulo 17. Gap eight took 18.57% of occurrences, 1.90 percentage points above an equal share. Resampling the blocks 10,000 times gave a 95% interval of +0.59 to +3.21 points. Gap six led the combined sample. Only one block reached seven rows, at 2,476,305,439 with gap ten. These frequencies describe groups of ordinary primes. The search cost estimate uses the existing single-candidate odds. [December 23 research index](research/INDEX.md#2026-12-23)

### The 13-prime square

**December 22, 2026.** The saved line runs from **14,933,623** to **15,293,983** in twelve equal steps of **30,030**. It is the only run of 13 primes at the smallest possible spacing through 536,838,145. A 13 × 13 square centered on **15,113,803** contains the entire line and 22 other primes. Across all positive spacings, the scan found 494 runs of at least 13 primes. Counting every 13-term window in longer runs gives 596 centered squares. [Trace the 13 primes](https://lucronn.github.io/prime-grid/?example=thirteen) · [See the square](https://lucronn.github.io/prime-grid/milestones/#thirteen-primes)

| Which 13 × 13 squares qualify? | Cases checked | Highest prime count | Next highest |
| --- | ---: | ---: | ---: |
| A full prime line in the center column | 596 | 35 | 32 |
| A full prime line in any column | 7,748 | 35 | 34 |

The saved square alone reached 35 in both comparisons through 536,838,145. At width 30,030, the scan of 536,281,258 distinct squares found 34 with more than 35 primes and 35 with exactly 35. The leader contains **40 primes** around **440,177**, with ten primes in the center column. [View the record](https://lucronn.github.io/prime-grid/milestones/#square-record) · [Explore the 13 primes](https://lucronn.github.io/prime-grid/patterns/#lines)

**How unusual was 35?** Holding all 6,524 known line primes fixed, we screened the surrounding cells for divisors through 719. We then modeled a shuffle of the remaining prime labels within each range between consecutive powers of two. The model ranked the saved square first with 31.79 expected primes, followed by 30.42 for the square that actually scored 32. Allowing for overlapping squares, the chance that at least one of the 596 would reach 35 was about **14%** under this model. We chose the crop and threshold after seeing the line, so this is a retrospective comparison.

Every row adds 30,030, the product of 2, 3, 5, 7, 11 and 13. Each of those primes divides either every number in a column or none of them. In the saved square, only columns at offsets **−6, −2, 0, +4 and +6** survive these six divisors. Trial division of all 169 cells in each of the 69 squares with at least 35 primes found **32 with that arrangement** and **37 with its mirror**, including the record. [Compare all 69 squares](https://lucronn.github.io/prime-grid/patterns/#squares) · [December 22 research index](research/INDEX.md#2026-12-22)

## December 20, 2026 · A reproducible width scan

The browser test searches around 332,268,407. It checks that the same six numbers form a line at two adjacent widths, and verifies every prime in the longest runs and the twelve shared groups shown in the interface.

### Checking a pattern on new numbers

The longest run found in the eight test windows contains nine primes at width 510,510. They are seven rows apart, so the absolute step Δ is 3,573,570.

To test a step, take the 500,000 integers from 500,000,000 through 500,499,999. Remove every integer with a prime factor at most 997. The baseline is the fraction of survivors that are prime. For each step, keep only survivors n for which n + Δ, n + 2Δ and n + 3Δ are all prime. Then check n.

| Sample | Primes | Eligible integers | Prime rate |
| --- | ---: | ---: | ---: |
| All sieve survivors | 24,975 | 40,832 | 61.17% |
| Nine-prime run, Δ = 3,573,570 | 469 | 782 | 59.97% |
| Six-prime shared run, Δ = 262,140 | 119 | 193 | 61.66% |

The longest run fell 1.19 percentage points below the baseline using unrounded counts. The shared run finished 0.49 points above it with only 193 eligible integers. These are descriptive results from one interval. Seeing the same primes at two widths gives one observation of that sequence.

The test recomputes the counts with an independent ascending sieve in Python. [Reproduction code](tests/check_dashboard.py)

## December 19, 2026 · Thirteen primes in a column

At width 30,030, a vertical run passes through 15,113,803. Its members are 14,933,623 + 30,030k for k from 0 through 12. The previous term, 14,903,593, is divisible by 29. The next, 15,324,013, is divisible by 19.

The step is the product of 2, 3, 5, 7, 11 and 13. Every term shares the starting value’s remainder modulo each of those primes. This makes some long runs easier to find and motivates the sieve comparison above.

[View the original pattern finder result](docs/thirteen-primes.png)

## December 18, 2026 · Mirror pairs and small factors

An early experiment compared pairs at equal offsets from a center. At center 8,211, 158 of 2,600 pairs were both prime. The two numbers had the same remainders modulo 7, 17 and 23. Screening those factors reduced the apparent lead over other centers from 2.81 percentage points to 0.42 in the first grid.

![Mirror-pair counts across centers, with a second grid and a comparison after screening small factors.](docs/mirror-pairs.png)
