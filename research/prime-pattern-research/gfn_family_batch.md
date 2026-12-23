# Sharing middle-transform roots across independent prime tests

## Protocol before the batch study · December 22, 2026

Keep each prime test's own exponent, checks, signed image, carry and
draws. The transform bank of the current K method depends only on
the small prime q. The digit scale and carry can differ across users
of the same bank. Group eight unrelated work images and order their
middle blocks by q and a short run of rows. Share a bank address
across jobs using q. Test whether this moves enough work off the
critical path to justify changing a full prime test.

* Give a deterministic lower bound on how many jobs can be batched
  by matching three of five variable fields within each nominal
  quota block. All jobs already have six fixed fields. Use only
  set sizes and the previously published quota. Require independent
  instruction bits. Charge the mixed-step price only on the first
  312,013,152 eligible steps per participating primary. Hold every
  other fee including confirmation and recovery fixed to compute
  a sensitivity. There is no private finishing exponent.
* Compare four versions of one physical K middle pass. K launches
  eight ordinary middle kernels in job order. G uses one launch
  with descriptors in job order and canonical shared root addresses.
  D and I both use the same field order with eight adjacent rows
  per job. D retains per-job copies of the root tables. I uses one
  physical table for each field. The principal contrast is I versus
  K. I versus D tests the benefit of common addresses in the same
  instruction and data schedule. G tests the batching effect.
* Use one set of eight jobs with all eleven fields in common and
  another with exactly nine in common and sixteen private fields.
  Use the production signed transforms and new deterministic dense
  inputs passed through the ordinary forward columns. These are
  arithmetic fixtures. No new survival data. Keep the original
  43-bit outcomes and reserved tags sealed. Check all output
  words against K plus guards, a deliberately wrong permutation,
  agreement of q and the complete bank initializer. Verify the
  exact address partition, syntax, virtual memory operations and
  remote worker locally. Require at least three 256-thread blocks
  per SM with no local memory in both timed kernels on the T4.
* One supervised free T4 only with a zero initial balance and
  independent lease watchdog. Restore inputs outside the clocks.
  For each geometry warm all four orders then use four balanced
  orders repeated four times with four timed repeats per cell.
  Record CUDA event and host times. Include all scored rows.
  An integrated pilot for I requires at least 30 microseconds
  saved per job against K on each clock for both geometries,
  faster halves and relative orders, and wins in at least 12
  of 16 rounds. Require positive pooled savings vs D and G for
  both geometries to attribute a gain to shared root addresses
  with reordering. Also report G and D vs K. A negative outcome
  retires this specific schedule. Revisit a control only if it
  meets the same timing requirement. Even success requires a
  separate integrated timing with independent draws and carries,
  recovery, memory and restart checks, and replication before
  repricing the search.

## Supply and addresses

For a fixed quota block, process all groups with three common
variable fields, then two, then one, then zero. In each phase
remove eight jobs whenever they all contain the same t-subset
of the 58 possible variables. At termination each t-subset has
at most seven remaining jobs. Every remaining job contains
\(\binom5t\) such subsets, so the remainder is at most
\(\lfloor 7\binom{58}t/\binom5t\rfloor\). The first stage gives
21,599. A stronger bound uses the actual [column construction](gfn_discovery_parity_grid.md).
Every job has a column of three variables in a list of 2,675.
Thus at most \(7\cdot2675=18725\) jobs can remain after removing
the groups sharing at least three variables. The later stages can
use any of the five variables. For quota n, round \(n-\text{remainder}\)
up to a multiple of eight. Sum over fifteen blocks of 100,000 jobs
and one of 82,313. The limits apply to every filled list.

| Shared fields at least | Remainder per block at most | Jobs in groups of eight at least | Microseconds per step for 1% total |
| ---: | ---: | ---: | ---: |
| 9 | 18,725 | 1,282,792 | 75.228 |
| 8 | 1,157 | 1,563,880 | 61.706 |
| 7 | 81 | 1,581,032 | 61.037 |
| 6 | 7 | 1,582,312 | 60.988 |

The last column uses 1% of 95,411.991247 T4-years divided by
the number of participating jobs times 312,013,152 steps. If
every group in the first row saved 30 microseconds per step
on that basis, the gross change would be 380.493 T4-years.
The counts concern eligible jobs. Concurrent scheduling, joint
faults, recovery, and memory beyond the middle still need pricing.

The [generator](gfn_family_batch.py) clones the K kernel,
substituting a block address and two offsets read from a 704-byte
constant array. The x dimension and z dimension concatenate to
the original 512 block positions. For G use 512 by 1. D and I
use 8 by 64. Dimension y selects one of 88 descriptors. Each
descriptor owns the original field offset at a separate work
address. Within the field, the row permutation covers 512 rows,
and every row accesses 128 disjoint strips of 32 words. The two
directions permute the same strips. The [trial](gfn_family_batch.cu)
checks the field bijection and q match before upload. A duplicated
owner and a pair of swapped banks must both fail. A whole-job
rotation of the reference must give a comparison fault.

Each canonical bank depends solely on q. Its storage is 2,831,232
bytes. If every bank were transferred once, merging seven extra
copies for nine or eleven common fields would remove 21.2631 or
25.9882 MiB per job. At 320 GB/s these amounts correspond to
69.675 or 85.158 microseconds. Cache misses, overlap and transfer
rate need measurement. The test allocates 2,464,137,220 explicit
device bytes for three padded buffers, 88 banks and a mismatch
flag. The original kernel takes eight launches, using one common
set of banks when all jobs have the same fields. With only nine
fields in common G changes both bank addresses and launch count
relative to K. I versus D changes just the address of duplicate
banks. I versus G changes row ordering and tile size.

Clang's sm_75 device-only build gave 1,901 and 1,909 virtual
instructions for K and the batched kernel. Both issue two block
barriers, two warp barriers and 16 global stores. The first
preflight looked for an unsigned store mnemonic. Inspecting the
listing showed the bitwise 32-bit mnemonic in both kernels.
The corrected preflight checked that operation, the descriptor
load, all six kernel entries, host syntax and isolated worker.
The independently checked source manifest was
`4e3371a36ef276a99ef794266b0e05782a72a5073bcc91556db5690f2b252918`.

## First T4 result

The [replay](gfn_family_batch.py) passed the independent K output
checks, three resident blocks per SM, 80 registers per lane,
17,408 shared bytes, zero local memory, and a clear release meter.
The numbers are averages in microseconds per job, including all
16 scored rounds. Parentheses give round wins against K.

| Common fields | Clock | K | G | D | I |
| ---: | --- | ---: | ---: | ---: | ---: |
| 9 | GPU | 1112.999 | 1072.623 (15) | 1143.913 (2) | 1101.836 (10) |
| 9 | Host | 1114.310 | 1073.906 (15) | 1145.214 (2) | 1103.226 (10) |
| 11 | GPU | 1106.260 | 1071.106 (13) | 1146.568 (2) | 1090.366 (13) |
| 11 | Host | 1107.884 | 1073.266 (13) | 1150.932 (2) | 1097.838 (12) |

Shared table addresses saved 42.077 and 56.202 microseconds on
the GPU compared with separate copies using the same interleaving.
Interleaving itself lost to G. Only G passed the prespecified
control gate, saving 40.376 and 35.154 microseconds on the GPU.
The worst half or relative order saved 30.126 and 15.589
microseconds on that clock. These are isolated kernel measurements.

Attempt `14188ba325354949997a71eb8d82796e`, report
`51780811cb1ef010b6637b77477e19f37f66b0edcc24c82a5b4c69255d668eb0`.
Build 7.001 s, trial 13.900 s, verified release 30.835 s, eight
meter checks, .011306 estimated CU and zero billed. A fresh
reading gave zero assignments and zero rate.

## Diagnostic before the second timing

Use a fresh free T4 allocation and a new input seed. Reverse the
order of the original geometries and add six common fields. The
new eight sets are disjoint outside the fixed six. Use the same
compiled descriptor kernel for all three challengers. Keep K and
G as before. A launches the descriptor kernel separately on each
job with the same data and bank addresses as K. J uses one launch
in job order with independent bank copies. Thus A against K
isolates the kernel change, G against J isolates root addresses,
and J against A on the nine- and six-field fixtures isolates
launch grouping. Record both native instruction profiles if the
toolkit supplies them. Use the same paired timing, restoration,
damage checks and all-word validation. Keep the same quantitative
gate from the first timing on all three geometries. If A and G
both qualify, prefer A for integration unless G consistently saves
at least ten additional microseconds on both clocks. This accounts
for the unmeasured coordination cost of eight simultaneous jobs.
Any integrated confirmation requires the full carry, checkpoint
and recovery schedule. No rate change from this diagnostic alone.

Independent review found one of the four orders lost on the
eleven-field case, even though both relative orders won on
average. Before launching the diagnostic, expand the four-order
design to all 24 permutations of K, G, J and A. Counterbalance
the early and late halves, with 18 of 24 wins replacing the
equivalent 12 of 16 requirement. Keep four warmup orders.
On A the first eleven table entries are the identity map.
Each of the eight calls receives K's own data and bank pointers.
G and J retain the original per-job ordering across all 88
entries. The kernels themselves remain identical to the first
trial. Each geometry gets a distinct fresh input.

## Repeated T4 result

The [second allocation](gfn_family_batch_repeat.py) passed both
resource checks and all signed comparisons. It executed all 24
orders at each of the three geometries. The means below are
microseconds per job. The final two columns show the smallest
average saving for G across the halves and relative orders, then
the number of rounds in which G beat K.

| Common fields | Clock | K | A | G | J | Worst G saving | G wins |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 11 | GPU | 1106.109 | 1110.636 | 1093.327 | 1093.198 | 7.751 | 20 |
| 11 | Host | 1107.874 | 1112.390 | 1094.933 | 1094.982 | 7.996 | 20 |
| 9 | GPU | 1105.456 | 1098.786 | 1094.799 | 1094.193 | 4.705 | 17 |
| 9 | Host | 1107.336 | 1100.897 | 1097.196 | 1096.216 | 3.812 | 17 |
| 6 | GPU | 1105.602 | 1089.829 | 1089.557 | 1094.892 | 10.652 | 18 |
| 6 | Host | 1114.208 | 1091.690 | 1091.676 | 1097.017 | 10.430 | 20 |

The isolated G speedups on GPU were 1.01169×, 1.00973× and
1.01473× in table order (1.1555%, .9640% and 1.4512% less
time). The repeat failed the 30-microsecond gate for every
variant. With 11, 9 and 6 fields shared, respectively, the
GPU savings from replacing J's separate tables by G's common
addresses were −.130, −.606 and 5.334 microseconds. The kernel
change alone, K to A, saved −4.527, 6.669 and 15.773. G beat
A by 17.308, 3.987 and .271 microseconds. For the nine- and
six-field cases, moving from A to J while keeping the same
addresses saved 4.593 and −5.063 microseconds. Every component
contrast changed sign or was small in at least one case.

Both kernels used 80 registers, zero local memory and 17,408
shared bytes with three blocks per SM. K matched the archived
instruction and control bytes. The generated batch kernel
increased visits from 1,327 to 1,332, encoded spacing from
2,825 to 2,850 and wait sites from 61 to 62. Both retained
49 root sectors per warp and 520 logical root bytes per lane.
The physical-CTA ordering and L2 misses are unobserved.

With 1,582,312 jobs the nominal conversion is 15.644477 T4-years
per microsecond saved. Even a transfer of the entire 10.657 to
16.045 microseconds from the GPU means to every eligible step
would remove only 166.72 to 251.01 years (.175% to .263%) before
any added coordination or recovery. At the smallest half/order
gain on either clock, 3.812 microseconds, that sensitivity is
59.64 years. These values assume timing transfer across all
field geometries and long powers. Neither the grouping contrast
nor the root-address contrast establishes such a transfer.
Retire the eight-job schedule under the frozen rule. Keep
95,411.991247 conditional T4-years. The two timed tests covered
only the middle arithmetic, with synthetic signed coefficients.

In the first 11-field trial, G lost 26.161 microseconds per job
on GPU when the arms ran in the order KGID. That motivated
the 24 orders in the repeat. An
independent sum from the timing rows in integer units reproduced
the mean savings in both runs. Seventeen altered result tables
per trial failed validation, including swapped order, missing
round, incorrect resource counts and nonfinite timing.

Second source manifest
`3370ee3af3c904ba90d81e4338c16e2781b247764cdc75886b8ca9decb2273d0`.
Attempt `423ffcef18064a2198bbff9676031b1e`, report
`2ad1ed41387952b80217349581c78a233f6f7a381f03b75d1a16b029f64cf9f1`.
Build 5.756 s, trial 28.902 s, confirmed release at 44.126 s,
twelve meter checks, .016180 estimated CU, zero billed.
A fresh meter showed zero assignments and zero rate. Both
controllers together used 14.93 CPU seconds on one low-priority
M4 thread with peak 176,144,384 bytes, excluding development
and separate verification.

## Replay

Use the [pinned single-threaded environment](gfn_discovery_prefix42.md#reproduction)
with google-colab-cli 0.8.1 for meter access. The verification
commands read only the local archives. Invoke either driver
without arguments for its local source and compiler checks.
The generic incidence calculation in the first driver uses
21,599 for three variables. The direct 2,675-column argument
above gives the stronger value 18,725.

~~~sh
python -B gfn_family_batch.py --verify 14188ba325354949997a71eb8d82796e
python -B gfn_family_batch_repeat.py --verify 423ffcef18064a2198bbff9676031b1e
python -B gfn_family_column_slots.py
~~~
