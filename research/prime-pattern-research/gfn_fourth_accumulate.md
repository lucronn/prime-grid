# Feeding a running sum into the next dot in a prime-test square

## Plan before compiling the two variants · December 23, 2026

The [four-term anchor](gfn_fourth_anchor.md) saved instructions
on corrected fields, paying exactly the same number back on
ordinary fields. An independent integer pilot tested using a
shortened wide prefix to initialize each subsequent dot, shortening
every dot. For each of the two variants here **omit** the final
shortening of dot 7. Check the signed margin on the unshortened
final total. Try the four-term anchor and a single scan per child
starting from degree zero. Limit the field branch to the terminal.
Keep the ordinary chained dot on the other side of the branch.
The earlier [wide scan](gfn_discovery_rotated_mad.py) forms each
dot independently, shortens it and then adds the prefix separately.

1. Check integer intervals for the whole of each dot, the shortened
   accumulator, signed finish, joined total, root products,
   correction, both signs of the join and final fold. Verify
   against independent rotating recurrences on signed endpoints,
   alternating and random signed values. Require the test to detect
   a missing carried sum. Cover all five corrected primes and eight
   public root controls. Ordinary fields inherit the chained path.
2. Generate both actual terminal variants. Keep all nonterminal
   routines and layouts including the final inverse cuts. Verify
   both on dense signed inputs at both endpoint radices, all eleven
   fields and all coefficients against the independent CPU oracle
   under undefined-behavior detection. Run one low-priority M4
   thread with public fixtures. No VM, GPU, Colab or new labels.
3. For any later SM75 build require no spills, correct dispatch and
   lower full-interval visits and encoded spacing than the public
   implementation, with waits and memory reviewed. The five and
   six field paths have multiplicities in ratio 5:6. Treat longer
   dependency chains as a possible penalty. An integer or host
   validation cannot establish a device-time saving.

### Addition following the first compiler output

Both C++ variants passed the four dense endpoint runs. Clang's
initial virtual assembly split wide multiplication and addition,
including full 64-bit products on the shortened path. Also force
signed 32-by-32 multiply-add with a 64-bit accumulator using the
existing wide helper. Check the signed finish numerator at the
worst final dot and compare explicit and original finishes. Rerun
the matched dense checks with the scalar fallback and count virtual
instructions on each field path for the public control, both C++
variants and both explicit variants. Require all 102 explicit
operations per corrected lane to be present, without calls or
local memory in PTX. Account for branches and the ordinary side.
The linked native test still needs its own resource and timing
checks regardless of these counts.

## Results

The best virtual instruction count came from the forward scan
with explicit wide multiply-add. For the middle kernel, weighting
the two paths by the actual field multiplicities gave **22,074
versus 22,819 PTX instruction visits**, a reduction of 3.264823%.
The host arithmetic and launch checks passed. The effect on T4
time remains unmeasured.

### Arithmetic and checks

Put \(R=2^{32}\). For each signed running total z, replace it by

\[
 (z\bmod R)+(R-4q)\lfloor z/R\rfloor
 = z-4q\lfloor z/R\rfloor.
\]

This preserves the residue modulo q. Let the eight weighted
dots of one child be \(u_i\), with exclusive prefix \(U_i\).
For anchor h, the emitted signed offset at position i represents
\((U_h-U_i)/R\bmod q\). Scan backwards from h−1 down to
zero and forwards from h to seven. Each shortened accumulator
starts the next dot. The last dot goes straight to the finish.
Adding the two finished sides gives \(U_8/R\bmod q\).
Use the full correction ratio and subtract the two children’s
offsets at zero with the appropriate join signs. With h=0 the
zero offsets vanish.

For the corrected primes \(q\equiv1\bmod2^{16}\), so
\(q(2-q)\equiv1\bmod R\). Let k be the signed low word of
\(z(2-q)\). The numerator \(z-qk\) is divisible by R. Its
absolute value is bounded by \(|z|+q2^{31}<2^{63}\), checked
per field even at the unshortened last dot. The explicit path
uses a signed wide multiply-add and a high-word extraction.
The [bound and recurrence check](gfn_fourth_accumulate_check.py)
also compares the two independent high-word subtractions.
The following maxima are interval bounds over all five fields.

| Absolute bound | Anchor 4 | Anchor 0 |
| --- | ---: | ---: |
| Raw | 2,644,064,512,687,207,515 | 2,616,065,476,735,795,200 |
| Shortened | 46,485,650,629,531,647 | 45,849,843,772,689,747 |
| Finished prefix | 549,251,179 | 549,181,150 |
| Finished tail | 1,097,156,068 | 1,097,156,076 |
| Total | 1,646,407,247 | 1,097,156,076 |
| Before fold | 2,061,239,062 | 1,362,511,644 |
| Joined | 1,658,441,944 | 1,658,301,886 |

For each anchor 1,280 sign corners, 960 raw pairs and 3,200
physical pairs passed. Each rejected 160 missing-carry controls.
The two anchors produced different legal representatives from
the earlier rotation on 7 and 640 physical pairs respectively.
All residues agreed. Across two anchors, two endpoint radices
and two implementations, the dense UBSan runs checked
\(8\cdot11\cdot2^{21}=184{,}549{,}376\) signed coefficients
with damaged-root rejection. Staged storage was 55,008 bytes
with 10,528 free.

### Compiler and launch evidence

The [generator](gfn_fourth_accumulate.py) confines the branch
to the terminal. S handles the five corrected fields and T
the six ordinary fields. The [PTX check](gfn_fourth_accumulate_ptx.py)
uses the actual branch predicate and compares the opcode counts
of the other six kernels. Those counts agreed across all builds.
Each explicit S path emitted 72 products, 14 shortenings and
16 finishes as 102 signed wide multiply-adds. The ordinary
path increased by 30 virtual visits in every variant.

| Variant | S | T | 5S + 6T | Change |
| --- | ---: | ---: | ---: | ---: |
| Public | 2,183 | 1,984 | 22,819 | 0 |
| Four | 2,129 | 2,014 | 22,729 | −0.394408% |
| Four explicit | 2,012 | 2,014 | 22,144 | −2.958061% |
| Zero | 2,116 | 2,014 | 22,664 | −0.679259% |
| Zero explicit | 1,998 | 2,014 | 22,074 | −3.264823% |

Regeneration matched all five linked source manifests byte for
byte. The host recorder checked 1,584 steps, 662 transitions,
662 B calls and 2,098,476 launches for each. Matched public
SHA256 a3257be2be3fdd6bedb34093386b7900ea72a21bee4d4408a0bf609374dbfb7a
and forward explicit SHA256
20f9e55e1978de01e2af8cff1b8631197a8c8d3f8c5855addb0a7182a4313e11.

Use the [linked comparison environment](gfn_fourth_link.md)
with one low-priority thread. Supply a new writable directory
as STAGE for the last two commands.

~~~sh
python -B gfn_fourth_accumulate_check.py
python -B gfn_fourth_accumulate.py
python -B gfn_fourth_accumulate.py --explicit
python -B gfn_fourth_accumulate_ptx.py
python -B gfn_fourth_accumulate.py --stage "$STAGE"
python -B gfn_fourth_accumulate.py --verify "$STAGE"
~~~

CPU seconds on M4 were 1.69, 17.14, 16.08, 5.83, 1.05 and
6.04 in order. Wall seconds were 1.72, 19.01, 17.34, 6.24,
1.11 and 7.32. Peak resident size was 187,940,864 bytes.
No guest, GPU, Colab or new candidate labels.

The [previous native comparison](gfn_family_quartet_native.md)
showed why compiler lowering matters. The next decisive check
is a linked SM75 disassembly with independent branch tracing,
registers, spills and launch occupancy. With unchanged exterior
kernels require both weighted native visits below 14,689 and
weighted encoded spacing below 31,589, then review waits and
dependency chains. Retain the existing cost model pending device
measurements.

## Follow-up to the four linked assemblies

The first linked inspection showed higher native visit counts
on both paths in all four builds. Test whether the ordinary
join can recover that loss. Compare the better-spacing forward
source with one shortened ordinary child, then use the short
child with shared independent dots on the two paths. Keep the
public scan, or use the earlier four-term anchor on corrected
fields. On the public scan also test a simple centered finish
of one child, using the existing half fold. Inspect the native
results before spending CPU time on dense checks of any winner.
The same spill, occupancy, whole-interval and independent replay
criteria apply. Check the nominal public matrix and all cases,
using no booked GPU time.

## Native decision

**Reject all eight variants.** The forward explicit build with
3.264823% fewer middle PTX visits instead added 549 native sites
per five S and six T warps. It saved 33 wait sites on the same
basis. The [linked audit](gfn_fourth_accumulate_native.py) counts
235 extra IADD3 and 270 extra IADD3.X visits on those eleven
warps. The changes across all remaining opcodes sum to +44.
The ordinary-path penalty was present even with unchanged
ordinary expressions.

All nine builds used 80 middle registers with 17,408 shared bytes,
three resident blocks within resource limits and zero reported
stack, local and spill bytes. The linked images contained the same
48,640 dispatch bytes once and identical machine code in all six
other kernels. Two disassemblers agreed on all 63 kernels. The
public middle instruction SHA256 was
64c73dd1c23d36954f4c05277a0f47797048b36aa7149a1ca0f69d637d433801.

The address calculation loads q from the first word of the
4,404,096-byte bank selected by the field coordinate. In public,
shared and centered builds, T jumps on q greater than 1,085,276,161.
The remaining builds jump to S on the negation of q at least
1,085,276,162. A second count using contiguous instruction ranges
for each side and the shared suffix agreed with following the
branch targets. S always requested 49 loads and 16,512 logical
bytes per warp, T 48 and 16,256.

The [new join](gfn_fourth_accumulate_join.py) leaves one child
raw and shortens the second before finishing. Bounding the raw
dot by B and the shortened one by
\(R-1+\lceil B/R\rceil|R-4q|\) gives maximum finished absolute
values 1,182,745,212 and 569,373,243. Their sum 1,752,118,455
fits signed 32 bits. All eleven field bounds passed. The six
ordinary fields supplied six overflow controls on the raw
intervals. The check rejected all 24 missed high words.
All 144 raw pairs and 768 physical pairs passed with 153 changes
in representatives and zero changes in residues. The centered
comparison uses the earlier half fold in place of shortening.
Only the four original variants advanced to full dense checks.

| Middle variant | S visits / spacing / waits | T visits / spacing / waits | Whole interval Δ visits | Δ spacing | Δ waits |
| --- | ---: | ---: | ---: | ---: | ---: |
| Public | 1385 / 3001 / 48 | 1294 / 2764 / 47 | 0 | 0 | 0 |
| Four | 1443 / 3056 / 51 | 1323 / 2824 / 50 | +1.305003% | +0.825652% | +1.653103% |
| Four explicit | 1454 / 3098 / 50 | 1323 / 2815 / 49 | +1.459691% | +1.028490% | +1.102069% |
| Zero | 1447 / 3053 / 50 | 1322 / 2821 / 48 | +1.344379% | +0.782745% | +0.801505% |
| Zero explicit | 1460 / 3162 / 45 | 1323 / 2853 / 44 | +1.544067% | +1.741022% | −1.653103% |
| Forward join | 1454 / 3091 / 45 | 1353 / 2916 / 44 | +1.965943% | +1.770927% | −1.653103% |
| Shared join | 1414 / 3203 / 47 | 1323 / 2966 / 46 | +0.897190% | +2.889134% | −0.551034% |
| Centered join | 1385 / 3028 / 53 | 1296 / 2794 / 52 | +0.033750% | +0.409576% | +2.755172% |
| Anchor join | 1355 / 2995 / 53 | 1350 / 2908 / 52 | +0.523126% | +1.084400% | +2.755172% |

For every scalar corner and both pairs of real 1,584-step
intervals, the independent count adds \(6,488,064(5S+6T)\)
to (135382944144, 294038217634, 9564998986) componentwise.
Public totals are (230686116240, 498989671330, 12951768394).
These are static costs under the one-poll convention. The
device-time effect remains unknown.

### Replay

Use the [linked build](gfn_fourth_link.md#reproduction).
Generate the two directories locally, run the two build commands
on Linux, then audit the returned directories on the host.

~~~sh
python -B gfn_fourth_accumulate.py --stage inputs
python -B gfn_fourth_accumulate_join.py --stage joins
nice -n 19 python3 -B gfn_fourth_link.py build inputs --toolkit /tmp/gfn-cuda
nice -n 19 python3 -B gfn_fourth_link.py build joins --toolkit /tmp/gfn-cuda
python -B gfn_fourth_accumulate_native.py inputs joins
~~~

NVCC 13.0.88, cuobjdump and nvdisasm 13.0.85, Debian 13 arm64
and g++-13 13.3.0-16. The guest used a temporary sysroot and
RAM-backed tools from the pinned NVIDIA archives, omitting the
unused nvvm/lib64 library. Builds used 22.50 and 17.37 CPU
seconds, 22.98 and 17.77 elapsed, peak 336,456 KiB. New join
checks and staging cost 1.13 CPU seconds, audit 1.75. Setup,
transfers and pilots were additional. The one-core 1 GiB guest
was stopped and removed. No billed runtime or reserved outcomes.
