# Can the sender shorten a carry on the deployed T4 prime test?

## Protocol before compiling · December 24, 2026

The [M4 consecutive-column speedup](gfn_family_four_sign_seam.md)
raises a question about the [B implementation](gfn_family_column_middle.md).
The signs, neighboring columns and merged fixed-field reductions
are already present on the GPU. One remaining dependency is the
six-word transfer to the next lane. Try moving the odd multiply
to the sender, preserving every intermediate digit at the receiver.
The [previous biased receiver](gfn_discovery_pivot_native.md)
used a different basis and paid for both low products after
arrival. Test the original scale and keep the checkpoints identical.

* Start with the deployed B exterior and its two dispatch slots,
  original transforms, ordinary exits, scales, projection, parity
  and eleven residue planes. Compare six builds per d. Use
  paired constant products, direct products on the five- and
  six-term rows, and direct products on all rows. Cross each
  with original versus encoded transfers. This separates the
  effect of changing dot products from the shorter dependency.
  Use the d = 484 and 538 controls with both multipliers.
* Prove that the encoded predecessor recovers the exact signed
  word, including negative ties and wrap. Check the host arithmetic
  with undefined-behavior checks, exact products, ordinary powers
  on short rings and wrong-input controls. Preserve the same
  checkpoint representation and the existing redraw rules. Check
  the generated launches for a full multiplier script.
* Compile with the pinned SM75 toolchain using one low-priority
  core, 1 GiB of guest RAM and no GPU or Colab time. Verify
  unchanged sources outside the carry, the archived d = 484 B
  instructions, both disassemblies against the compiled images,
  barriers, memory accesses, occupancy and spills. Include the
  partial last block of the exit and one successful grid poll.
  Evaluate 1,584 steps at the first mixed word and both extreme
  interior counts crossed with both final multipliers.
* Require both summed and peak instruction visits and encoded
  issue spacing to fall and wait sites to stay level or fall on
  every case for an unqualified static improvement over B.
  For a tradeoff compute the additional cost per wait that
  erases any spacing advantage. Compare each sender to its own
  dot-product control. Static improvements would justify only
  a timing experiment. Keep the price and discovery odds fixed
  until matched elapsed tests and independent replication.

## Follow-up after the six builds

Direct products on five and six inputs (dots) cut 36 instructions,
nine spacing units and one wait per ordinary carry. The whole step
gained 160,000 waits. Inspection of the d = 484 multiplier-one
disassembly found an additional wait mask at the loop's VOTE.ANY
instruction. That site alone runs 180,480 times per resident step.
The compiled column paths also changed despite identical source.
A component count can give the wrong sign for this experiment.

Before further builds, take **all four** single changes to the dots
choice of row lengths. Remove either five or six, or add either
two or eight. Use ordinary transfers in all four. Retain the
same two plans, checks, scripts, extrema, control and decision
rule. Count all the first six variants alongside these exploratory
neighbors. Check the decomposition of the wait difference for dots
in both plans and both multipliers, including the grid and the
back edge. A win on one of the two plans alone fails the rule.

## Results

**All nine alternatives missed at least one condition.** The
[generated implementations](gfn_family_sender.py) use the
same eleven physical residues and put the ordinary digits
back into the pipeline at every step. In each of the three
matched pairs, moving part of the calculation to the sender
cost six more instructions per regular carry. The best
summed spacing improvement over the deployed path was 0.821%.
It came with 3.486% more wait sites. No elapsed GPU saving
is established.

### Exact transfer

Take $R=2^{32}$ and $L=R/2$. For any fixed field q here,
$q=1\bmod 2^{19}$, so $b=2-q$ satisfies $bq=1\bmod R$.
Let C be the centered radix, p the current lift and f the
ordinary signed predecessor **after** the parity adjustment.
Write $[x]$ for the representative in $[-L,L)$. The usual
projection returns

$$
 w=(Cp+f-qz)/R,\qquad z=[b(Cp+f)].
$$

Send $[bf]$ and form $z=[(bC)p+[bf]]$ at the destination.
The one low bit of f used for parity is preserved. Negating
at the wrap gives the right encoded sign because multiplication
by b is linear modulo R. The [clean-word bound](gfn_discovery_parity_check.py)
gives $|f|<L$. Multiplication by the odd b permutes the words
and fixes $-L$ as its unique preimage. The encoded word can
therefore also be negated in the signed exit code.

The receiver still needs w. Add $L-1$ to $Cp$ before
subtracting $qz$. The result is exactly $Rw+(L-1-f)$, with
$0\le L-1-f<R$ for **every** signed f. Reading the high word
as signed gives w, including at either endpoint. The 64-bit
unsigned arithmetic implements wrapping sums. Clean w fits
a signed word by the original projection bound. As in the
[earlier reduction](gfn_discovery_pivot_native.py), the device
uses a signed wide multiply-add and the host uses C++.

The [host checker](gfn_family_sender_check.py) compared 8,640
signed projection results and 3,200 complete 16-position-ring
rows, including 35,200 emitted words. Both plans used both
starting multipliers. Sixteen distinct connected squares
agreed with exact arithmetic. All 80 injected parity and wrap
faults changed the required outputs. The extreme $-L$ case
is a projection check. It is outside the clean wrap domain.
The C++ branch ran under the undefined behavior sanitizer.
Only compilation and disassembly exercised the PTX path.

### Compiled costs

All 20 linked builds passed the two disassembler and cubin
checks, embedded dispatch tables, non-carry kernel digests,
barrier and traffic assertions, resource bounds and zero-spill
checks. Both multiplier-one and multiplier-three resident
instruction sequences on the d = 484 control matched the
archived B digests. The common launcher replay for each d
recorded 2,098,476 launches across 1,048,576 steps using
host stubs. The actual 1,584-step words after warmup contain
800 and 799 interior triplings respectively and both end in
a square.

The table gives the regular warp cost in instruction visits,
encoded spacing and nonempty wait masks. The last three
columns give the smallest percentage saving against B over
both plans and all four interior and exit choices, rounded
to three decimals. Negative savings indicate extra work.
Totals include the transforms, both column directions, grid
synchronizations with one successful poll and the final exit.
Each total is affine in interior multiplicity at fixed exit,
so testing both ends bounds every possible word.

| Mode | Direct lengths | Encoded | Regular | Sum visits | Sum spacing | Sum waits |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| base | none | no | 409 / 868 / 17 | 0 | 0 | 0 |
| dots | 5, 6 | no | 373 / 859 / 16 | 1.623% | .599% | −1.916% |
| plain | all | no | 313 / 914 / 17 | 4.322% | −.393% | −2.701% |
| sent | none | yes | 415 / 860 / 18 | −.270% | .417% | .294% |
| both | 5, 6 | yes | 379 / 852 / 18 | 1.352% | .821% | −3.486% |
| full | all | yes | 319 / 915 / 18 | 4.052% | −.115% | −3.485% |
| five | 5 | no | 383 / 862 / 16 | 1.172% | .397% | −1.916% |
| six | 6 | no | 399 / 863 / 19 | .451% | .237% | −1.576% |
| add2 | 2, 5, 6 | no | 347 / 849 / 18 | 2.794% | .797% | −3.485% |
| add8 | 5, 6, 8 | no | 339 / 907 / 18 | 3.152% | −.134% | −2.415% |

The worst peak wait counts grew for every alternative. For
dots the summed and peak counts grew 1.916% and 1.233%.
For sent, summed waits fell .294% but peak waits rose .734%.
The peak statistic replaces the sum of resident roles in
each epoch with 40 times the busiest block, separately per
metric. Adding the three separate peaks would give a different
test from maximizing a combined cost.

For summed spacing plus an extra price per wait, dots wins
against B below 11.581 spacing units per wait, both below
8.717, five below 7.673, six below 5.577 and add2 below
8.464. Plain, full and add8 already lose at zero. Sent
wins this two-term comparison for all nonnegative prices
and increases summed instructions by .270%. Relative to
their own unencoded versions, both wins below 5.221 and
full below 13.150. Thresholds are rounded, with exact
fractions in the replay. A wait mask can encounter an
already available operand. Hardware latency remains unknown.

### Why 36 fewer instructions did not settle the comparison

For dots against B, every regular, seed and skip warp loses
one wait. The inverse column gains one. The compiler changes
the output register of VOTE.ANY and adds a wait mask there
on the loop back edge. The wait differences per resident step are

$$
 -65024-32-480+45056+1280\cdot141=160000.
$$

The [audit](gfn_family_sender.py) checks this decomposition
for both plans and both multipliers. Setup, grid polling,
forward columns, idle warps and the other loop instructions
give zero net change. Across 1,583 resident steps the
difference is 253,280,000 additional wait sites. The
loop change dominates the arithmetic saving
in this metric. It is a reason to compare whole executions.

In the sent build a CS2R instruction initializes two registers
together. The selector falls at instruction 119 instead of
120. The [path count](gfn_family_ordinal_native.py) locates
the selector and the [second count](gfn_family_column_base_audit.py)
locates the loop target independently. They charge one fewer
setup visit per warp, check the shifted grid targets and
agree on the weighted count. The same checks cover the
original layout.

## Reproduction and cost

Use the [linked SM75 setup](gfn_fourth_link.md). With assertions
enabled, run the host check and [staging](gfn_discovery_compact_link.py)
on the M4, both builds on Linux ARM64 with CUDA 13.0.88,
cuobjdump and nvdisasm 13.0.85 and g++ 13.3.0, then the
[interval audit](gfn_discovery_compact_price.py) on the M4.
Use a fresh directory for builds and pass the toolkit root
as CUDA_ROOT. The experiment compiled the first six and
follow-up four in two batches.

~~~sh
python -B gfn_family_sender_check.py
python -B gfn_family_sender.py stage build
python -B gfn_fourth_link.py build build/484 --toolkit "$CUDA_ROOT"
python -B gfn_fourth_link.py build build/538 --toolkit "$CUDA_ROOT"
python -B gfn_family_sender.py audit build
~~~

One low-priority thread. The six- and ten-mode host checks
used 2.81 CPU / 3.93 wall seconds and 3.93 CPU / 6.95 wall
seconds. Staging used 2.65 CPU / 2.76 wall seconds combined.
The two initial builds and the two extensions used 92.30 CPU
/ 95.63 wall seconds together, peak compiler RSS 336,160 KiB
in a one-core, 1 GiB guest. The final audit used 4.60 CPU /
5.20 wall seconds with 109,461,504 peak resident bytes. Setup,
diagnostic checks and repeated audits are extra. No physical
GPU, Colab use, candidate outcomes or change to the
[conditional campaign price](gfn_family_intervals.md).
