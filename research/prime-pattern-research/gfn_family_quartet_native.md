# Native test of the mirrored forward transform

## Protocol before linking · December 23, 2026

The [host and virtual instruction study](gfn_family_quartet.md)
found about 3.06% fewer non-exit PTX visits in an earlier
schedule. The sensitivity can go either way when wide products
are expensive. Check the actual linked SM75 instruction stream
against B using the [four-interval archived trial](gfn_family_column_middle.md).
Stop before paid work. Use the known d=484 composite only,
one temporary 1 GiB ARM64 guest with one CPU for compilation
and low-priority host checks, with no live GPU, Colab, 43-bit
outcomes or reserved five-set outcomes.

* Put B and Q in a single executable with the same 142 epochs,
  staged table slot, draw inputs, workspace, exit paths and
  independent reference. Give Q its own type and setup, and use
  the mirrored bank at 2,831,232 bytes per field. Each interval
  sees both launch orders, restoring the same inputs. Check
  resource and launch handles plus the archived schedule.
  Verify the 48,640-byte constant image, both disassemblies and
  the actual instruction bytes. Demand the earlier B control
  counts and investigate any drift.
* Compare the matched-width vector form and the version relying
  on ordinary C++ root loads. Include a version without explicit
  wide instructions since the prior compiler was Clang and the
  production frontend is NVCC. All use identical arithmetic and
  root words. Check both multipliers. Require zero stack and
  spills, at most 64 registers for resident and standalone
  columns and exits, and 80 for the middle with three resident
  blocks. Report discrepancies even if they invalidate a run.
* Count visits, encoded spacing, wait-mask sites, and global
  loads. Use one modeled spin poll, real role frequencies,
  1,583 cooperative calls, 1,584 middle calls, one initial and
  final column and the exit. A hardware follow-up needs lower
  total native visits and spacing than B, plus an explanation
  of any new waits or memory traffic. If a subset alone gives
  a saving, check whether it can be isolated without changing
  the residue or scale between operations. Use the observed
  code to guide any follow-up, registering it before compiling.
  No modeled savings will be applied to the campaign based on
  instruction counts.

## Signed-word comparison before testing

In addition to independently comparing residues, test whether
the same signed words emerge. Replay B and Q side by side on
the same geometric input per field and on two linked dense
squares with known parity at d=484. Count exact words and ±q
departures at the inverse boundary. Require the known-parity
steps to agree after carry on the whole state and parity plane,
and verify both against the independent oracle. An inverse-only
disagreement by q is a possible alternative representation that
must still be checked at carry.

## Results · December 23, 2026

**Stop all three implementations before GPU timing.** The linked
SM75 code loses on total visits and encoded spacing for every
variant. The earlier PTX advantage disappeared. The percentages
below are increases over B. They count instructions and dependency
annotations under the registered workload, without measuring time.

| Arm | Middle visits / spacing / waits | Total visits | Total spacing | Total waits | Peak visits | Peak spacing | Peak waits |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B | 1,286 / 2,746 / 55 | — | — | — | — | — | — |
| Vector | 1,468 / 3,210 / 59 | 9.044% | 9.560% | 2.112% | 8.521% | 9.645% | 3.067% |
| Wide | 1,460 / 3,093 / 66 | 8.797% | 7.854% | 5.891% | 8.288% | 8.029% | 6.686% |
| Plain | 1,434 / 3,135 / 63 | 5.265% | 7.723% | 7.277% | 4.329% | 8.116% | 6.311% |

B reproduced 230,414,886,974 visits, 489,359,784,594 spacing units
and 13,218,040,491 wait sites for 1,584 steps. Plain increased these
by 12,130,557,728, 37,791,230,384 and 961,884,640 respectively.
All four combinations of interior and exit multiplier agreed. Peak
charges each epoch's largest block to all forty.

The vector middle adds 138 IMAD.WIDE, 119 IADD3 and 84 IADD3.X
per warp. Plain adds 72 signed and 28 unsigned IMAD.WIDE,
53 IADD3, 24 IADD3.X and 48 SHF.R.S32.HI while removing 72 LEA
family operations. Its forward column adds 21 visits and 198
spacing units. The inverse ties. Both resident factors lose.
There is no winning section by the specified two metrics.
Any follow-up should remove wide products and carry chains
before another linked comparison.

The [link check](gfn_family_quartet_link.py) recorded 2,098,476
launch decisions per arm at 662 transitions. The [audit](gfn_family_quartet_audit.py)
matched both disassemblers to the actual ELF sections, both halves
of the 48,640-byte dispatch image and the archived control hashes.
All arms used 80 registers in the middle, 64 in standalone columns,
43 at exit and 60 or 64 in the resident code. Stack, spills and
local allocation were zero. The middle uses 33 root loads per warp,
42 sectors by layout and 440 bytes per lane in every build. Global
load width histograms agree, though the vector cache modifiers differ.

The [signed replay](gfn_family_quartet_exact.py) matched 23,068,672
of 23,068,672 signed geometric outputs. Each of two dense squares
matched another 23,068,672 at inverse and the same count after carry.
There were zero differences of either sign by q and zero parity
changes across 4,194,304 positions. Both arms also passed the
independent host oracle. This covers the tested inputs.

## Replay

Use the archived d484 input from the [earlier protocol](gfn_family_ordinal.md#reproduction)
and the pinned offline environment. Stage in a fresh directory.
Build each arm from its own subdirectory using the NVIDIA Linux
SBSA toolkit in the [manifest](gfn_direct_sass.md), NVCC 13.0.88,
cuobjdump and nvdisasm 13.0.85, g++ 13.3.0. Include the toolkit
lib directory in LIBRARY_PATH for the static runtime.

~~~sh
nice -n 19 python -B gfn_family_quartet_link.py stage /tmp/trial vector wide plain
nvcc -ccbin g++-13 -std=c++17 -O3 -arch=sm_75 -Xcompiler=-pthread -I. -Xptxas=-v gfn_discovery_match_trial.cu gfn_family_column_link.cu -ldl -lgmpxx -lgmp -o check > compiler.txt 2>&1
cuobjdump --dump-sass check > assembly.txt
cuobjdump --dump-resource-usage check > resource.txt
cuobjdump --extract-elf all check
nvdisasm --print-code check.2.sm_75.cubin > second.txt
nvdisasm --print-code check.3.sm_75.cubin >> second.txt
~~~

Back in the research directory with the outputs beside the sources,
run the following checks.

~~~sh
nice -n 19 python -B gfn_family_quartet_link.py verify /tmp/trial vector wide plain
nice -n 19 python -B gfn_family_quartet_audit.py /tmp/trial/vector /tmp/trial/wide /tmp/trial/plain
nice -n 19 python -B gfn_family_quartet_exact.py
~~~

In vector, wide, plain order the source manifest and middle text
SHA-256 pairs were

~~~text
4e40af75aca7514024ab55bb16ef53b369aa356069fad28a09d80bb9c530ee2e 19e86ff0560f6c6f40ba9b4a9f9b2058f28600abbdf83da62cf5f330f8cca3ac
ba7a0a9815320f7f2c24789593af28cbaa55e9dcd284ccb4c7243827955947e1 23b25ae179d05be048e925af844ff7992f753ae9729e5d7e4d3e87d16fee6795
3b397ce77848eee219a684df0a8e2194e0cc2d41f13b5721ee95524e606f61cc 61102dc3067231bd0d36e5176ecf865bf7eac1f8a3e14069f19565d8b342e8f3
~~~

Successful compile and disassembly used 39.87 guest CPU seconds,
peak 414,604 KiB. Staging, verification, final audit and signed
replay used about 31.75 host CPU seconds on M4, plus development,
installation, an initial link failure and VM overhead. The guest
was removed after copying the outputs. No GPU or Colab use.
Retain 93,490.705158 conditional T4-years at modeled delivery
0.500089126765061.
