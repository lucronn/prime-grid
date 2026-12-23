# Signed arithmetic across the wider split

## Protocol · December 22, 2026

The [wider plan](gfn_family_wider.md) packs the same 512 natural
strips into 256 pairs. Test rebracketing the first nine layers
from 1 + 4 + 4 to 4 + 4 + 1 at **equal signed representatives**.
Preserve every absolute depth and every signed argument to the
floored and rounded products, including ties. A separate symbolic
derivation identified the same direct layers 1, 2, 5, 6 and the
need for the original negative reciprocal at depth 8.

* Use the same eleven fields and the original generated signed
  transform as control. Check the weights directly, including
  both orientations and negative products at half ties. Keep
  the control's fused inverse joins. The two local four-layer
  runs must fit in the existing staged banks. Retain slots for
  all middle roots, both orientations of the ninth join and
  the unit used at depth 17.
* Move the warp exchange into the middle. Try different splits
  of register ownership on input and output to avoid conditional
  data routing. Check all addresses, bank groups, warp scope,
  signed orientation and the unchanged order of the inner
  arithmetic. Test the four-word transfer with a sibling-specific
  rotation at the two outer boundaries.
* Compare every signed forward leaf after nine layers and the
  actual values entering the first nine inverse layers. Check
  the complete square through carry input on a deterministic
  full-length vector per field using the host code under UBSan.
  Include negative controls for a wrong sign, address or mask.
  Reject a single unequal word. Use one low-priority thread.
  Require independent native resource checks before device use.
  Assign zero search savings absent a matched GPU comparison.

## Native screening plan before compiling

Compare the deployed staged layout S and the proposed W using
the d = 484 known-composite plan, the same carry code, both
multipliers, standalone input and output and the two-block
512-thread middle limit. Also compile the wider middle with the
one-block limit as a diagnostic. The full device payload must
still be integrated and independently checked before use.
Neither resource figures nor static instruction totals alone
can be counted as savings.

Reject a build for a device test if it spills or exceeds the
two-block resource budget. If this happens, distinguish carry,
column and middle pressure and count what the one-block version
costs before investing in a redesign. Compare summed instruction
visits, encoded spacing, wait sites and the number of resident
warps. Require an improvement in summed visits and spacing for
the combined column and middle calculation to prioritize timing.
If the added middle arithmetic costs too much, retain any cheap
parts that can be used separately on the original layout.

## Preserving signed representatives

Index each binary node by absolute depth d from zero and the
zero-based d-bit prefix t. The original 1 + 4 + 4 program uses
direct nodes at d in {1,2,5,6}. Let w be the natural root. Its
reflection in the same layer is −1/w. On a direct node use 1/w
for the reflected weight. On the other nodes retain −1/w. The
forward root is the reflected one when t has bit 1 set. The
inverse root is the natural one when t has bit 0 set. Leave
the special depth zero alone. The forward skip flag is true at
even d and the inverse skip and bias flags at odd d.

At d = 2, 6 the direct pre-exchange depends on a static register
bit. At d = 5 the pre-exchange depends on the low bit of the
four-bit prefix A. At d = 4 the plain arm of the old signed
split comes from the second input when A has bit 1 set. Thus the
second four-layer run reads scratch digit i XOR 4(A mod 4). Write
x for that plain input, y for its partner and T for the **already
rounded** product of y with the old signed weight. For sign e
equal to +1 or −1 according to bit 1 of A, the old split returns

~~~text
(x + e T, e x − T).
~~~

This is the reverse split's (x − T, −x − T) when e = −1. It
changes the sign after rounding. The inverse joins at d = 3,2
and d = 7,6 remain fused. Place the weighted result first
exactly at odd nodes, absorbing the d = 4 placement in the
scratch write XOR 8(A mod 2). Negating **both** root words
when reversing the signed difference keeps the entire signed
high product and the low word identical. This preserves floor
as well as rounded reductions.

At d = 8 with prefix P, assign each lane sibling b from bit 4.
For each j from 0 to 7 set i = j + (j AND 4). Load the two
strip parities of digit g = i XOR (8(P mod 2) + 4b). Take the
plain input from parity equal to bit 1 of P. With s = 1 − 2b
the [implementation](gfn_family_wide_signed.cuh) generates the
following local word and the word for the XOR-16 partner.

| Bit 1 of P | Keep at i | Send to peer at i+4 |
| --- | --- | --- |
| 0 | x + sT | x − sT |
| 1 | sx − T | −sx − T |

The two siblings have forward input masks differing by 4, so
the peer always fills the missing register i+4 with bit 2 set.
On inverse exit the masks differ by 8. Take digit g = j + 8b
from register j locally and j+8 on the peer. Multiply local
minus peer by the original inverse root with **both words
negated** if b = P mod 2. This is the old signed delta in
both lanes. Store the plain result at parity P mod 2. The
two directions exchange different bits of g to give exactly
eight unconditional sends per lane each way.

## Middle transpose and replay

For the [compact nine-slot map](gfn_discovery_middle_nine.md)
offset the second sibling by 4,096 words. Use register r mod 4
as the component within a vector except at the two outside
transposes, where it becomes (r mod 4) XOR 2b. At fixed g a
warp covers just two values of r. A fixed component assignment
could use at most 16 banks. The rotation fills all four component
classes while preserving full four-word transfers. A stride-16
lane owns all r of its (b,g,c) triple and can change the
component order when writing the next transpose. The inner
ports use the original vector order.

The [host replay](gfn_family_wide_signed.cpp) compared the
original generated arithmetic with the new staged implementation
on all eleven fields at full size. It checked 23,068,672 exact
words at each of three boundaries, after the first nine splits,
after the middle arithmetic before the ninth inverse join and
immediately before carry. All **69,206,016** agreed. The separate
field-major entry matched the staged tile input after eight levels.
These comparisons exercise synthetic signed vectors and compare
to the original square. They do not by themselves validate a
device carry chain.

The replay checked 14,036 packed roots and both signs of one
in-range exact tie at each of 37 reverse depth-four and 594
reverse depth-eight nodes. All 1,262 incorrectly sign-flipped
roundings differed by exactly q. For example, in field
1,085,276,161 at d = 8 and prefix 6 the negative reciprocal
has words (−192,700,134, −762,608,452). At (536,870,912, 0) the
old outputs are both 584,151,192. Moving the negation inside the
rounded product gives −501,124,969. The address replay checked
2,048 conflict-free 128-byte groups and detected all 16,384
deliberate component-rotation faults.

## T4 code decision

**Stop the wider layout at this point.** The [native audit](gfn_family_wide_native.py)
matched seven kernels per build under both disassemblers and
bound the scheduler words to their binaries. The front branch
uses bit 1 of a permutation of 256 prefixes. Both transpose
branches use the same predicate, thread index ≥ 256. Each of
the four combinations occurs 11,264 times per square. A second
walk of the binaries independently confirmed these path lengths.

| Middle version | Registers | Shared bytes | Max warps per SM | Visits per path | Mean spacing | Mean waits |
| --- | ---: | ---: | ---: | --- | ---: | ---: |
| Staged control | 80 | 17,408 | 24 | 1,327 | 2,825 | 61 |
| W | 64 | 32,768 | 32 | 1,628 / 1,658 / 1,629 / 1,659 | 3,460 | 79.5 |
| W1 | 96 | 32,768 | 16 | 1,670 / 1,700 / 1,671 / 1,701 | 3,483 | 74.5 |

W spills eight bytes per thread each way. Two local reads and
two local writes occur on every path. The [December 23 recount](gfn_family_local128.md)
corrects this to **22 MiB** per square before caching, from
45,056 warps × 32 threads × 16 bytes. The earlier 352 MiB
count charged a thread's spills to each of its 16 data words.
W1 avoids spills but allows
only one resident block on a T4. The 32 and 16 warp figures
use static resource limits. Each wider middle has two block
barriers and sixteen warp shuffles.

On the ordinary converged path for both multipliers, inverse
and forward column visits drop from 641 and 591 to 503 and
490. Combining one pair of columns with its share of the
middle gives 2,559 visits in S, 2,636.5 in W and 2,678.5 in
W1. Across 45,056 such groups W adds 3,491,840 visits and
17,076,224 encoded spacing units while saving 428,032 wait
sites. W1 adds 5,384,192 visits and 18,112,512 spacing units.
These comparisons cover column and middle work alone, excluding
carry, bootstrap, setup, grid waits, standalone ends and
conversion. GPU elapsed time and campaign savings are unmeasured.

## Reproduction

Use the [offline host environment](gfn_discovery_survival.md#reproduction-and-resources).
The [generator](gfn_family_wide_signed.py) stages three directories
beneath an empty TRIALS path. The build uses gfn_direct_sass.py
in the [single-core Linux guest](gfn_direct_sass.md#reproduction)
with seven checked CUDA 13.0.2 archives, g++-13 13.3.0 and the
[wide device passes](gfn_family_wide_device.cuh). Execute the last
command on the M4 with the copied trial directories.

~~~sh
python -B gfn_family_wide_signed.py host
python -B gfn_family_wide_signed.py stage TRIALS
env NVCC_PREPEND_FLAGS=-I. python3 -B -c 'from gfn_direct_sass import build,Path;build(Path("TRIALS"),Path("/var/tmp/gfn-cuda"),("S","W","W1"))'
python -B gfn_family_wide_native.py TRIALS
~~~

The final host replay used 6.17 CPU / 7.51 wall seconds with
217,497,600 peak resident bytes, the virtual compile and staging
2.47 / 2.98 seconds, the native builds 5.67 / 5.95 seconds
with 263,296 KiB peak and the native audit 1.21 / 1.47 seconds.
Earlier checks, VM setup and copies are extra. Trial archive
`/tmp/gfn-wider.H9ptavhp/compiled`. No Colab or GPU usage.

