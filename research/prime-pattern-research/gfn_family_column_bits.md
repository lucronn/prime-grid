# Different lane exchanges for the first split and last join

## Protocol before the native comparison · December 22, 2026

Keep the current S block, roots, 1 + 4 + 4 arithmetic, half-field
jobs and middle. Apply the [two bit choices](gfn_family_wide_signed.md)
at depth zero. For lane 32a+16h+c the swizzled outer index is
256h+16t+c where t = 2(a mod 8) + floor(a/8). The first
four-layer group reads row t + 16(r XOR 4h) at register r
and writes t + 16(r XOR 8h) on inverse exit. Thus a sender
can use forward digit bit 2 and inverse digit bit 3 to avoid
all 48 per-word selects around the two shuffles. This avoids
the modified orientations, root expansion and multiple address
bases of the [previous 5 and 11 XORs](gfn_skip_wings.md).

* For j from 0 to 7, i = j + (j AND 4). Read the forward pair
  at t + 16(i+4h) and 256 rows later. For sign s = 1−2h and
  the old rounded product T, keep x+sT at i and send x−sT to
  the partner's i+4. Test B folding s into the root value and
  negative modulus **after** fixing the signed quotient. Test
  R using the ordinary product followed by multiplication by s.
* On inverse, join local j and peer j+8 with both words of the
  original root multiplied by s. Store at t+16(j+8h) and 256
  rows later. Check both signed orientations and edge ties.
  Require one base per outside port, exact physical coverage,
  unchanged sector counts, identical scratch and no change to
  the middle. An independent integer model of these masks
  matched 180,224 words against the control across 11 fields.
* Use the original UBSan staged column replay on both versions,
  then the matched linked builds for d = 484 and the two d = 512
  known composites. Reject spills and any change in the K
  control. Require fewer summed column visits, no more summed
  waits and no increase in either direction's issue spacing
  on both multipliers across all three cases. Break ties by
  least total spacing then visits. Advance to a device comparison
  only after the address and binary checks. Price no reduction
  in the conditional budget from the offline test alone.

## Result · December 22, 2026

The host replay for each variant matched **92,274,688 signed
words** across eleven fields and both multipliers. It checked
5,632 packet addresses and detected all 44 deliberately changed
roots. Each direction covers 8,192 words of a half-plane exactly
once. Each warp still requests two lines and four sectors per
instruction. The half-warps start 64 rows apart on entry and
128 rows apart on exit. Both variants keep the original scratch
map.

Let H(z) = floor((z + 2³¹)/2³²), and write the root as (v,w).
The product T = yv − qH(yw) must be signed **after** rounding.
At a tie H(−z) = 1 − H(z). Flipping both forward root words
therefore gives −T − q. At q = 1,083,703,297 and y = 67,108,864,
(v,w) = (−479,873,808, −1,901,851,104) gives T = −538,087,481.
Flipping the root gives −545,615,816. B evaluates y(sv) +
H(yw)(−sq) and R uses sT. On inverse the difference also
reverses, so signing both root words preserves both products.
The [independent integer check](gfn_family_column_bits_audit.py)
reconstructed the first root for each modulus and detected this
failure at both signs of a tie in six fields.

### Ordinary T4 column paths

The same numbers applied to all three known composites at both
multipliers. Each tuple gives instruction visits, encoded issue
spacing and wait sites for a converged warp. These are static
counts. Runtime depends on device scheduling.

| Method | Registers | Inverse | Forward | Visits combined |
| --- | ---: | --- | --- | ---: |
| S | 60 | 641 / 1,189 / 45 | 591 / 1,122 / 47 | 1,232 |
| B | 64 | 698 / 1,354 / 38 | 647 / 1,227 / 46 | 1,345 |
| R | 64 | 698 / 1,357 / 39 | 655 / 1,200 / 49 | 1,353 |

The nine builds agree between both disassemblers and with the
binary text, constants and schedule fields. All K comparisons
matched, as did the five auxiliary path counts. The scratch
address audit matched 589,824 lane addresses. R has a scalar
reload at byte offset 0x4ec from the same register as the root
vector at 0x4e0. Its fourth word is inside that vector. The
audit counts the instruction and classifies it as root traffic.

**Stop B and R in this form.** Both eliminate 48 selects and
avoid spills. They share a source-level base, but in native
code all 16 external addresses per direction use register-only
operands. The control uses a single base with 15 nonzero immediate
displacements. Each of LEA.HI.X and LEA.HI.X.SX32 increases
from 2 to 17 per direction. B adds 5,091,328 visits, 12,165,120
spacing units and −360,448 wait sites per square. R adds 5,451,776
visits, 11,083,776 spacing units and −180,224 waits. Both fail
the instruction and spacing requirements. The next cheap check
would make the common row pointer explicit and inspect the
emitted displacements before investing in any device time.

## Reproduction

Use the same [host and single-core guest](gfn_family_wide_signed.md#reproduction).
Stage into an empty TRIALS directory. Run the fourth command
in the guest with CUDA 13.0.88 and g++-13 13.3.0. Copy TRIALS
back to the host before running the final audit.

~~~sh
python -B gfn_family_column_bits.py mapping
python -B gfn_family_column_bits.py host
python -B gfn_family_column_bits.py stage TRIALS
python3 -B -c 'import gfn_family_column_pairs as p; p.MODES=("S","B","R"); p.build(p.Path("TRIALS"),p.Path("/var/tmp/gfn-cuda"))'
python -B gfn_family_column_bits_audit.py TRIALS
~~~

The final host replay took 7.69 user / 8.80 wall seconds and
staging took 14.30 / 18.77. Native compilation used 35.96 /
37.95 seconds and peaked at 264,156 KiB in the guest. The
repeat audit took 2.24 / 2.51 seconds on one low-priority
host thread. Setup, diagnostic runs and copies are extra.
Trial archive `/tmp/gfn-wider.H9ptavhp/native`. No Colab use.
