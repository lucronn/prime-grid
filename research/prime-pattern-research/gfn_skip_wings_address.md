# Column exchange and address checks

The [address replay](gfn_skip_wings_address.py) tests the layout from the
[wing experiment](gfn_skip_wings.md). It uses the physical dimensions,
slot fold and pitches of the two generated scaled-root worker headers.
All tags below identify coefficient positions. The separate
[arithmetic test](gfn_skip_wings_small.py) checks values and root orientation.

## Register exchange

Write a lane as \(32a+16h+c\), where \(c<16\) and \(h\) is 0 or 1.
The bit-4/bit-8 permutation gives \(256h+16t+c\) with
\(t=2(a\bmod8)+\lfloor a/8\rfloor\). The shuffle peer has the
same \(t,c\) and the other \(h\). Let \(\oplus\) denote bitwise XOR.

Forward register \(i\) reads row
\(t+16h+32(i\oplus2h)\). Each lane keeps result \(k\) at register
\(2k\) and takes its peer's \(8+(k\oplus2)\) at \(2k+1\).
After separating the two length-256 branches, the source row
within branch \(h\) for register \(r\) is
\(t+16(r\oplus5h)\). The even index keeps the bit \(h\), and the
odd index uses \(1-h\) and toggles register bit 1 on the peer.
Both give the same XOR rule.

For the inverse, register \(r\) exits the four layers at the logical
row \(t+16(r\oplus11h)\) within its branch. The two sources are
\(2k\) locally and \(2(k\oplus5)+1\) at the peer.
Their logical indices agree since
\[
 (2k)\oplus11h=(2(k\oplus5)+1)\oplus11(1-h)
             =2(k\oplus5h)+h.
\]
The final pair at \(k,8+k\) therefore writes the required full rows
using external index \(i\oplus5h\). Each direction covers 8,192
distinct register tags. Changing the peer, external mask or peer
offset in either direction corrupts 4,096 tags in each of six tests.

## Shared transpose

For the stride-16 consumer use \(j=\lfloor\mathrm{lane}/16\rfloor\).
Its lane-specific forward mask is
\(4(j\bmod4)\oplus8\lfloor j/16\rfloor\). The second term flips
bit 7 of the raw address. The existing slot fold
\(u\oplus(u\gg4)\oplus((u\gg8)\mathbin{\&}16)\) maps that change
to bits 7 and 3. Applying XOR \(136h\) to the stride-256 writer's
folded address instead produces the identical transfer. Apply
the correction once. The inverse uses the existing stride-16
store mask \(8(j\bmod2)\).

All 1,024 scalar warp requests across both sides of both passes
use all 32 banks. Each pass moves 7,680 of 8,192 words between
warps, requiring the block barrier. Removing the bit-12 fold
creates 512 conflicting requests. Omitting the forward correction
retains perfect bank coverage while routing 4,096 words incorrectly.

## Global memory and address cost

Both outer pitches, 32 and 4,096 words, and the ordinary inside
pitch give exactly four 32-byte sectors per scalar warp request
in all 2,560 checks across two tile halves. The gap between the
two half-warp starting rows grows from 16 to 48 or 80 forward
and 80, 112, 144 or 176 inverse. Sector counts alone do not
predict cache latency. The tile decomposition covers 1,408 wide
tile bases and 33 reusable ring tile bases, with 23,068,672 words
per image. Each packed slot's last read precedes the next write.
The held inverse reads and writes the same wide tile at epoch zero.

With pitch \(p\) and mask \(m=2\) or \(5\), the external displacement
in words can be split as
\[
 32p(i\oplus mh)=32p((i\mathbin{\&}m)\oplus mh)
                    +32p(i\mathbin{\&}\mathord{\sim}m).
\]
The first term needs two reusable lane-dependent bases forward
and four inverse. The second is an immediate per register. This
number of bases is minimal for a common-register-base plus
constant-offset scheme, because the differences
\((i\oplus m)-i\) take two or four distinct values. The compiler
determines actual instruction and register costs.

## Reproduction

Run the following command under the project's one-thread prefix.
The optional directories check the two baseline headers in each
generated worker against pinned SHA-256 digests.

~~~sh
python3 -B gfn_skip_wings_address.py /tmp/gfn-lift.8Ld7OyvO/{one,four}
~~~

The final M4 replay took .11 CPU / .13 elapsed seconds, peak
44,924,928 bytes. Including the initial pass, .27 CPU / .29 elapsed
seconds, maximum 45,891,584 bytes.
