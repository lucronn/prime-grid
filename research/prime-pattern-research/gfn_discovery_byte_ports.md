# Pairing the shared transfers at both ends of the byte tile

## Protocol · December 23, 2026

Test the proposed ownership map on the [direct eight-instruction
control](gfn_discovery_tiles.md). The four-instruction packed
decoder is still hypothetical. At each port, keep two adjacent
lower coordinates of the same branch and column together.
Require a bijection on all 8,192 words, aligned consecutive
addresses, a complete bank permutation on every half warp,
and four sectors per scalar global request. Check both
orientations against the physical parent and child swap rules
of that control, a complete first-field polynomial replay
and a deliberately damaged orientation. Count same-warp
and same-thread words before drawing any conclusion about
barriers. Independently reconstruct all addresses algebraically.

Also check the proposed forward range reduction across all
64 parity fields. Bound both packed words by 32·128²·257.
Allow an arbitrary high weight, including ties. Compare the
cap after decoding and two rounded uncorrected splits against
the original five-stage cap in each field. Require strict
signed headroom and a valid input to the existing continuation.
Use integer and rational calculations, both signs and extremes.
Only a range result and an address feasibility test are in
scope for this check. The staged physical map, complete decoder,
root traffic and actual device timing need separate checks.
Use one offline low-priority CPU thread with public constants.

## Tested bounds

Let R = 2³², L = R/2 and T = 32·128²·257 = 134,742,016.
For |x| ≤ m, centered w and nearest t to Rw/q,
|Rw−qt| ≤ floor(q/2). Subtracting q times the high word
of xt+L therefore leaves magnitude at most

    A(m) = floor((Lq + m floor(q/2))/R).

The product xt+L fits signed 64 bits for m < L. Adding or
subtracting the other chunk or child gives S(m) = m+A(m).
This applies to the decoder for every centered W and
to both adjacent uncorrected stages with either orientation.
Nearest rounding at half-integers gives two opposite
inputs whose products sum to −q, so an exact sign change
of one already-rounded output would be incorrect.

Over all 64 fields the maxima of S(T), S²(T) and S³(T)
were **703,866,656**, **1,346,111,863** and **2,070,872,094**.
In each field the last fits inside the [old depth-five
cap](gfn_skip_layers.py) with at least **13,406,164** to
spare. The rest of the forward range proof applies by
monotonicity. This bound covers the direct arithmetic
regardless of whether a cheaper packed matrix exists.

The [range check](gfn_discovery_byte_ports.py) compares
the integer and rational envelopes, checks 10,762 rounded
products including 1,162 ties, and agrees on 41,472 vectors
with four independent polynomial evaluations. Swapping
the two groups of children changes 39,936 vectors. On the
[prior site model](gfn_discovery_byte_pairs.md#cost-consequence)
replacing a corrected 56-site neighboring stage with a
32-site skipped stage would free 24/16 = **1.5** units per
position. The [conditional estimate](gfn_discovery_byte_five.md)
would then be 19 or 21 before any further address adjustments.
These are arithmetic budgets for an unconstructed decoder.

## Two shared ports

For column 8c+g, branch 16h+4t+v and lower index l, use
c,h in {0,1}, g < 8, t,v < 4, l < 16. Store the word at

    32 · (32 floor(l/2) + 16c + 8(t mod 2) + 4h + v)
      + 2 · (g XOR 4t) + (l mod 2).

The physical bank pair g XOR 4t contains the upper bit of
t as its top bit. Its other three bits recover g given
the low bit of t from the upper address. Thus this is a
bijection with adjacent even and odd l sharing a pair.

- On the outside use warp 8c+floor(l/2) and lane 4g+t.
  In a half warp the top bit of g is constant. The low
  two bits of g and the two bits of t cover all bank pairs.
- On the inside use warp 8c+4h+v and lane
  16(t mod 2)+8 floor(t/2)+g. In a half warp the low bit
  of t is constant. Its high bit and g cover all pairs.
  The orientation masks are common to each warp and
  leave the low bit of l intact.

The [ownership check](gfn_discovery_byte_ports_check.py)
confirmed 4,096 aligned pairs and 256 full bank service
groups per port per direction. Of 8,192 words, 1,024 stay
in the same warp and only 128 in the same thread. A block
barrier is still required. All 1,024 outer global requests
used four sectors in four 128-byte lines each. These global
accesses are scalar. Each shared port can use eight paired
requests per thread in place of sixteen scalar requests,
with the same number of bank service groups.

All 8,192 direct-control coefficients in the first field
matched. Omitting the upper-half flip damaged 7,680.
The verification uses the old direct-control orientation.
It leaves the newer K row orders, root traffic, actual
address instructions and shared six-sum representation
open. The next step for this route is to recover global
row tags from the generated K stages and test the two
address permutations against those tags. No device timing
or campaign savings credited.

Run in the [offline environment](gfn_discovery_trits.md#validation-and-resources)
with assertions on one numerical thread.

~~~sh
nice -n 19 python -B gfn_discovery_byte_ports_check.py
nice -n 19 python -B gfn_discovery_byte_ports.py
~~~

The two checks used 0.92 and 1.13 M4 CPU seconds and
at most 79,609,856 resident bytes.
