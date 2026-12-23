# Cost and information in a sweep of related squares

The [classical frequency test](root_tone.md) and the [nearest sign
word](root_word.md) can generate all the inputs \(z_j=j^2z\bmod n\)
in a single pass over \(z\). At **332,192,839 bits** two timings for
128 projections with a parity calculation were **0.219491 s** and
**0.201137 s**, or 1.715 ms and 1.571 ms per projection. The parity
decoder itself has a mathematical obstruction. An effective predictor
must use more information across the split below.
[Engine](root_tone_stream.cpp) · [Replay](root_tone_stream.py)

## Exact tiled multiplication

For \(n=k2^m-1\), \(m=332192808\), each weight \(w=j^2\) requires
\(q=\lfloor wz/n\rfloor\), then \(z_j=wz+q-qk2^m\). Take
\(A=\lfloor z/2^{m-48}\rfloor\) and \(B=k2^{48}\).
The endpoints
\[
               wA/B\ \le\ wz/n\ <\ w(A+1)/(B-1)
\]
usually have the same floor. Compute the quotient exactly otherwise.
Multiplication of the complete low limbs starts with incoming carry
\(q\). Each 4 KiB input tile serves all the weights. Only the top
part needs the subtraction. A per-weight XOR of all the output limbs
gives a full-length bit parity after a final parity reduction.

The sample used the [first archived survivor](crt_draw.json),
\(k=1073741843\), with a reproducible pseudorandom root, its actual
reduced square, and \(1\le j\le128\). Both trials used one low-priority
CPU thread on the Mac. The measured interval includes the prefix
calculation, projected limbs and XOR reductions. Building the original
square, final single-word parities and validation are outside the
interval. A complete discovery budget also includes input preparation,
prediction, decoding and scheduling. The two timed runs had no prefix
fallbacks and returned the same digest, 16594256214067543401. Four
full-size results per run agreed with separate GMP divisions, limb
checksums and population counts. All 8,192 small comparisons agreed,
including 1,664 calls to the exact fallback. These are arithmetic tests
on an input of unknown primality.

## Why arbitrary postprocessing of short streaming answers fails

Let \(p\) be a prime in the same sieved block, \(t\) uniform, and
\(z=t^2\bmod p\). Suppose the decoder gets a bit from each of at most
1,024 fixed multipliers \(j\) in 1 through 1,024. The bit can be an
arbitrary function computed by one scan of \(j^2z\bmod p\), from
either end, using at most \(s\) bits of state at the cut. Allow a
different program per multiplier, fixed advice, shared coins, and
unlimited joint computation on the returned bits. The following
choices both force the chance of guessing \(\|t/p\|\) within \(1/64\)
below **6.2502%**.

| Maximum number of projections | State per projection |
|---:|---:|
| 128 | 64 KiB |
| 1,024 | 10,000 bytes |

This includes fixed bit masks, word parities and scores derived from
them. The same argument allows adaptive choice of a subset if the whole
catalogue fits the budget. For a general output alphabet charge its
bit length in place of the one returned bit. A projection whose input
is read in random order or with many passes may escape the bound.

**Simulation across one cut.** Split \(z=Hu+v\) at
\(H=2^{83048128}\), \(0\le v<H\). When the upper block \(u\) fixes
\(q=\lfloor w z/p\rfloor\), the high side sends the at most 21 bits of
\(q\). The low side sends back \(c=\lfloor(wv+q)/H\rfloor\), also at
most 21 bits. The parts of the projected input are then
\[
      (wv+q)\bmod H,\qquad wu+c-qk2^m/H .
\]
At most \(w\) upper blocks can cross a quotient boundary, since
\(0\le wz/p\le w\) including the dummy \(z=p\). On these blocks let
the simulation simply use the quotient from the left endpoint and
truncate each output to its allotted width. Changing the decoder on
them costs at most \(2H\sum_{j\le1024}j^2/p<2^{-4001}\) in probability,
since a square has at most two preimages. Each simulated scan transfers
its state once and returns one bit. For either row in the table,
\(C=J(s+43)\le83,040,000\) bits suffice, where \(J\) is the number
of projections. Fixed coins give at most \(2^C\) rectangular transcripts.

**The output can be real-valued.** Quantize the target into \(K=2^{20}\)
equal bins on \([0,1/2]\). For each bin the [monotone operator bound](bin_stream.md#word-cuts-by-translation)
gives \(\sigma\le4\cdot2^{-41524064}\). That proof uses only the
two arcs, mean error at most \(2/p\), and interval Fourier cost below
\(2^{31}\), also valid here. On any transcript, at most
\(4K\epsilon+2\) bins can intersect a success interval of radius
\(\epsilon\). For one bin and one transcript rectangle of area \(A\),
its excess count over the uniform-bin reference is at most
\(\sigma\sqrt{(p+1)A}\), by the operator bound paired with the two
side indicators. The actual reference counts use the number of
preimages in each rectangle. The areas sum to \(p+1\) including
the dummy. Summing over transcripts by Cauchy–Schwarz and over all
bins gives success at most
\[
       4\epsilon+2/K+(1+1/p)K\sigma\,2^{C/2}+2^{-4001}.
\]
At \(\epsilon=1/64\) the leading term is \(1/16\). The same bound
applies to the smaller tolerances in the long sign-word tests. For
an exact bin guess replace \(4\epsilon+2/K\) by \(1/K\), using the
chosen bin count in the excess term. The obstruction is independent
of a noise model. Separate small checks reproduced 168,216 projections
from their two halves and checked the count of exceptional blocks.

    rtk proxy nice -n 19 python3 -B root_tone_stream.py
    rtk proxy nice -n 19 python3 -B root_tone_stream.py --sample
