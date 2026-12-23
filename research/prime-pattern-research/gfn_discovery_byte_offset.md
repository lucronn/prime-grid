# Feeding unsigned bytes to the column transform

## Host protocol · December 23, 2026

The [packed decoder estimate](gfn_discovery_byte_projection.md#work-prices-and-next-decision)
charges an input XOR in each direction. Try changing the two
producers instead. Encode each input with the same unsigned
offset, absorb the shift into each dot accumulator and keep
the correction independent of the output weights. The maximum
gross benefit is two additive units per position for this slice.

Check the signed ranges over all 64 parity fields. Exercise the
eleven carry rows at public d = 484 for multipliers one and three,
both sibling orientations with their actual roots and the two
physical three-level matrices. Compare with integer products
and the existing carry reduction. Include byte carries, extreme
signs, quotient ties, swapped siblings, incorrect signedness and
omitted corrections. Evaluate the direct eight-instruction
matrix control. Price the smaller shared matrix only conditionally.
Use one low-priority host thread offline with public constants.
Give zero device credit pending measured instruction counts and
matched timings.

## Offset and accumulator identity

Let \(R=2^{32}\), \(B=256\) and
\(O=128(1+B+B^2+B^3)=\mathtt{0x80808080}\).
For \(-O\le x<R-O\), store \(x+O\) as an unsigned word.
Its ordinary unsigned bytes \(u_j\) satisfy
\[
    x=\sum_{j=0}^3 B^j(u_j-128).
\]
Addition carries between adjacent bytes automatically. For each
raw column of 32 signed byte coefficients \(c_i\), initialize
the accumulator to \(-128\sum_i c_i\). After two unsigned-by-signed
16-byte products it contains \(\sum_i (u_i-128)c_i\).
The initial value depends only on that column. A shared column
therefore works for any combination of output weights, even
when several outputs need the same raw result.

The effective digits are signed bytes. Inputs zero and \(B^j\)
still differ in just digit j by one, so the earlier
[projection bounds](gfn_discovery_byte_projection.md) on the
required coefficients continue to apply. The encoding interval
excludes the upper tail of signed 32-bit inputs. The following
checks use the actual producer bounds.

## Forward producer

The variable outputs in [emit](gfn_discovery_direct_carry.cuh)
use four pairs. The six fixed outputs use one pair and a trailing
product. In either case the input to reduction has the form
\(n=P-\mathrm{cross}\bmod R^2\). Only for these eleven output
rows, store
\[
   \mathrm{cross}'=\mathrm{cross}-OR\bmod R^2
\]
in the existing 64-bit slot, using the signed representative.
This adds O to the high word of n modulo R. Its low word stays
fixed, so the signed high-product correction in the reducer
is identical. Even on 64-bit wrap the new unsigned result equals
\((x+O)\bmod R\). The [carry bound](gfn_discovery_parity_check.py)
gives \(|x|<q<R-O\), making this exactly \(x+O\). Since O is
even, the low parity bit is invariant.

This changes internal carry emissions feeding a byte transform.
A kernel must separately handle its first incoming data, held
states and any outputs consumed by ordinary readers. For example,
retain the usual encoding at checkpoint and exit, and charge for
any bootstrap conversion. The arithmetic change uses only a
different static constant in the regular carry.

## Inverse producer

Use the skipped K variant with the
[fused inverse join](gfn_skip_butterfly_scout.py) split before
local depth 1 at base 2. The [K allowance](gfn_discovery_byte_pairs.md#cost-consequence)
already restores the 40-site standalone depth-2 neighbor.
For sibling inputs \(a,b\), preserve \(\delta=b-a\) in even
groups and \(\delta=a-b\) in odd groups. For root w and
\(t=\operatorname{round}(Rw/q)\), keep
\(h=\lfloor(\delta t+R/2)/R\rfloor\). The two unsigned words
are
\[
   (a+b+(O-q))\bmod R,\qquad
   ((\delta w+O)-qh)\bmod R.
\]
Return the weighted word first for odd groups. O enters the
low-product addend. Reversing the difference by negating the
rounded product can miss by q at a tie. With \(q=1,103,626,241\),
\(w=1,t=4\), the two products at \(\delta=\pm 2^{29}\) sum
to \(-q\).

Put \(K=R/4\) and \(L=R/2\). For any signed input at depth 3
the corrected fold is in \([-p,q+p]\) for
\(p=\max(q-K,2(K-q))\). The floor product is in the same
interval with padding \(\lceil L\lfloor q/2\rfloor/R\rceil\),
since \(|Rw-qt|\le\lfloor q/2\rfloor\). Set P to the larger
padding. Either assignment of child types gives
\(|a+b-q|,|\delta|\le m=q+2P\). A nearest product on magnitude
m has bound
\[
  A(m)=\left\lfloor\frac{Lq+m\lfloor q/2\rfloor}{R}\right\rfloor.
\]
For every field, \(A(m)\le m\le1,864,892,413<R-O\).
Both stored words therefore encode the signed results exactly.

## Output bound and replay

The absolute initial accumulator fits \(32\cdot128^2\). A partial
sum fits that plus \(16\cdot255\cdot128\), and the final raw
value fits \(32\cdot128^2\). Each chunk \(Y_0+256Y_1\) or
\(Y_2+256Y_3\) has magnitude at most \(T=134,742,016\).
For centered W with the nearest reciprocal, the low chunk plus
the weighted high chunk fits \(T+A(T)\). The maximum across
64 fields is **703,866,656**. For every field this is below q
and fits the corresponding inverse output bound with at least
**73,045,601** to spare. High-product rounding fits signed 64
bits. These inequalities cover arbitrary signed byte columns
and centered W under this two-chunk decoder.

The [host replay](gfn_discovery_byte_offset.py) uses the direct
construction with \(W=65,536\) on both
[physical matrices](gfn_discovery_byte_shared_matrix.cpp).
For each matrix entry m and byte j it decomposes the centered
residue of \(m B^j\) into four signed coefficients. The result
of the two partial dots and rounded reconstruction agrees
modulo q with direct integer matrix multiplication.

Run in the [offline environment](gfn_discovery_trits.md#validation-and-resources)
on one numerical thread with assertions enabled.

~~~sh
nice -n 19 python -B gfn_discovery_byte_offset.py
~~~

The M4 replay passed 352 carry trials, 33,280 inverse sibling
trials and 8,192 field outputs on 128 tiles. The reversed
carry shift failed on every trial. Each tile detected missing
accumulator initialization, signed input interpretation and
XOR in place of addition. The direct matrices required 30 to
32 nonzero seeds among 32 columns. The run took 0.86 CPU
seconds and 0.88 elapsed with 77,692,928 bytes peak resident.
The checks exercise the two producers and the two matrix
identities separately. Device code generation and an integrated
column replay remain open.

## Conditional prices

Removing both input XORs changes the direct eight-instruction
control from 28 or 30 to **26 or 28** additive units before
constants. This still exceeds the K allowances of 21.4375
or 24.4375. The new seeds also require up to eight bias words
per lane for this control.

For a hypothetical four-instruction shared matrix, start at
21.5 or 23.5 units with the earlier shuffle allowance. Remove
two XORs. Per direction and lane allow four coefficient words,
four seed words and two W values with two reciprocals. Reuse
three packed 128-bit loads over eight tiles of two results
per lane, adding 0.375 units for both directions. This gives
19.875 or 21.875. If forming O and \(O-q\) costs two extra
sites per 16 inverse outputs, the estimate becomes **20 or 22**.

These prices assume the needed shared columns, mixed unsigned
and signed byte operations, usable multiply-add operands, efficient
seed reuse and the stated shuffle schedule. Register copies,
spills, separate additions, extra shuffles, launch boundaries
and any other conversion work need their own charges. The
offset identity supplies no shared-column construction or
measured device saving. No GPU, Colab or new candidate outcomes.

### Independent producer check

Use the generated K carry and column code to check the proposed
unsigned words at their producer boundaries. Compare the original
and shifted carry emissions including the propagated parity bit.
For the inverse compare a modified depth-two operator on physical
roots with the unmodified split, and with the existing fused join
after removing the fixed offset. Exercise every byte and every
field. Verify a consumer's signed byte dot against the integer
reference on streams from both producers. Keep all changes in
the host checker. Stop at arithmetic feasibility because the
direct tensor layout exceeds the K price.

The [generated-code replay](gfn_discovery_byte_offset_check.cpp)
runs from the same Python command. It changed the constant
terms in two copies of the actual eleven generated output
rows, keeping all other carry operations and the parity
output enabled. On 1,408 emitted words the added offset
and the parity result agreed exactly. The inverse test
fed generated depth-three results to both the changed
depth-two formulas and the original depth-two routine.
All 131,072 words agreed after translation. The split
and fused joins agreed after converting back. A further
16,640 raw dot products consumed streams from these
tests. Their biased unsigned-byte sums matched an
independent signed expansion using division by 256.
The build enabled undefined-behavior checks. The full
Python and generated-code replay took 2.08 CPU seconds,
2.42 elapsed, with 134,840,320 bytes peak resident.

These are boundary checks on a host. The [new weight
census](gfn_discovery_byte_chunks.md) excludes the needed
four-instruction sharing for its entire weight family.
