# Weight the first split inside the middle kernel

## Result · December 21, 2026

The [alternative generator](gfn_skip_late_weight.py) restores
the [wings](gfn_skip_wings.md) forward column. It applies the
eight required degree weights at depth 9, the first corrected
butterfly of the middle kernel. Twelve field and radix cases
passed the signed recurrence. The shift-one geometric test
checked 6,291,456 full-length output words and detected all
3,145,728 deliberate scale and 3,145,728 sign errors. This
is a host and range result. The impact on total time requires
the integrated carry, machine code and matched measurements.

Use `sources(point)` and `host(True, row=True)` as for the
[original scaled transform](gfn_skip_divide8_native.md).
The C++ combined host exports `pair_replay_square`. It accepts
the same signed inputs scaled by \(R^{-2}\) and returns the
same mathematical S and T residues. Signed representatives
can differ before the carry. They satisfy its original bounds.

## Why move the scale?

The [previous implementation](gfn_skip_divide8_sass.md) increases
the cost of the cooperative forward role. Its first uncorrected
butterfly must multiply the original unweighted input by
\(C^i\), with \(i\) the degree modulo eight. Changing only the
existing weighted arm cannot work for an arbitrary common scale
d. On input \((x,0)\) the split gives \((x,x)\) regardless of
that twiddle, while the scaled output is \((dx,dx)\).
Every forward stride down to the octet leaves is a multiple
of eight. A degree scale commutes with the earlier splits and
the logical permutations which deliver their outputs. At a
corrected layer the plain arm already spends a shift and
multiply-add on a reduction. Replace it with a floor product.

At the entry to the middle kernel, one thread reads registers
at physical addresses
\(4096r+\mathrm{outer\_lane}(\ell)+256j\), up to the field
offset and XOR of the register index. The lane map exchanges
bits 3 and 5, so all sixteen registers have the same low degree
\(i=\ell\bmod 8\). At base 512 take the oriented root w already
selected for this row, including the reciprocal on switched
parents. Use

\[
 d_i=bC^i,\qquad x'=V(x,d_i),\qquad y'=V(y,w d_i)
\]

and emit \((x'-q)+y'\) and \(x'-y'\). Here V is the floor
product in the [signed proof](gfn_skip_layers.md#signed-range-certificate).
The table has 512 rows of eight paired roots. Pack the index
as \(8\,\mathrm{row}+i\) and recover the previous row by a
right shift of three before depths 10 through 12.

All later inputs to an octet gain the extra common factor b.
The square gains \(b^2\), including the terms wrapped with the
[adjusted root](gfn_skip_divide8.md#algebra) \(w/C^8\).
Division by \(C-X\) is linear, so include \(b^{-2}\) in both
final inverse factors. Retain the original \(C^{-i-1}\) there.
For the T fields set b and the degree step to one. Since the
rounded quotient for one is four in every T field,
\(V(x,1)=x-q\lfloor x/2^{30}\rfloor\) as signed integers.
The same device code works in both field groups.

## Signed range and choice of b

Set \(R=2^{32}\), \(K=R/4\). At depth 9 let M be the
input magnitude propagated through depths 0 to 8. For a
centered encoded multiplier d with rounded quotient t put
\(e=|Rd-qt|\). Its floor product lies between
\(-Me/R\) and \(q+Me/R\). Bound the new low arm by
\(E=\max_{0\le i<8}|\operatorname{center}(R b C^i,q)|\)
and the high arm by \(\lfloor q/2\rfloor\). Both the sum
minus q and the difference have magnitude at most

\[
 M_{10}=q+\left\lceil M(E+\lfloor q/2\rfloor)/R\right\rceil.
\]

The intermediate \(x'-q\) fits the same envelope. Resume the
ordinary alternating recurrence at depth 10. The first six
fields all exceed K. At each odd depth use the ordinary
\(q+(q-K)+\lceil M\lfloor q/2\rfloor/R\rceil\) bound.
At each even depth use
\(M+\lfloor q/2+M\lfloor q/2\rfloor/R\rfloor\).

Find the largest admissible E by binary search. Enumerate the
positive first residual \(r=Rb\bmod q\) from one through E,
discarding any r as soon as a subsequent multiplication by C
has centered magnitude above E. Take the first survivor and
set \(b=r/R\bmod q\). The replay reproduces each constant
from the two timing radices. The largest first residual needed
was 3,698,608. No optimization over the unknown inputs is used.

| Field q | b at shift one | b at shift four |
| ---: | ---: | ---: |
| 1,103,626,241 | 49,835,938 | 1,040,165,774 |
| 1,102,053,377 | 238,852,237 | 434,774,006 |
| 1,099,431,937 | 899,715,676 | 783,580,814 |
| 1,095,761,921 | 251,730,101 | 605,660,874 |
| 1,092,616,193 | 430,003,478 | 301,428,080 |
| 1,091,043,329 | 1,017,258,672 | 63,654,791 |

Using b=1 directly gives conservative peaks exceeding \(2^{31}\)
in all twelve cases. Those failed bounds do not establish
literal overflow. The selected constants give a worst peak of
2,144,076,641 after the move and a terminal input bound of
1,408,640,962. The remaining signed margin is 3,407,007. The
ordinary input half fold gives exactly its prior magnitude cap,
so the previous 1,203,574,873 raw bound and the entire terminal
division certificate apply. The two final inverse factors
still satisfy the general three-quarter modulus bound.

## Source pricing and check

The 4,096 additional root pairs occupy 65,536 bytes per field
in the spare portion of the original bank. The bank size stays
3,879,808 bytes. Replacing a single eight-byte middle root with
a 16-byte pair adds 11 MiB in logical reads across the fields.
Removing the extra plain forward multiplier in six fields
removes 6 MiB of reads. The new middle table uses eight distinct
paired records per warp, with fourfold reuse of each record.
The ordinary forward column again uses a single eight-byte
root per half-warp.

Per 16 ring positions the original scaled forward layer charges
eight products at three sites each across six fields, or 144
sites. The uniform replacement charges eight floor products
in place of eight reductions across eleven fields. At three
sites per product versus two per reduction this adds 88 sites,
a net saving of 56 arithmetic sites. Counting multiply sites
alone instead gives \(16\cdot11-24\cdot6=32\) extra products,
since the displaced shifts earn no credit in that count.
Neither price includes address generation, branches or scheduling.
The intended benefit depends on relieving the forward role at
the grid barrier.

The [original host oracle](gfn_skip_divide8_native.py) checked
the first two S fields and the first T field at shift one with
the new first and final weights. All fields at both timing points
were included in the arithmetic certificates. The two generated
C++ hosts also passed syntax checks. This replay exercises the
standalone transform and deliberately corrupts both inverse arms.
Use the combined implementation for the subsequent carry test.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_skip_late_weight.py
~~~

Final replay on one low-priority M4 core used 2.54 CPU / 3.31
elapsed seconds and 136,855,552 bytes peak RSS. Including the
scalar search pilot and both host syntax checks gives 6.02 CPU /
7.99 elapsed seconds. No VM or GPU requests.
