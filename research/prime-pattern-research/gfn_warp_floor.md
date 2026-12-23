# Floor products for the signed generalized Fermat square

## Protocol before implementation · December 21, 2026

The [vector octet](gfn_warp_cross.md) eliminated spills but lost
the sustained drift test on its second device. An independent
design review proposed using the high product without half-unit
rounding and allowing internal values near half a field modulus.
Test this first. For length \(2^{21}\), eleven fields and 18
active layers, up to 415,236,096 butterfly products per full
square are exposed. Removing one virtual instruction apiece
would save 4.81% of the 8,634,728,960-instruction comparison.
An actual 2% throughput saving on the main arithmetic would
be worth roughly 2,450 T4-years at the slower paired rate.
Additional low products can erase this advantage in hardware.

A competing direct length-16 square would remove the last
split but add 64 wide products per lane in place of eight
forward and eight inverse butterflies. It also needs an
orientation-dependent reciprocal or additional reordering.
Prioritize the change that applies across all levels.

* For \(K=2^{30}, R=4K\) put \(U(a)=a-q\lfloor a/K\rfloor\)
  and \(V(b)=bw-q\lfloor bt/R\rfloor\) with the existing signed
  \(t=\operatorname{round}(Rw/q)\). Check ranges of all stored
  values and intermediates, including shift discontinuities,
  extremal fields, signed root products and reversed branches.
  Detect omission of the shift in sums. Check the 16-word
  terminal against direct polynomial multiplication, including
  centering, Montgomery scale and input permutations.
* Use the vector octet, the identical permutations, field
  tables, scale and carry, with one centering per terminal
  input and a raw positive sibling where safe. Restore the
  signed interface before carry. Compare instruction types and
  counts for all transforms with Clang on sm_75. Require at
  least 2% less total virtual work, no extra data passes,
  barriers or local accesses. Count additional multiplications
  explicitly. Treat compiler estimates as diagnostics.
* Check all 23,068,672 words against the independent normalized
  square and all nine connected boundaries on the two previously
  validated inputs with Clang undefined-behavior checks. Test bad
  scales, damaged roots, negative wraps and a separate arithmetic
  implementation. Keep the latest discovery prices and proof
  policy. No GPU allocation for this local test. Require native
  evidence on independent hardware before any timing claim.

## Follow-up before compiling the alternating version

The initial comparison saved 5.894251% of virtual instructions
but added 280 low multiplies per set of three 16-word transform
threads. The full-width and connected tests passed. Try replacing
the shift and multiplication in some folds by \(A(x)=x+[x<0]q\).

* Use A on forward level one, then on depths zero and two of
  each of the four runs of four levels. Use U on the last
  forward level. On inverse use A at depths three and one in
  each run of four levels and U in the following layer. Prove
  that outputs of A in that layer always meet outputs of V.
  Test the actual pairings including the direct inverse paths.
* Compare forward-only, inverse-only and both under the same
  compiler. Require at least 40% fewer additional low multiplies
  than the all-U change, at least 4% whole-step virtual savings
  over rounded, no extra barriers or data traffic. If the joint
  version qualifies, validate with the full host tests. Check
  that using A everywhere can break the arithmetic. A shortcut
  for terminal centering or an additional reduction in rounded
  products can be evaluated separately.

## Range proof

Let x be any signed word. Write \(x=dK+r\) with
\(d\in\{-2,-1,0,1\}\), \(0\le r<K\). Then \(U(x)=r+d(K-q)\).
All eleven q satisfy \(7/8<K/q<17/16\). Checking both ends
of each of these four linear intervals gives
\(-q/8<U<9q/8\). For V,
\[
 V(b)/q=\{bt/R\}+b(w/q-t/R).
\]
The second term has magnitude below \(1/4\), since the root
quotient is rounded to the nearest integer and these odd
moduli exclude a half tie in the root table. Both U and V
use low-word unsigned products and differences. The final
interpretation is signed and exact since
\(-q/4<V<5q/4\). Each represents its intended field operation.

For the ordinary split put \(x=U(a), y=V(b)\) and return
\(((x-q)+y,x-y)\). For the reversed split exchange inputs
and return the difference and negative shifted sum using the
old mirror root. All magnitudes are below \(11q/8\). In an
inverse join use \(a+b-q\) (low word arithmetic) and the old
signed difference. For any two biased inputs in the V interval
both have magnitude below \(3q/2\). Fold the sum by U and
multiply the difference by V, preserving the prior output
permutation. At the final join only, reduce the shifted sum
symmetrically and use the prior rounded root product. Thus
carry still receives words of magnitude at most q.

At the terminal all eight inputs of either sibling now need
only one [centering correction](gfn_oriented.cuh). Each has
magnitude at most \(q/2\), each rounded weighted term at most
\(4q/7\). The absolute sums in units of \(q^2\) from row zero
to seven are bounded by
\(9/4,31/14,61/28,15/7,59/28,29/14,57/28,2\).
Every partial fits a signed 64-bit word. After Montgomery
division the raw magnitude is less than
\(q/2+9q^2/(4R)<8q/7\). Keep the positive sibling raw,
center the negative sibling once and combine by sum and
difference of magnitude below \(23q/14\), then U and V.
The scale stays \(n/8\) with the old Montgomery factor.

### Alternating proof and failure of unrestricted use

The first input is bounded by q, so A on the first forward
stage gives a nonnegative word of magnitude at most q. Every
other use of A in a forward split follows an output bounded
by \(11q/8\), including the first output. Hence A lies between
\(-3q/8\) and \(11q/8\) and the next two outputs have magnitude
below \(13q/8\). A U layer then restores the stronger bound.

At inverse depths three and one, even two V inputs give a
shifted sum of magnitude below \(3q/2\). Its A output lies
between \(-q/2\) and \(3q/2\). The immediate next depth
pairs equal offsets in the two child groups \(2g,2g+1\).
The swap flag differs, so every such pair contains one A
and one V including the direct depth-one case. Both the
shifted sum and difference have magnitude below \(7q/4\),
which fits because \(7q<2R\). The U layer restores the
general biased interval before any reordering.

A sparse legal input at \(q=1224736769\) refutes the all-A
design. The [replay](gfn_warp_floor.py) traces 8,192 inputs
of the first output through the first 13 forward layers. At
the last of those layers the all-A sum is 2,148,436,419,
exceeding the signed limit. Alternation returns −301,037,119,
congruent before wrap. In a separate local inverse test the
all-A final shifted sum was −2,179,956,956 with allowed biased
inputs at start 8208. The alternating result was 269,516,582.

## Host checks and compiler measurements

[Clang sm_75 replay](gfn_warp_floor.py) uses the same vector
octet layout, field count, launch shapes and carry budget of
\(8257\cdot256\cdot770\) virtual instructions per step.
Multiply the three transform columns by \(11\cdot2^{17}\).
Low counts are the sum of mul.lo.s32 across the three kernels.

| Design | Forward | Middle | Inverse | Low | Whole step | Reduction |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Rounded vector | 1,128 | 2,621 | 1,111 | 608 | 8,634,728,960 | — |
| Floor with U | 1,039 | 2,414 | 1,054 | 888 | 8,125,776,384 | 5.894251% |
| Alternate forward | 1,039 | 2,414 | 1,054 | 816 | 8,125,776,384 | 5.894251% |
| Alternate inverse | 1,039 | 2,382 | 1,022 | 824 | 8,033,501,696 | 6.962897% |
| Alternate both | 1,039 | 2,382 | 1,022 | 752 | 8,033,501,696 | 6.962897% |

Alternating both removes 136 of 280 extra low products, 48.57%.
Compared with rounded, 272 signed wide products become high
halves and the sum of virtual product instructions across the
three kernels rises from 1,181 to 1,325. The peak virtual
middle words fall from 105 to 104. Memory instructions, shuffles
and barriers agree, with no local loads, stores or calls.
Native integer throughput can differ substantially.

Both the all-U and alternating transforms matched all 23,068,672
outputs against the natural-order square, rejected the wrong
scale on nonzero outputs, detected 1,835,008 wrong-root outputs
and passed nine connected boundaries including wrap controls
under UBSan. The M4 runs used 18.35 and 19.36 CPU seconds,
19.52 and 20.43 wall seconds, peak RSS 369,344,512 bytes.
An independent direct 16-term convolution checked 8,448 squares
and 135,168 output words on 264 field/root pairs including both
orientations. All 1,056 altered roots and scales were detected
in .71 CPU seconds. A separate range test included 360,448
pairs and 6,104 half ties. Omitting the sum correction before
narrowing failed on 12,673 forward and 12,673 inverse pairs.
The latter review plus a separate terminal test used 3.02
CPU seconds. These totals exclude exploratory compiler probes.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_warp_floor.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_warp_floor.py --alternating
~~~

## Additional local schedule question

An independent pilot found schedules using up to 12 forward
and 10 inverse A folds with carefully chosen switches. Check
the maximum within the following interval recurrence. This is
a search over sufficient bounds, independent of the fixed
[T4 trial](gfn_warp_thermal.md). Keep that trial's two
alternating masks fixed regardless of the optimum here.

Use a uniform mask across all fields. Compare using the
actual worst root errors for levels 0 through h−1 with
\(h=0,3,6,10,14\); use \(\lfloor q/2\rfloor\) at later levels.
Use \(B=\max(q-K,2(K-q))\) and
\(D_i=\max_w |Rw-qt_w|\), including signs and reciprocal
roots. Charge all 18 forward levels from \(M=q\) with
\[
 M'=\left\lceil MD_i/R\right\rceil+
 \begin{cases}\max(q,M)& A,\\ q+B&U.\end{cases}
\]
Require every M below \(2^{31}\), the terminal one at most
\(3q/2\). For inverse levels 16 down to 1 start from
\(P=W=\lceil q/4\rceil\) as pads around \([0,q]\). Use
\(M=q+P+W\) before every join including the final symmetric
one at level zero. Update P to \(P+W\) or B under A or U,
respectively, and W to \(\lceil MD_i/R\rceil\). Require the
A and V outputs or U and V outputs to pair at the next depth
even across exchanges. Check the paired-register geometry
independently. Reject a schedule if any required bound fails.
Resolve ties by smaller maximum signed magnitude, then the
lexicographically first mask. Contrast the 17 cheap folds
in the timed layout. No timing or price credit from this search.

The h=6 and h=14 pilot optima both use 22 cheap folds.
To test the limit of this proof, include every remaining
root up to h=18. Verify the complete optimum across all
eleven fields and independently reproduce at least the count
using only a subset of limiting fields or a second program.

### Optimal folded layers under these bounds

The [integer recurrence search](gfn_floor_masks.py) prunes
a partial mask only when it violates a bound or already uses
more U operations than a feasible solution. Since \(M\ge q\),
the two directions have identical state updates with different
initial values, layer orders and terminal checks. In inverse
the single state is \(q+P+W\). Replacing P by \(P+W\) thus
gives \(M'=M+\lceil MD_i/R\rceil\) for A.

Every relevant tie in the inverse ordering was checked. The
stride-one terminal can send like types to the first inverse
layer, covered by the common quarter-q padding. Within each
four-layer run the child swap argument applies. Between runs
the output type at depth zero is register bit three. At
stride 16 to 256 the inverse exchange toggles that bit by
the source group parity, which is the low bit of the target
register. Across the global interface the physical row is
\(32i+h\), \(0\le h<32\), whose logical row has parity
\(i\bmod 2\). Thus consecutive target registers again see
different types. The final exchange pairs source registers
\(2k\) and \(2(k\mathbin{\mathrm{xor}}4)+1\) with opposite
high bits. A separate enumeration verified all 1,048,576
global pairs per field and all local transfers. The forward
bound uses worst-case magnitudes irrespective of pair type.

| Exact levels h | Forward A | Inverse A | Forward peak | Inverse peak |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 11 | 9 | 2,145,520,023 | 2,145,516,317 |
| 3 | 11 | 9 | 2,137,736,983 | 2,099,036,164 |
| 6 | 12 | 10 | 2,146,834,476 | 2,146,608,469 |
| 10 | 12 | 10 | 2,146,803,464 | 2,144,463,619 |
| 14 | 12 | 10 | 2,146,770,865 | 2,144,032,625 |
| 18 | 12 | 10 | 2,146,729,035 | 2,144,031,793 |

At h=6 and h=18 the unique maximizing masks in evaluation
order are **AAAAAUAUAAUAUAUAAU** forward and
**AUAUAUAAUAUAAUAA** inverse, followed by the protected last
join. This could remove another 40 of the 144 extra low
products per group of three lanes. The limiting peak lies
within 754,613 of the signed upper boundary for h=18.
Recomputing all 2,883,573 root representatives and checking
all 31,180 masks with at least 12 forward A operations and
all 14,893 with at least 10 inverse A operations reproduced
the two optima. The largest modulus alone caps the counts.
This is an optimum for these sufficient bounds and uniform
layer choices. The main run used 1.28 CPU / 1.29 wall seconds
and 69,992,448 bytes peak RSS. Independent enumeration and
a second pruned run used .69 CPU seconds together.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_floor_masks.py
~~~

### Local implementation check before compilation

Apply the maximizing masks to the actual run and named
column templates. Require the 40 fewer low products, no
additional data accesses or synchronization, and no higher
virtual instruction count than the timed alternating
version. If this passes, repeat the complete UBSan,
natural-order and connected checks. Reuse the exact same
carry scale and vector layout. End this local test without
another GPU allocation. Measuring the projected 40 fewer
low products would require distinguishing small effects from
the order and drift observed in the separate T4 trial.

### Compiled optimum and stopping decision

The final [inverse reduction](gfn_oriented.cuh) adds q to a
negative sum and subtracts q otherwise. To return a magnitude
at most q, the last shifted sum needs \(M\le 2q\). Checking
this explicitly at the end of the recurrence preserves all
six maximizing schedules above. For h=6 the smallest value
of \(2q-M\) across the eleven fields is 402,247,863.

[Compilation and host replay](gfn_warp_floor.py) used the
h=6 forward and inverse bit masks `0x1ab5f` and `0x156b6`.
The three instruction counts were 1,039 forward, 2,374 middle
and 1,014 inverse. Low products fell from 752 to 712. Memory
operations, shuffles and barriers matched the reference.
There were zero virtual local accesses or calls. The total
of **8,010,433,024** virtual instructions per step saves
7.230058% over rounded and **0.287156%** over alternating.
UBSan replay matched all 23,068,672 signed words and nine
connected boundaries, including wrap checks. The wrong root
changed 1,835,008 words.

The [timed alternating version](gfn_warp_thermal.md#shift-four-results)
would need a further 0.378814% time saving to reach the
predeclared 1% over rounded. Applying the virtual instruction
ratio proportionally would give 0.908914% overall. This is
a sensitivity calculation only. The hardware result for
alternating shows how far virtual counts can diverge from
timings. End this uniform mask search here. The 22-fold
version received host validation only.

The full M4 check used 19.04 CPU / 19.93 wall seconds,
peak RSS 369,344,512 bytes. After adding the final bound,
the recurrence and static reruns used 5.08 CPU / 5.71 wall
seconds together. Their masks, peaks and compiler output
matched the original results. Run the recurrence above and
the command below. Add `--static` for compiler checks alone.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_warp_floor.py --optimal
~~~
