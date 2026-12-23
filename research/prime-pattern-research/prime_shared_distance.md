# One full reflected distance and short updates for all labels

## Protocol · 2026-12-19

The [reflected sign argument](prime_reflection.md) needs
different lengths on a path. Try **the same length for
all slots** and retain the exact integer distance.
Use the [actual rounded shifts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md), but first
multiply the moving part of each label by the public
odd product \(P\) of the 24 shift primes and keep
the low \(n=166096853\) bits. Score each transformed
word by the Hamming distance between its lowest
\(l=83048426\) bits and the reflection of its next
\(l\) bits. Try to compute the whole vector from
one long distance and a correction on the low 4,196
positions per slot. Require exact handling of a
borrow across the cut, including a wrap of the
entire word. Keep the word definition fixed across
all slots.

Charge the full setup, anchor, offsets, slot updates
and output. Compare bit positions used by a joint
scan with independent rescans of these same scores.
Test if having the entire resulting vector makes
six proposals competitive even when the fitting
and ranking are free. Allow arbitrary joint use
of the vector, the public grid, and adaptive
remainders of the anchor with lcm through
\(2^{60000000}\). Apply a sieve to the **original**
integer labels on a uniform anchor draw. Try to
bound the chance of a prime hit by .19 using
a concentrated common distance and a union over
its possible values. Also price the unrestricted
16-bit case for any other shared statistic.

Use two miniature affine grids with exact rounded
shifts. Compare every score with an independent
bit loop or direct reversal at boundary anchors and
on a deterministic random panel. Include a low
borrow, a full wrap, and a wrong-scale control
using the original words. Check a small progression
decomposition by exact enumeration with adaptive
remainders. Verify the large constants by integer
or rational inequalities. Reject the construction
or the price comparison on a single unaccounted
case. These are arithmetic controls, without
production labels or learned rankings.

## Exact updates

Put \(k=166096404,\ S=2^{k-2046},\ M=2^{2k+3}\),
\(n=k+449=2l+1,\ l=83048426,\ T=4196\).
The odd wheel \(W\) has 1,590 bits. With
\(P=\prod_{j=1}^{24}r_j<2^{2472}\) use
\[
   Z_e=P\lfloor N_e/S\rfloor\bmod 2^n,\qquad
   Z_0=P(C_0+Wa)\bmod 2^n,\qquad C_0=\lfloor A_0/S\rfloor .
\]
Here \(a\) is the common uniform anchor and the
empty slot has index zero. By the [rounded shift
identity](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcyclejoin.md),
\[
    P(N_e-N_0)=MH_e-SD_e,\qquad
    0\le D_e<2^{4068}.
\]
The labels have identical remainders modulo \(S\).
Since \(M/S=2^{k+2049}\) is divisible by \(2^n\),
\[
               Z_e=Z_0-D_e\bmod2^n.                        \tag{1}
\]
This is a change in what is measured. A Hamming
distance on the original label need not equal the
one on \(Z_e\).

Define \(F_e\) to be the number of unequal pairs
of bits of \(Z_e\) at positions \(i,2l-1-i\) for
\(0\le i<l\), with bit zero least significant.
Write \(Z_0=2^T h+b\). For every slot, set
\(j=[D_e>b]\). Then
\[
 Z_e=2^T((h-j)\bmod2^{n-T})+((b-D_e)\bmod2^T).
\]
For each \(j\) actually needed compute once the
number \(U_j\) of unequal pairs at \(T\le i<l\)
in the template \(2^T((h-j)\bmod2^{n-T})\).
Save the reflected top group of \(T\) matching
bits as \(V_j\). Precisely, its bit \(i<T\) is
template bit \(2l-1-i\). Now
\[
 F_e=U_j+\operatorname{popcount}\left(
       V_j\mathbin{\rm XOR}((b-D_e)\bmod2^T)\right).          \tag{2}
\]
The modular decrement covers a borrow out of the
entire word. Since \(PW\) is odd, \(Z_0\) is
uniform on \(n\) bits. A second template can be
needed only if \(b<2^{4068}\), of probability
\(2^{-128}\). The exact algorithm handles it.

### Work count

For the [grid construction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcycle.md) use
\(C=2048,\ Y=\lfloor M/(SCW)\rfloor\) and
\(t=(M/S)\bmod CW\). Every singleton offset is
\[
 D_j=(P/r_j)\{b_j t+W(CY b_j\bmod r_j)\},
\]
where \(b_j\) is its sampled numerator. Compute
\(Y\bmod r_j\) from
\(((M/S)\bmod(CWr_j))\operatorname{div}(CW)\).
This needs 24 modular powers with moduli of at
most 1,704 bits, plus the grid sampler and the
short products. For the base term the published
definition of \(A_0\) gives
\[
 C_0\bmod2^n =
         (-3\cdot2^{k+2044}\bmod W)+(c_0-1)/2 .
\]
Indeed rounding \(3\cdot2^{k+2044}\) up to the
next multiple of \(W\) adds precisely this
first remainder, and the original power term
vanishes modulo \(2^n\). The remaining anchor
preparation uses one dense multiplication by
\(PW\) of at most 4,062 bits, addition of \(PC_0\)
and truncation. The anchor alone requires
20,762,107 bytes when stored densely.

A Gray ordering updates \(D_e\) with one addition
or subtraction of a singleton per change, using
the original tag to associate a score to its label.
Charge these \(2^{24}-1\) updates, one comparison,
a low subtraction, the XOR and bit count per slot,
the template scans and reversals, and any cost of
storing or ranking outputs. A 27-bit score suffices.
A full packed vector would occupy 56,623,104 bytes.
The number of bit pairs examined for the distances
is exactly

* \(2^{24}l=1,393,321,381,462,016\) if computed
  independently,
* \(2^{24}T+l-T=70,480,242,566\) with one template,
* \(2^{24}T+2(l-T)=70,563,286,796\) with two.

The corresponding reductions in pair comparisons
are 19,768.96-fold and 19,745.69-fold rounded down.
These counts give no measured timing ratio. Full
acquisition would still include grid generation,
any other information acquisition, memory traffic,
ranking, decoding and exact proof on the original
label.

## An upper bound for the whole vector

Grant the low \(T\) and high \(T+1\) bits of \(Z_0\)
for free. This includes \(b\) and \(V_0\), even
though the highest bit is unused. Outside the
borrow exception, all \(F_e\) follow from this
public information and the single count \(U_0\)
by (2). Before any conditioning,
\[
 U_0\sim{\rm Binomial}(l-T,1/2).
\]
All paired bits are disjoint and the transformed
word is uniform. Thus \(U_0\) is within 16,384
of its mean except with probability at most
\[
                2e^{-2\cdot16384^2/(l-T)}<.003115 .
\]
There are just 32,769 possible retained values.
The inequality will be used as a union over
hypothetical answers. No conditional binomial
law is needed.

Fix any one such answer and let the predictor
make arbitrary use of it and the visible ends.
Allow adaptive remainders of the anchor with
lcm \(Q\le2^r\) per path, for \(r=0\) or
60,000,000. These supply the original label
residues too. Allow any independent training
data and randomness. Follow all failed proof
answers up to six attempts. If the algorithm
encounters an impossible artificial answer
history, it may terminate on that branch.

### Progression decomposition

First partition by the integer quotient
\(\lfloor P(C_0+Wa)/2^n\rfloor\), which takes
at most \(PW+1\le2^{4063}\) values. Within a
part, fixing the high bits cuts out an interval.
Fixing the low bits selects one congruence
modulo \(2^T\) since \(PW\) is odd. There are
at most \(2^{4063+2T+1}=2^{12456}\) nonempty
components at this stage. The quotient can
also be revealed.

In each component the adaptive remainders
produce at most \(2^r\) nonempty leaves.
Indeed simulate a separate integer uniform
modulo the lcm of all queries in this finite
tree with the other answers fixed. Each
consistent leaf has reference mass \(1/Q\)
by CRT and the masses sum to at most one.
Overlap with the known low bits can only
decrease the count of attainable leaves. A
leaf is an interval intersected with one
congruence of modulus \(q=\operatorname{lcm}(2^T,Q)\).
Thus the chosen slot's original labels form
a progression of step \(mq\), \(m=SW\).
This proves the total component bound
\(J\le2^{12456+r}\) for the fixed answer.

The ratio \(mq/\varphi(mq)\) is below
\(R=12.59690\) at \(r=0\), and below 34
at \(r=60000000\). For the latter apply the
[explicit product bound](https://doi.org/10.1215/ijm/1255631807)
through \(2^{25}\), then charge at most
\(r/25\) larger primes. The upper estimate is
\[
  1.782(25\log2)\left(1+\frac1{2(25\log2)^2}\right)
                 \exp(r/(25\cdot2^{25}))<34 .
\]
A common divisor with the progression step
precludes a prime since the step is smaller
than each label. Otherwise the [interval
Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708)
on a length \(j\,mq\) interval ending at the
last term bounds the prime count by
\(\min(j,2Rj/\log j)\) for \(j\ge2\). Use
the trivial count at zero and one. This
piecewise function is concave, since the
slope drops at \(\log j=2R\) and the second
derivative is negative above the switch.
Jensen over all components gives a bound on
the chance per selection of
\[
                p_r=\frac{2R}{(n-12456-r)\log2}.             \tag{3}
\]
Any discarded branches can be filled with dummy
selections. This calculation never conditions on
the guessed count being correct. The same bound
applies separately for every guess.

### Consequences for screening

The success probability for any joint ranking
from **all exact distances**, with the stated
remainder information, is bounded by
\[
    2^{-128}+2e^{-2\cdot16384^2/(l-T)}
                     +6\cdot32769\,p_r .
\]

| Lcm bits | Fixed answer, one choice | Exact distances, six choices | Arbitrary 16-bit answer, six choices |
| ---: | ---: | ---: | ---: |
| 0 | \(<2.189\cdot10^{-7}\) | \(<.046144\) | \(<.086055\) |
| 60,000,000 | \(<9.248\cdot10^{-7}\) | \(<.184939\) | \(<.363637\) |

The last column replaces the distance vector by
any one additional 16-bit answer, still granting
the two ends, quotient and remainders. Union over
all 65,536 values in (3) directly. This covers
arbitrary nonlinear processing of that answer.
It does not give the last column's predictor
both the distances and an additional answer.
The limits concern one uniform grid draw and
binary success feedback. Prime density heuristics
and the probability of ever winning a prize are
not inputs to the bound.

## Small controls

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_shared_distance.py
~~~

The [replay](prime_shared_distance.py) used
\((k,n,W)=(64,57,3),(80,67,105)\), primes
67, 71 and 73, unit numerators, grid divisor
64 and cut two bits above the largest offset
bit length. Eight boundary words and 96 random
words per grid used seeds \(106001+k\).
All 1,664 scores agreed with direct comparison
on the actual transformed labels. Fifty draws
needed two templates and 158 one template.
The panel included 30 full wraps and 1,507
scores changed if scaling was omitted.
All six independently reduced singleton offsets
agreed. The separate progression control split
16,384 anchors into 14,913 cells, 1,471 with
more than one anchor, and checked every step
and endpoint. The replay took .25 M4 CPU seconds
and .29 wall seconds, 53,805,056 bytes peak RSS.
No production labels, fitting or timings of the
long computation were used.
