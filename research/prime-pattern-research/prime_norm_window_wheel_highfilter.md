# Restoring the wheel above the shared block congruence

## Protocol · December 20, 2026

[Shared inversions](prime_norm_window_wheel_prefix.md) removed
the small-prime filter. The [lift-block test](prime_norm_window_wheel_skipblocks.md)
only needs the low bits through \(V^2\), leaving over 110
million free bits. Put the filter **entirely above** this
congruence. Require a .50 probability floor at substantially
fewer panels on the very same blocks. Retain the entire
binary-line band, proof guard, deterministic proof, replay,
execution and 75 reserve days on a T4 and an M4 thread.

* Draw the same \(s=110729000\) low bits once. At \(v=110730954\)
  and \(V=2^v\), draw the next \(K=2v-(a-2+s)\) bits
  independently per panel, constant across ranks. Generate
  the \(n=w-s-K\) higher bits by a rank-dependent map. Test
  the existing wheel \(P\) through \(2^{25}\), with no later
  exclusions. Leave \(m=48403200\) bits for \(P\) and retain
  only complete periods there. The first \(n-m\) bits should
  be uniform and immediately checkable on a surviving block.
* Use two uniform seeds of \(n+128+18\) bits per panel.
  From the affine rank combination modulo this width discard
  the low 18 bits, keep the next \(n-m\) directly, then
  reduce the remaining word modulo the number of viable
  high choices. Unrank by mixed radix and CRT. Prove pairwise
  independence for every distinct pair including even gaps.
  Bound sampling distortion, the incomplete-period loss, raw
  supply, guard, weight and composite-mark costs. Require
  a bound on the number of expensive unrankings. Compare
  exact sites to ordinary positive counts, including all
  duplicate indices and the first and last ranks. Drop the
  crop, freeze the rank progression and destroy one CRT
  shift to expose failures. Include a small nonuniform
  suffix and explicit complete-period and truncated controls.
* On the fixed low panel class use Brun–Titchmarsh for an
  upper prime rate. Charge the conditional pair penalty as
  a multiple of the first moment. Use the original smooth
  Parseval bound only after averaging the additional panel
  bits. Check the entire continuation law with a 2/3 cap,
  every early false mark charged and the \(2^{-32}\) block
  correction tail charged. Compare to directly using a
  squared uniform bound and to a wheel-free paired high law.
* On 1 through 512 panels, minimize sufficient ranks up to
  524,287 and test predecessors. Maximize allowable seconds
  per raw position and separately test the smallest panel
  count. Allow 9,411 s per panel, one extra 9,400 s for wheel
  construction, .0010043 s per rank, proof and tape as before.
  All seed, CRT, unranking, short tests, register, comparison
  and long block work must be paid. Count peak tape, short
  calls, setups and corrections. Compare with the shared
  110-panel and earlier 16-panel wheel prices. Do not infer
  full-width time from relative work. One low-priority M4
  thread, under two parent CPU seconds, no GPU, cloud, fitting
  or physical labels.

### Miniature and cost controls before the first grid

Use \(V=1024,4096\), lift widths \(W=20,36\),
four ranks, \(B=V,\ M=V^2/4\). Set \((n,m)=(5,4),(7,6)\),
\(P=5,35\), \(L=2^n V^2\). These compressed strides
have one high field per rank. Pay attention to the
physical factor 16 of extra room when projecting. Use
panel low words 0, 1, 2, 3 and a repeated 1. Test all
low vertical words. For the production estimate, charge
one more \(2^{-32}\) Markov tail for the high code and
bound the two kinds of long work separately. Compare
the four plans under the same charges. At the squared
upper control stop at the vertex of its quadratic if it
is inside the rank range. Require a check on each
terminal failure as well as both sides of each crossing.

### Adjustment after the first replay

The first two miniature ranges passed, but their initial
\(F_*\) was below \(V^2\). Repeat with \(F_*\) shifted by
\(3V^2\), still below the physical leading-rank cutoff.
Allow room for the shift by doubling the scaled stride and
use widths \(W=24,48\) with \(V=2048,8192\). Require a
failure if the low test reads the unshifted slice. Check
the continuation score at zero and at its cap, and the
conditional proportional penalty by explicit sums with
different probabilities. Keep the same raw panel grid.
For the wheel-free control charge the full union of false
marks because the pure-prime score uses none of the
post-screen information.

## Result

The wheel fits above the shared congruence. **13 panels of
483,584 ranks** are sufficient under Dirichlet GRH and the
stated execution assumptions. This saves 88.18% of the
per-panel short tests against the 110-panel shared design
at the same block size. A common setup is still required
at every one of \(2^{110730954}\) low vertical words.
The largest annual price per rank occurs at **63 panels
of 85,008 ranks**. Neither design is physically affordable
by literal block traversal.

### A wheel that preserves every lift block

Keep the [binary-band definitions](prime_norm_window_wheel_binaryline.md)
with \(B=2^{a-2},\ F_0=(X+3\cdot2^a-16)/72,\ M=B2^s\).
Let \(v_0\) be the common uniform \(s\)-bit start. For
each panel independently take a uniform \(K=1945\)-bit
word \(c\) and two uniform \(n+146\)-bit words \(A,D'\).
Here \(V^2=M2^K,\ n=110730890\). The rank labels are
\[
 F_c=F_0+Bv_0+Mc,\qquad
 N_i=17+72(F_c+iL+V^2 t_i),\qquad 0\le t_i<2^n .
\]
They stay in the old band of 100,000,000 through 100,000,006
digits, since \(V^2 2^n=L/16\) and \(F_c+V^2t_i<L\).
The low-word test through \(V^2\) is unaffected by the
rank-dependent \(t_i\).

Form
\[
 Z_i=\left\lfloor
 \frac{(A+iD')\bmod 2^{n+146}}{2^{18}}\right\rfloor
   =l_i+2^{n-m}q_i,\quad 0\le l_i<2^{62327690}.
\]
The \(Z_i\) are pairwise independent uniform words. Given
one uncropped value, \(D'\) is uniform. The other uncropped
value occupies one coset of the multiples of
\(2^{\nu_2(i-j)}\). The valuation is at most 18 and every
cropping bucket contains exactly the same number of members
of that coset. This includes zero slopes in the original
draw. Deterministic rank-specific maps preserve pairwise
independence, conditional on \(v_0,c\).

Use \(P=\prod_{5\le p\le2^{25}}p\), \(G=P/\varphi(P)\),
\(U=\lfloor2^m/P\rfloor,\ C=U\varphi(P)\). The
[wheel census](prime_norm_window_wheel_conditional.md)
bounds \(G\) between 10.288011288666 and 10.288011653244.
The [measured size](quadratic_heath.md) gives
\(P<2^{48402919}\), so \(1-UP/2^m<2^{-281}\).
Take the quotient and remainder of \(q_i\bmod C\)
by \(\varphi(P)\), say \(d\) and \(k\). Decode \(k\)
in mixed bases \(p-1\). Add one to each digit and combine
by CRT to a unit \(u\bmod P\). Write
\[
 N'_i=17+72(F_c+iL+V^2 l_i),\qquad R=72V^2 2^{n-m},
\]
\[
 t_i=l_i+2^{n-m}\left(dP+[(u-N'_i)R^{-1}]_P\right).
\]
The inverse exists since \(P\) is prime to six. Every
choice passes the wheel. For each \(l_i\) the enumeration
is bijective onto the passing suffixes in the \(U\)
complete periods. Each code has relative probability
error at most \(C/2^{m+128}<2^{-128}\). Thus the retained
passing values have weights relative to the original
uniform draw between \(G(1-2^{-120})\) and
\(G(1+2^{-120})\). The omitted raw interval costs less
than \(2^{-281}\) per low class. Every prime passes the
wheel and all retained codes are reachable. From the
original full-band lower count this leaves more than
\(2^{w-27}\) distinct prime lifts per rank over the
draws under Dirichlet GRH. Different ranks occupy disjoint
bands. Repeated panels are allowed.

### Conditional pair loss

For fixed \(v_0,c\) before applying the wheel, each
rank ranges along an interval of \(2^n\) positions with
modulus \(72V^2\) and reduced residue. The
[interval Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708)
therefore gives the following cap for the final
conditional prime probability \(p_i\),
\[
 Q=\frac{6G_{\rm hi}(1+2^{-120})}{n\log2}
   <8.042451420417\cdot10^{-7}.
\]
Here the totient ratio of \(72V^2\) is three. Use the
whole interval in the numerator and the lower bound on
the count of passing choices in the denominator. The
\(1+2^{-120}\) covers both truncation and code bias.

For \(j\) true primes in one panel, the conditional
expected score satisfies
\[
 E\left[j-\binom j2\mid v_0,c\right]
 =\sum_i p_i-\sum_{i<k}p_i p_k
 \ge \left(1-\frac{(H-1)Q}{2}\right)\sum_i p_i .
\]
Indeed \(2p_i p_k\le Q(p_i+p_k)\). The multiplier
is positive on the whole grid. Average the extra \(K\)
bits of \(c\) **before** using the shared-prefix estimate.
Then use the [mean deficit bound](prime_norm_window_wheel_prefix.md)
at the original \(s\), with
\[
 p_* = G_{\rm lo}(1-2^{-120})p_- - 2^{-240}
     >1.340407885034\cdot10^{-7}.
\]
The subtraction covers all omitted prime mass. The
remaining summed mean deficit costs below \(2^{-800}\)
even with the wheel factor. This needs no prime-density
assumption for one particular extended prefix.

Couple away every composite mark. By the
[odd norm criterion](prime_norm_window_strips.md) its
root exceeds \(2^{25}\). Using the original all-band
false-mark, guard and Hamming estimates with the
largest admissible weight, set
\[
 b=G_{\rm hi}(1+2^{-120})
 (p_+/2^{25}+2^{-60}+2^{-200}+2^{-67}+2^{-293})
 <4.003722\cdot10^{-15}.
\]
The guard alone even retains its exact original bound
since the extra low uniform digits cover the remainder.
The [39-bit reply](prime_norm_window_wheel_rowword.md)
wins on one or two primes, continues on zero or three,
and may fail at higher weights. At continuation \(d\le
2/3\) this is at least \(d+(1-d)(j-\binom j2)\).
Panel draws are independent conditional on \(v_0\).
With \(a_H=Hp_*-\binom H2 Qp_*\), the net lower bound is
\[
 \min(2/3,1-(1-a_H)^g)-.002002-2\cdot2^{-32}
 -2^{-800}-gHb .
\]
The function of the conditional score is \(g\)-Lipschitz
on its nonnegative part. This justifies subtracting the
mean deficit after the panel iteration. For the squared
control use \(Q^2\) in place of \(Qp_*\). When the score
becomes negative, the control may always use zero. For
the wheel-free control use the original two-seed output
low \(n\) bits and pay for all false marks including the
small ones. The score is increasing up to its quadratic
vertex. The capped probability minus linear losses is
concave up to that vertex. The script checks a nearby
integer maximum when a terminal estimate is decreasing.

### Work beyond the initial congruence

At a surviving point write \(F=2x'^2+x'+9z^2-2z\)
in the signed coordinates of the block test. Take
\(i=\lfloor F/L\rfloor\) and require \(0\le i<H\).
Then
\[
 t=(F\bmod L-F_c)/V^2
\]
must be an integer in \([0,2^n)\). Compare its first
\(n-m\) low bits to \(l_i\). The initial \(F_c\)
usually exceeds \(V^2\), so an unshifted slice fails.
Expand the wheel code only on equality and check the
full value before toggling the rank tag. Generate any
final nominated label again from its panel seeds for
proof and independent replay.

The expected number of raw corrected sites is
\(gW^2/2,\ W=128\cdot2^r/V\), by uniformity through
\(V^2\). Conditional on the low data each site supplies
at most one rank and the affine seeds are still free.
Thus the expected number of high decodes in the reader
is at most \(gW^2 2^{-(n-m)}/2\). Apply Markov separately
to each work count with multiplier \(2^{32}\). At
13 panels this allows .025390625 \(V\) corrections and
less than \(2^{-62327695}V\) high decodes. The latter
is still exponential. Charge any final label reconstruction
separately. Every one of the \(V\) shared setups and at
most \(gV\) short panel decisions is still required.
A smaller group count saves only the latter proportion.

### Prices and controls

Keep the T4 proof and independent replay projection of
4,999,095.757407 seconds with one further M4 second,
75 reserve days, 9,411 seconds per panel including the
previous two screens and reply, 9,400 extra seconds for
wheel construction and .0010043 seconds per rank. Use
\(\lceil(s+g(K+2(n+146)))/8\rceil\) bytes of tape at
1 GB/s. Charge transfers of this tape and eight bytes
per position and panel at 320 GB/s. Peak tape residency
can be limited to the displayed tape size. Working
storage for product trees, inversions and corrections
must also fit the selected hardware. The annual
allowance includes all setup beyond these fixed prices,
every short and long check, CRT, random access and retries.

| Design | First feasible panels × ranks | Best panels × ranks | Seconds per rank |
|---|---:|---:|---:|
| No wheel, squared cap | 155 × 520176 | 232 × 324646 | .236466 |
| No wheel, proportional | 133 × 522861 | 133 × 522861 | .269592 |
| Wheel, squared cap | 50 × 195769 | 174 × 32358 | 3.272642 |
| Wheel, proportional | 13 × 483584 | 63 × 85008 | 3.635667 |

At 12 panels of 524,287 positions the last design gives
.493748493266. At 13 panels, 6,286,592 total positions,
the predecessor and passing floors are .499999934374
and .500000493869. Tape is 373,720,153 bytes. The
19,940,446.243203 seconds remaining allow 3.171900808
seconds per position. At 16 by 374,480 the floor is
.500000035650 and the price 3.323359949. At 63 by 85,008,
5,355,504 positions, the floor rises from .499996682199
to .500000643677. Tape is 1,757,870,259 bytes. Remaining
time is 19,470,829.946429 seconds. The runner-up uses
64 by 83,640 and allows 3.635637381 seconds.

At the shared-prefix price .3387950634 the 13-panel
choice would save 56.44% of a year or 2.2956× if all
positions cost the same. The 63-panel choice would save
55.95% or 2.2701×. At the earlier 16-panel wheel price
3.828599723 the latter would cost an extra 3.27% of a
year. These compare sufficient thresholds at assumed
prices. The seconds per position do not measure block
throughput or whole-search time.

### Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B prime_norm_window_wheel_highfilter.py
~~~

The [replay](prime_norm_window_wheel_highfilter.py)
checked 92 complete rank pairs, 40 uncropped failures,
27 wheel cases, 24 continuation cases and 360 nonuniform
pair sums. It counted 504 viable suffixes lost to the
toy incomplete periods and 1,098 incorrect selections
when the CRT translation was omitted. All 58 direct
positive triples on 11,383 modular survivors agreed
including duplicate panels. Freezing the first rank's
high word missed 35 sites and introduced 53. Ignoring
the shift missed all 33 sites in the shifted bands.
Independent review confirmed the sampler and an
independent 512-count sweep using quadratic inversion
and log probabilities reproduced the two optima, their
neighbors and costs. Two low-priority M4 runs took
1.04 CPU and 1.11 wall seconds, peak RSS 23,232,512
bytes. No physical labels, fitting, accelerator or cloud.
Next try the first rank bits on the short coordinates
before lifting an individual site.
