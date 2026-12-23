# A single bit from a signed staircase sum

The [word experiment](prime_norm_window_sampler_word.py) combines the
[logarithmic staircase](prime_norm_window_sampler_stair.md) and
[folded selection](prime_norm_window_sampler_fold.py). Its conditional
four-draw floor is .5027428 if the required 768 bit replies fit the
remaining 3,116,247 seconds. Arithmetic at the reply boundary passed
miniature controls. The computation of the underlying signed sums is
still open at the required scale.

## Exact bit specification

Use the [unwrapped population](prime_norm_window_sampler_bulk.md) at
\(\ell=109499900\), with 176 blocks of \(n=2^{15}\) positions each.
Fix one staircase draw with prime score \(r=w_1\), equal to
\(r_-=14015987306\) or \(r_+=r_-+1\) in integer units.
Write \(a_i=r^{-1}\sum_{d\mid n_i,d<2^\ell}\mu(d)w_d\).
Choose two independent uniform integers \(a,b\bmod n\) and take
\(s_i=1\) for \((ai+b)\bmod n<n/2\), otherwise \(-1\).
Reuse the mask throughout the draw.

For interval \(I\) write \(S(I)=\sum_{i\in I}s_i r a_i\). A contrast
takes \(S\) on the left half minus \(S\) on the right. Set
\(Q=2^{40}\), \(q=Q/r\), \(q_{\rm lo}=Q/r_+\),
\(q_{\rm hi}=Q/r_-\). The selection algorithm reads bit 41,
numbering the low bit zero, of these integers modulo \(2^{42}\).

* Root flag for each block uses \(Q+cS\), with one common random
  multiplier \(79\le c\le133\).
* Choose the flagged block with the smallest independent 128-bit
  priority. If no root flags, the draw fails. Read its orientation
  using \(fS\) with \(f=\lfloor q_{\rm lo}\rfloor=78\).
* Read \(fS\) on each contrast. When it matches the original orientation
  take the left half. Otherwise take the right. After 15 splits test the
  selected label with the original proof and replay procedure.

One bit may flip if its pre-reduction numerator lies within
\(\delta r\) times its multiplier of a multiple of \(2Q\), where
\(\delta=1/128\). The script computes that condition only to exercise
adversarial output. The selector consumes one bit. All integer products,
signed additions and subtractions can use the low 42 bits. In particular,
wrapped flags can differ from the unbounded absolute-value comparison.

## The common code distribution

With \(G=2^{32}\), give each consecutive integer \(c\) above \(q_{\rm hi}\)
the mass lost when the remaining count drops to

\[
 T_c=\max\left(0,\left\lceil G[1-6(1-q_{\rm hi}/c)^2]\right\rceil\right)
\]

from \(G\) initially. The 55 nonzero counts sum to \(G\).
At \(t=q_{\rm hi}/c\), the probability of **strictly** smaller
threshold \(q_{\rm hi}/C<t\) is \(T_c/G\).
Between jumps the quadratic target increases on \(0<t\le1\), so its
value at the next jump bounds it on the interval. Replacing
\(q_{\rm hi}\) by the actual \(q\) can only increase the probability.
For \(t\ge1\) this probability is one.

Write \(u=s_i S/r\) at the root of a block containing a prime at \(i\).
A sufficient event for a guaranteed flag and correct orientation has
probability at least \(1-6(u-1-\delta)^2\). Indeed, when the bound is
positive, \(t=u-\delta>0\), require \(q/C<t\), and use
\[
 u+\delta<1+1/\sqrt6+2\delta<
 \min(2,3q_{\rm lo}/133).
\]
This remains in the first flagged band for either sign. The positive
sign region \((0,2q/f)\) covers \((0,2)\), with the opposite sign
on the reflected open interval. Thus both root scales can use a
single sign multiplier.

For any rival with \(x=|S|/r\), a possible flag requires
\(q_{\rm lo}/C\le x+\delta\), even after wrapping. Its probability is
bounded by \(B x^2\) where
\[
 B=\max_c \frac{\Pr(C\ge c)}{(q_{\rm lo}/c-\delta)^2}
   =1.24917743971470\ldots .
\]
Both bounds hold conditional on all staircase randomness. This handles
dependence of the prime scale on the other integer weights.

## Conditional price

The mask has orthogonal columns within each block. Given \(ai+b\),
\(a\) is uniform, so for distinct \(j,i\) the offset \((j-i)a\)
is uniform on a subgroup of stride dividing \(n/2\). Both halves occur
equally often. At a prime site the mean of \(u\) is one and its noise
variance is the sum of the other squared normalized scores in the block.
A contrast at a node of length \(h\) is safe if its noise magnitude
is below \(1-\delta\). Summing these second-moment charges over the
path uses \(\sum(h-1)=2n-2-15\).

With \(V=\varphi(m)/m\), let \(E=U/V\) use the staircase bound for
a second slot conditional on a prime. For \(W=176n\) the guaranteed
root and path have probability at least \(P\), and the expected
number of possible rival flags is at most \(D\), where
\[
 P=1-6((n-1)E+\delta^2)-(2n-2-15)E/(1-\delta)^2,
 \qquad D=B(W-n)E .
\]
With \(J\) possible rivals, an independent priority wins with probability
\(1/(1+J)\) before charging ties. For integer \(J\ge0\),
\(1/(1+J)\ge(6-J)/12\) since \((J-2)(J-3)\ge0\). Thus the
single-draw lower bound is \(W\rho(V)(6P-D)/12\) under the same
Dirichlet GRH prime-supply assumption. The expression is concave in
\(1/V\). At .04 and .041 the values are .16143748989454 and
.16110567681425. Four independent draws using the bound at .041
give .5027428251274 after the execution loss,
\(4\binom{176}2 2^{-128}\) for priority ties and \(2^{-35}\) for
the [short inverse](prime_norm_window_sampler_implicit.md). Its
valuation limit \(61\) covers 42 bits.

The four draws use 23,068,672 slots and 219,011,336 packed random bytes.
Each draw needs two 219-million-bit line seeds, 82 shift bits, 30 mask
bits, 32 multiplier bits and 176 independent 128-bit priorities.
The [calendar](prime_norm_window_sampler.py) charges 3,274,442,188
proof and replay squares. The remaining 3,116,247.19 seconds give
4,057.61 seconds per bit on average for 704 roots, four orientations
and 60 contrasts.

## Cost of signed prefixes

For any interval define the exclusive divisor prefix
\[
 P_I(t)=\sum_{1\le d<t}\mu(d)\sum_{i\in I,\ d\mid n_i}s_i .
\]
The inner sum is one signed progression after solving the congruence.
For \(L\) hits with step \(h\) and initial mask argument \(u\), use
\(L-2[F(L,n,ah,u+n/2)-F(L,n,ah,u)]\), where
\(F(L,n,v,u)=\sum_{k<L}\lfloor(vk+u)/n\rfloor\). Empty progressions
contribute zero. The implementation evaluates these two sums by
Euclidean reciprocity, also for nonunit and zero slopes.

In octave \([A,2A)\) with staircase base \(b\) and 128 integer cutoffs
\(t_j\), summation by parts gives
\[
 (b-128)P_I(2A)-bP_I(A)+\sum_j P_I(t_j).
\]
This combines repeated cuts and octave endpoints, including empty
suffixes. For every exponent at least 24 the 128 mantissa cuts are
distinct and interior. There are 14,015,984,128 such interior arguments
per full expansion, and 14,015,987,200 formal cuts across all octaves.
Visiting every formal cut separately would leave 289.50 ns per cut,
or 268.52 ns with 828 simple intervals when each contrast needs two.
These figures price the explicit expansion. A shared evaluation across
intervals or a formula that bypasses most cuts could change this cost.

## Offline replay

Production-width checks covered both values of \(r\), with 218,790
flag comparisons to an independent signed-quotient formula, 7,956
orientation inequalities and 3,426 points with ambiguous flags.

The miniature used 481 labels, 16 starts by 16 slopes, four blocks
of eight, level 64 and \(Q=2^{16}\). Every miniature bit also
matched its 42-bit dyadic lift. The staircase reconstructed 16,128
coefficient magnitudes. Direct Möbius weights and a formal inverse
with signed floor sums agreed on 5,079 intervals and 3,780 bit
replies. The 512 exact and deliberately
perturbed outcomes matched an independent priority-first selector on
direct vectors. Of these, 79 were empty. All 433 selected-label
proofs matched trial checks, with 100 prime selections including
repeated labels. Flipping 41 ambiguous answers changed 37 outcomes.
An unwrapped comparison disagreed on 238 flag calls. These counts
test the implementation on miniature inputs.

The first M4 run took 0.90 s real, 0.78 s user and 0.04 s system.
The rerun including the independent path selector and dyadic lift took
0.84 s real, 0.78 s user and 0.04 s system. Both reported 71,909,376
bytes maximum RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_word.py
~~~
