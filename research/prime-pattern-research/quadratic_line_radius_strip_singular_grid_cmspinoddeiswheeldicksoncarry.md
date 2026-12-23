# Two carry values for a clipped binary Dickson projection

## Protocol · 2026-12-19

For the [bilinear reader](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelregularbilinear.md)
use \(Z=V+V^{-1}\) and write the height polynomial
as an ordinary polynomial in \(Z\) over the
binary field. Determine exactly which monomial
coefficients are needed by the progression
functional, including every clipped descendant.
Test whether a short expansion at \(Z=0\) gives
the answer. Seek an exponential lower on the
number of **nonzero weights** for a generic
per-height coefficient stream and at the same
time a rank bound of two across all cuts within
the common address word. This is about the
read functional. An actual solution would
also have to generate or contract its input
coefficients.

Check signed-digit counts and the Lucas
formula directly through nine bits. On every
odd height through 191 compute the actual
binary polynomial from the universal factors
in two independent ways. Extract every block
on the \(d=4,\ a=b=1,\ M=1,\ n=2\) sampler
and all clipped subarrays of additional signed
test blocks. Compare direct weights with a
two-part contraction. Test discarding the
carry, keeping only the lowest half of the
moments, and using a post-cancellation count
based on one position without accounting for
overlap. Test the two-bit simplified formulas
if available. Count time and memory and keep
the raw reader cost separate from its formal
projection.

## The explicit projection is dense, with a two-state low word

At any fixed odd height of the bilinear reader,
write \(\xi\) for the signed slot variable and
\(Z=\xi+\xi^{-1}\). The symmetric polynomial in
\(\xi\) is a polynomial \(P_h(Z)\) with binary
coefficients \(p_m\) and degree below \(h/\sqrt2\).
This follows by pairing opposite addresses via
the Dickson polynomials
\(C_0=0,\ C_1=Z,\ C_{j+1}=Z C_j+C_{j-1}\) over
the binary field, so \(C_j(Z)=\xi^j+\xi^{-j}\).
All the addressed positions in any one clipped
block have the same real sign. Reflect negative
ones and write \(\mathcal A\) for the resulting
positive magnitudes.

Define
\[
  L(m,c)=[\xi^c]Z^m=
  \begin{cases}
     \binom{m}{(m-c)/2}\bmod2 & |c|\le m,\ m=c\bmod2,\\
     0 &\text{otherwise}.
  \end{cases}
\]
The requested bit is
\(\sum_m p_m W_m,\ W_m=\sum_{c\in\mathcal A}L(m,c)\)
in characteristic two. Equivalently choose a
sign for each set bit of \(m\). The signed sum
is \(c\) exactly when the bits chosen negative
sum to \((m-c)/2\). By uniqueness of a binary
subset sum there is at most one such choice.
This is also Lucas's coefficient test.

### Exact separation

At any power of two \(B\) dividing the slot step
with \(B>1\), all \(c\in\mathcal A\) have the
same nonzero low residue \(r\bmod B\). Write
\(c=r+Bj,\ j\in\mathcal J\), and \(m=u+Bv\)
with \(0\le u<B\). The low signed sum has
absolute value below \(B\), hence can only be
\(r\) or \(r-B\). The two choices give
\[
 W_{u+Bv}=L(u,r)\sum_{j\in\mathcal J}L(v,j)
           +L(u,B-r)\sum_{j\in\mathcal J}L(v,j+1).            \tag{1}
\]
Thus the full matrix of functional weights
has rank at most two across **every** cut
of the common low word. The two low functions
are shared by every clipped descendant and
the high sums differ only by one index.
This gives exact selectors with no independent
lookup table per low address. Forgetting the
carry changes genuine physical outputs.

For a single paired class \(\pm c\bmod 2B\)
with odd \(c<B\), even the top coefficient
of a generic truncated polynomial modulo \(Z^B\)
is needed: \(L(B-1,c)=1\) for every such \(c\).
This follows from the all-ones exponent in
the binomial criterion. The paired Dickson
polynomials for \(1\le j<B\) odd have distinct
leading degrees \(j\), forming a triangular
basis of the odd degrees. This explains why
the first [two nonlinear bits](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelunitclip.md)
use degrees 1, 3, 5 and 7, and why projecting
arbitrary polynomials to further classes cannot
simply keep those four coefficients.

### A lower for literal weights on the actual draws

For \(s=20,\ b_0=16\) the tilted step has
at least \(l=K-\ell-s-b_0-1=166442916\)
binary factors. Use \(B=2^l\). Conditional on
the sign, height slice, branch, wheel pair
and classes at three, the slot magnitude modulo
\(B\) is uniform subject to its two low bits.
Indeed height lifts by \(24M\) fill every
residue in the indicated class modulo eight
uniformly up to \(D\). For two heights in
one class the difference of
\((h^2+1-D)/2\) has valuation \(v_2(h'-h)\).
The two oriented \(t\) roots sum to two modulo
four, so the map \(h\bmod D\to t\bmod D/2\)
on that class is bijective. Independent lifts
by \(3MD/2\) then fill all higher bits through
\(B\) uniformly, because \(3M\) is odd and
the lift count is a multiple of \(B/(D/2)\).
Changing sign or adding a multiple of \(B\)
preserves this conclusion. The proof does not
condition on a particular exact height.

Take the smallest magnitude \(c\) in any
nonempty queried block. In disjoint pairs of
bits at positions \((2,3),(4,5),\ldots\) of
this magnitude, count those having lower bit
one and upper bit zero. Let that count be \(s_0\).
For any subset change the signed digits
\((1,0)\) of \(c\) to \((-1,1)\) in those
pairs. This preserves the signed value and
creates a distinct ordinary support exponent
\(m=c+\sum 2^{i+1}\), where \(i\) ranges over
the chosen lower positions. Thus \(c\le m<c+B\),
and no other target can contribute at this
\(m\), since the spacing is at least \(B\).
All \(2^{s_0}\) exponents have \(W_m=1\).
This argument is simultaneous for every
nonempty subarray, even after adaptive splits.

The 83,221,457 independent pairs give
\(s_0\sim{\rm Bin}(83221457,1/4)\).
Hoeffding bounds the probability of fewer
than a fifth by \(\exp(-83221457/200)\),
below \(2^{-600315}\) per draw. For slice
index \(i\ge3\), even the largest magnitude
plus \(B\) is below \(h/\sqrt2\):
the endpoint gap is at least
\((\sqrt2 i-i-1)T'/8192\). The first three
slices have total table weight \(16+32+48=96\).
Over 90 starts the chance that these assertions
fail anywhere is below
\[
    90(96/83714028+2^{-600315})<.000104 .
\]
Outside this event **every nonempty requested
block** has at least \(2^{16644291}\) nonzero
weights within the generic physical degree
range. Even \(10^{15}\) explicit visits per
second across the whole 17,612,443-second
allowance give fewer than \(2^{74}\) visits.
The count concerns the linear functional
on freely supplied coefficients. It does
not imply that all the corresponding \(p_m\)
are nonzero, or bound an algorithm using
their common arithmetic origin. In particular
(1) represents the weights succinctly.

### Checks and remaining question

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheeldicksoncarry.py
~~~

The [small replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheeldicksoncarry.py)
compared 175,273 signed-digit coefficients
and 1,405 explicit switches through nine
bits. It reconstructed the height polynomial
at all 96 odd heights through 191 both by
raw signed addresses and by the identity
\(C_i C_j=C_{i+j}+C_{|i-j|}\) for positive
indices. All 6,336 subarray contractions,
including 576 nodes from the actual miniature
sampler, matched. In 3,648 subarrays the
separate supports overlapped and cancelled.
Ignoring the carry changed 2,348 answers
and truncating to the first half of the
polynomial changed 2,296. Cost **.25 M4
CPU seconds**, .29 wall, 38,404,096 bytes
peak RSS.

The next question is whether the two low
contractions of the **actual product** can be
propagated without maintaining a full series
per carry. A valid recurrence must include
the fixed height and both unary factors
before clipping, as well as the cube
substitution in the second factor. This
projection alone has no wall-time credit.
