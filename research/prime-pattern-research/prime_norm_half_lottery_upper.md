# Summing high Hasse indices before the low ones

## Protocol · 2026-12-20

Use the [two phase-weighted unaries](prime_norm_half_lottery_cut.md)
after dividing the degrees by four. Keep the actual signed
quadratics, finite clip, nonzero register weights, 22 free
middle positions and arbitrary split of the common shift.
Test whether the top Hasse coordinates can be contracted
without expanding either Taylor series. Then try to skip
most of the resulting high-bin pairs using their support.

* Sum the high Hasse indices analytically, accounting for
  the low carry. Eliminate the whole middle interval in
  ordinary coefficients as well. Predict three remaining
  low coefficient requests with adjacent cyclic reversals
  and two triangular matrices of middle-digit choices.
  Compare an implementation by row prefixes and suffixes
  to direct weighted matches and independent positive
  norms. Check the split high Hasse identity independently
  by binomial expansion. Require errors from dropping each
  carry and from ignoring the middle-digit comparison.
* At high lengths \(2^{22000000}\) for all odd inverse
  lifts and \(2^{78000000}\) for the full odd inverse,
  try proving simultaneous occupation of every pair of
  high and middle bins, with private rows after deleting
  all 22 middle bits. Average over the actual independent
  slope using a Fourier tent, a quadratic difference
  and a nineteenth divisor moment. Include all
  translations, frequencies vanishing in one coordinate,
  arbitrary extra lifts and aliasing under deletion.
  Target probability of failure below \(2^{-100}\).
  Bound separated ranks while both low variables are
  retained. Distinguish this cost from evaluating the
  final scalar.
* Test signed clips from reduced phase examples at
  dyadic lengths 256, 512 and 1024. Try high lengths
  2, 4 and 8 and middle lengths 2, 4 and 8 where
  they fit. Include multiple shifts, actual collisions,
  high wrap, nonunit raw labels and both carries. Use
  independent short binary tapes for a rank check and
  force a carry if the small signed samples miss it.
  Compare small modular difference counts to the
  corresponding signed products at full and partial
  inverse precision. Exercise repeated frequencies
  and small moduli that violate the physical inequalities.
  Reject each exact prediction at its first discrepancy.
  Use only short low-priority runs with no target powers,
  label search or training.

## Result

The complementary high Hasse degrees sum exactly. Only
**two cyclic antidiagonals** of raw high bins remain.
Removing all 22 free middle positions then leaves three
low coefficient sums, obtainable by row prefixes and
suffixes. Neither unary needs a Taylor expansion.

For the actual phase-weighted inputs essentially every
draw has the following properties, simultaneously over
arbitrary splits of the shift. Here \(H\) is a power of
two counting the high bins, \(R=2^{22}\) and
\(N=2^{k-18},\ k=166096420\).

* Every high bin on **both** sides contains more than
  \(N/(8HR)\) terms at **each** of the \(R\) possible
  middle digits. This holds for all \(2\le H\le2^{22000000}\)
  with any allowed odd inverse. For the canonical full
  inverse it holds through \(H=2^{78000000}\).
  Even the first antidiagonal with the first middle
  comparison leaves more than \(N^2/(128H)\) candidate
  pairs before inspecting their low degrees.
* While the two low variables are kept separate,
  the three resulting polynomials have ranks
  \(HR,H(R-1),H(R-1)\) in each register field.
  This holds through \(H=2^{22000000}\) for all inverses
  and through \(H=2^{69000000}\) for the full inverse.
  At \(H=2^{78000000}\) in the latter case each rank
  can lose fewer than \(2^{9000001}\) dimensions.

The joint exceptional probability is below \(2^{-540000}\)
over the original slope word. These support and rank
estimates use no prime hypothesis. At \(H=2^{44}\)
even one bit of traffic per high and middle bin takes
over 28 million seconds at 320 decimal GB/s. A query
that directly evaluates just the three specified low
diagonals could bypass all these intermediates.

## Contracting the top digits

Use the [guarded phase construction](prime_norm_half_lottery_cut.md).
In this note write \(M=g/4=2^{2k-32}\), \(B=2^{d-4}\),
\(f=11W_0/3,\ J=2^{k+368}\), \(0\le b<J\) uniform.
Take any \(c\) satisfying \(cf(2b+1)=1\bmod M/B\).
The canonical inverse uses modulus \(M\). The two signed
raw degrees through the common clip \(I'<1.334M\) are
\[
             a(u)=u(3u-1)/2,\qquad d(t)=8t^2+3t .
\]
The same letter \(d\) without an argument denotes the
physical dyadic parameter. Use the two weights
\(T^{h(4a)}\), \(T^{-h(4(e'_0-d(t)))}\) of the phase
construction on the original degrees. In each of the
three register fields **every weight is nonzero**.
The shifted exponents are
\[
 x=ca+s_1\bmod M,\qquad y=cd(t)+s_2\bmod M,\qquad
 s_1+s_2=w-ce'_0\bmod M,\quad w=M-1-(R-1)B.
\]
Take representatives in \([0,M)\). The phase identity
requests the coefficient at \(z^w\) after replacing the
two monomials by \((1+z)^x,(1+z)^y\). The only possible
extra diagonal has exact valuation one at the inert
prime eleven in the label, eliminating every representation.

Let \(D=M/H,\ w_0=D-1-(R-1)B\), with \(BR\mid D\).
Write \(x=pD+r,\ y=qD+s\) with \(0\le r,s<D\).
The high indices in the product can be summed by
Vandermonde. For this pair of terms the binary multiplier
is exactly
\[
 \binom{p+q}{H-1}\binom{r+s}{w_0}
  +\binom{p+q}{H-2}\binom{r+s}{w_0+D}\pmod2 .                \tag{1}
\]
Indeed \((1+z)^{pD}=(1+z^D)^p\), and the low product
has degree below \(2D\). The first high binomial tests
\(p+q=-1\bmod H\), the second tests \(-1,-2\bmod H\).
If \(r+s\ge D\) the two low binomials agree by Lucas.
This cancels the spurious case of high sum \(-1\)
with a low carry. Equivalently accept exactly
\[
       p+q+\lfloor(r+s)/D\rfloor=-1\bmod H,\qquad
       (r+s)\bmod D=w_0+iB,\quad 0\le i<R .
\]

## Three ordinary low coefficients

Put \(K=D/R,\ L=K/B\), and split \(r=BRv+Bi+\alpha\)
with \(v<L,\ i<R,\ \alpha<B\), all nonnegative.
Split \(s=BRv'+Bj+\alpha'\) the same way.
Put the first weight at \(X^{Bv+\alpha}\) in \(A_{p,i}\)
and the second at \(Y^{Bv'+\alpha'}\) in \(C_{q,j}\),
adding repeated coefficients in the field. Denote
by \(J_l\) the \(H\)-by-\(H\) permutation on
\(p+q=-1-l\bmod H\). Let \(U_{ij}=[i+j<R]\),
\(V_{ij}=[i+j\ge R]\). For \(E=U,V\) set
\[
  P_{l,E}(X,Y)=\sum_{p,q,i,j} (J_l)_{pq} E_{ij}
                                A_{p,i}(X) C_{q,j}(Y).
\]
The whole word is
\[
 \boxed{\displaystyle
 [X^{K-1}]P_{0,U}(X,X)
 +[X^{K-B-1}]P_{0,V}(X,X)
 +[X^{2K-B-1}]P_{1,V}(X,X).}                                \tag{2}
\]
To verify this, the low bits require
\(\alpha+\alpha'=B-1\) exactly. Put
\(\kappa=[i+j\ge R]\) and \(l=\lfloor(r+s)/D\rfloor\).
Then \(v+v'+\kappa=L-1+lL\), so the compressed sum is
\(K-1+lK-\kappa B\). The case \(l=1,\kappa=0\)
would need \(v+v'=2L-1\), which is impossible.

For each right high bin take cumulative sums through
the middle digits. A first-side digit \(i\) asks for
the prefix of length \(R-i\) or its complementary suffix.
This replaces a direct loop over \(R^2\) comparisons
per high bin by \(O(R)\) polynomial additions and
coefficient queries, or a sweep of the sorted digit
groups. Each coefficient query still needs access
to the indicated low degrees. Prefix construction
and the cost of the low polynomials must be charged.

## Occupation of the entire high and middle grid

Take the first \(N=2^{k-18}\) nonnegative parameters
of either quadratic. Their degrees are below \(M\),
so they occur for **every** clip and anchor. Consider
the two coordinates of a shifted degree \(x\) on the
unit circle, \(x/M\) and \(x/(BR)\) modulo one.
The high bin is an interval of length \(1/H\) in
the first, the middle digit an interval of length
\(1/R\) in the second. Use a triangular tent of height
one centered on each interval, vanishing at its ends.
We will show that the average of the product exceeds
\(1/(8HR)\) for every pair of intervals simultaneously.

For an interval of length \(1/h\), the constant Fourier
coefficient is \(1/(2h)\), and the absolute sum of all
coefficients is one, since the centered tent is a
normalized convolution of identical boxes. The sum
outside frequencies \([-A,A]\) is at most
\(4h/(\pi^2 A)\), using the squared sinc coefficients.
At zero first frequency, keep the second tent intact.
The quadratic \(d(t)\) permutes residues modulo \(BR\)
by its odd difference factor. Both
\(a(2u)=6u^2-u\) and \(a(2u+1)=6u^2+5u+1\)
also permute those residues. Since \(2BR\mid N\)
and \(B\) is even, the second tent averages exactly
\(1/(2R)\) on this grid, including after any integral
shift and odd dilation. The first zero mode therefore
contributes \(1/(4HR)\).

Truncate only the first frequency at \(A=64H^2R\).
Its tail costs less than \(1/(16HR)\). For a nonzero
first frequency \(j\) in range and arbitrary second
frequency \(l\), the remaining normalized sum, apart
from a constant of modulus one, is
\[
 S_c=\frac1N\sum_{n<N}
     \exp\!\left(2\pi i\frac{c(j+lM/(BR))\,D_*(n)}M\right),
 \qquad D_*=a\text{ or }d .
\]
Define \(q=(j+lM/(BR))\) times 3 or 16 respectively,
the leading coefficient multiplier in the first
difference. Write \(H=2^h\) and \(W=M/2^\beta\) for
the inverse precision. We use two choices:

| \(h\) | \(W\) | upper bound on \(\beta\) |
|---:|---:|---:|
| 22,000,000 | \(M/B\) | \(k-48000461\) |
| 78,000,000 | \(M\) | 0 |

Here \(\log_2 B\le k-48000461\) follows from the
[TF25 primorial bound](prime_norm_half_lottery_sections.md).
In both cases \(2h+28<\log_2(M/(BR))\). Thus
\(v_2(q)\le2h+32\), independently of \(l\), and
\(2^{2h+32}N<W\). In particular \(qt\bmod W\)
for \(1\le t<N\) are distinct and nonzero. This is
where the inverse precision matters.

### A slope average with uniformity over all lifts

Let \(|x|_M\) be the distance to \(M\mathbb Z\).
Differencing the quadratic and bounding the geometric
sums gives
\[
 |S_c|^2\le\frac1N+\frac2{N^2}
    \sum_{1\le t<N}\min\left(N,\frac{M}{2|cqt|_M}\right).
\]
For \(M/N\le L_0\le M\) count terms with
\(|cqt|_M\le L_0\). Even allowing any lift of the
inverse for each slope, these terms supply nonzero
integers \(r\) and \(m\) with
\[
  |r|\le L_0,\qquad m=(2b+1)r,\quad |m|<V_0=2JL_0,
  \qquad fm=qt\bmod W .
\]
For a given \(m\) there is at most one \(t\), and
at most \(\tau(|m|)\) decompositions. Since \(f\)
is odd and \(V_0>W\), there are at most
\(3NV_0/W\) eligible signed integers \(m\).
This overcounts the sum over all slopes of the
maximum count over their lifts. It requires no
independence of the dilation from the slope.

With \(p=19\), the [divisor moment argument](prime_norm_half_lottery_hasse.md)
gives
\(\sum_{0<|m|<V_0}\tau(|m|)^p
\le2V_0(1+\log V_0)^{2^p-1}\).
Indeed \(\tau^p\le d_{2^p}\) by encoding the divisor
exponents as \(p\) initial segments on each prime
power, then sum ordered factorizations by bounding
the last factor. Here \(1+\log V_0<2^{29}\).
Hölder and division by \(J\) bound the expected
maximal count by
\[
 6\,\frac{NL_0}{W}\,2^\gamma,\qquad
 \gamma=\left\lceil\frac{\log_2(W/N)+29(2^{19}-1)}{19}
                                                 \right\rceil .
\]
Use dyadic thresholds \(M/N,2M/N,\ldots,M\).
At each threshold charge at most \(2M/L_0\) per
term in its band. There are fewer than \(2^{28}\)
bands, so
\[
      \mathbb E_b\max_c |S_c|^2
       <2^{\beta+\gamma+34}/N .
\]
The exponent is at most 121,422,560 and 9,542,178
in the two cases respectively, since it is
nondecreasing in \(\beta\).

The sum of the absolute Fourier weights over the
remaining frequencies is at most one. By Cauchy,
the expected square of their absolute-weighted
sum of \(\max_c|S_c|\) has the same upper bound.
Absolute coefficients are independent of bin centers
and translations. This **one** bound works for all
bins, with no union factor \(HR\). Markov at
\(1/(16HR)\), using the relaxed exponents
121,500,000 and 9,550,000, costs less than
\(2^{-596349}\) and \(2^{-546349}\) respectively
including both unaries. With the tail and the zero
mode this proves the asserted occupation, jointly
except on probability below \(2^{-540000}\).
Every coarser dyadic high bin is a union of fine
bins and inherits the same proportional lower bound.
Counting the \(HR(R+1)/2\) choices in the first
cut of (2) gives the claimed raw-pair count.

## Survival under the actual weights

Within each full signed clip all parameters have
absolute value below \(2^k\). The difference identities
are
\[
  2(a(u)-a(v))=(u-v)(3(u+v)-1),\qquad
  d(u)-d(v)=(u-v)(8(u+v)+3).
\]
In the first product the two factors have opposite
parity, in the second the last factor is odd.
Since \(D>2^{k+4}\), congruence of two degrees
modulo \(D\) implies equality of parameters in each
case. An odd dilation and any translation preserve
this property. Thus the full low key before middle
deletion occurs only once on its side. Each high bin
gives an independent column of the weighted cyclic
coefficient matrix. Pascal transforms on the two axes
are invertible, so every high Hasse column survives
as well. In particular the complementary high indices
in (1) cannot be pruned by emptiness on either side.

Deletion of the middle positions can merge keys.
If distinct original degrees at difference \(t\)
have the same compressed low key, then
\(ct=jB\bmod D\) for some \(|j|<R\). There are
fewer than \(8HR\) possible nonzero signed \(t\)
in \((-2M,2M)\). For fixed \(t\) the two product
identities give at most \(4\tau(|t|)\) ordered pairs
on either unary. By the [elementary divisor bound](prime_norm_half_lottery_isometry.md)
this is at most \(4\cdot21^{560000}(2M)^{1/21}
<2^{18620000}\). Thus on either side fewer than
\(2^{h+18620025}\) terms lose their private key.
Every cell \((p,i)\) originally has more than
\(N/(8HR)\) terms. At the two finest scales the
number of cells with no surviving private key is
therefore below \(2^{-103476352}\) and \(2^{8523648}\),
respectively. The first bound means **zero** such
cells. In the second, merging \(2^{9000000}\)
consecutive high bins guarantees a private key
in every resulting cell. Coarsening can only reveal
more bits of the low key. Retaining any subset of
the deleted middle positions also preserves all
these private keys.

In a field component write \(A,C\) for the matrices
of the compressed low coefficients with columns
indexed by \((p,i)\). Each column with a private
row is independent of all others, since its weight
is nonzero. The coefficient matrices of \(P_{l,E}\)
are \(A(J_l\otimes E)C^\mathsf{T}\). Reversing the
middle columns makes \(U\) triangular with diagonal
one and \(V\) strictly triangular of rank \(R-1\).
This proves the ranks above by the matrix product
rank inequality. At the largest scale each outer
matrix loses fewer than \(2^{9000000}\) dimensions.
The ranks are lower bounds on the number of products
of a polynomial in \(X\) and a polynomial in \(Y\)
needed for these **separate-variable** objects.
Identifying \(X=Y\) and taking a single coefficient
can destroy the rank witness.

## Controls and price

Run [the replay](prime_norm_half_lottery_upper.py) with
the [single-thread command](prime_norm_half_mix.md).
The toy phase used the order-seven field, the forbidden
residue two, compressed base 1 or 2 and odd step
multiplier 7 or 175. The short grids include unprotected
origins to test extra terms. All 504 core counts matched
independent positive norms. Ten extra clipped matches
occurred. There were 138 clean shifted words and 24
changed by a spill. All 486 evaluations of (2) agreed
with (1) and with independent full Hasse multiplication.
There were 99 two-term cancellations in (1) and 108
wraps in the high sum. Omitting a cut changed 444,
345 and 143 answers respectively. Ignoring the middle
comparison gave 417 errors. The separate panel checked
81 rank inequalities, 36 actual rank losses and 493
signed product incidences in 36 small modular cases.
Ignoring frequency multiplicity on invalid small
moduli changed four totals.

One low-priority run used **.43 M4 CPU seconds**,
.45 wall seconds and 51,478,528 bytes peak RSS.
The estimate for \(2^{44}R\) bits of traffic uses
\(2^{66}/(320\cdot10^9\cdot8)\) seconds.
The [65-bit guarded plan](prime_norm_half_lottery_hasse.md)
has conditional net floor .50385589 under Dirichlet
GRH, zero prior exclusions and the stated cost and
execution hypotheses. It leaves 16,184,124–17,707,258
seconds for all outstanding work after charging setup,
the deterministic primary and independent signed
replay. No training or production test was performed.
The [direct model](prime_near_precision.md) remains
139,017–159,354 years for 50%. The unresolved operation
is an implicit low-diagonal query in (2) without
producing the high and middle tables.
