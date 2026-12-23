# Rank and active work for an exact prefix parity

## Protocol · 2026-12-19

Use the [unguarded equal-row design](prime_norm_prefix.md)
at \(b=25,\ L=2^{21}\). Split each of the two independent
words into low and high halves. A row variable contains the
two low parts, a column variable both high parts. Test a
separated evaluation of the full first answer with arbitrary
functions of the two sides, including all carries within
the reconstruction of the true integer. Count rank over
any field and then active terms without requiring an
explicit full table.

For each of 1,500,000 inert primes \(2^{25}<p<2^{27}\)
try forcing the whole progression to be \(p\bmod p^2\)
at every crossed input by swapping the two signature vectors
of the anchor and slope. Use the density of actual odd
answers before splitting into classes. Test both of these
stronger conclusions at an active list allowance of
\(2^{80}\) terms per side.

* Allow signed or complex cancellation. Use a product
  kernel with local entry \(1-(p^4/2)[\text{equal}]\).
  Test whether its norm controls mean active work even
  if only inputs with short lists are retained.
* For arbitrary binary XOR products allow up to 16,000
  simultaneously active products at every forced zero.
  Elsewhere allow more. Replace final parity by its odd
  degree 16,001 binomial interpolation and check the sign
  of the tail on every larger nonnegative integer. Charge
  the increased coefficient sizes and subset list count.
  Test whether the bound applies to a more general
  predicate than exact parity.

Use an integer replay at a small number of inert primes.
Check the vectors, distinct signatures, crossed cells
and positive counts directly. Verify the spectral identity
on small alphabets with nonuniform lifts, a bad choice of
the diagonal multiplier and cancellations. Test trigonometric
or signed real examples by integer arithmetical identities
when possible. Check interpolation by finite differences
through degree 17, the even-degree failure, and subset
expansion on toy masks. Price one actual sweep at
320 GB/s. Check the common-divisor shortcut as an
adverse case. Give no general lower bound for joint
nonlinear processing or a promise to handle only inputs
outside the forced zeros.

### Reliability test after the first exact run

Average over all subsets of the CRT coordinates of size
\(j\). Compare equality on that subset with independent
inputs, using its normalized kernel. Cancel the first
16 spectral levels by extrapolating from
\(j=1,180,709,1565,2711,4097,5661,7336,9049,10724,\)
\(12288,13674,14820,15676,16205,16384\), rounded extrema
of a Chebyshev polynomial on the prescribed interval.
Check exact polynomial moments, the sum of positive weights,
the operator estimate at all remaining levels and the
charge for a randomized nonnegative output with pointwise
.002002 error. Test the eigenspaces on the binary cube
of dimension six by direct averaging. Compare with a
shortcut that can fail on the entire collision set in
the ordinary uniform law. This supplement concerns the
signed real calculations before any parity reduction.

## Force the entire row to vanish

Write \(a=a_0+2^e a_1,\ b'=b_0+2^f b_1\), splitting
both words at the midpoint. Put
\[
 A_l=A_0+ma_0,\qquad s_l=m(\Delta_0+b_0),\qquad
 A_h=m2^e a_1,\qquad s_h=m2^f b_1 .
\]
The input matrix has rows \(x=(a_0,b_0)\) and columns
\(y=(a_1,b_1)\). Its entry \(F(x,y)\) is the actual
parity of the count of positive representations on the
whole progression, already summed across slots. By
the [prefix estimates](prime_norm_prefix.md) under
Dirichlet GRH its mean \(\delta\) is at least
\(u-c-\epsilon>.2012\). The rank argument below uses
only this mean and the following exact zeros.

Choose \(h=1500000\) distinct primes \(p=2\bmod3\)
between \(2^{25}\) and \(2^{27}\). The [progression
estimate](prime_cache_span.md) under GRH lower bounds
supply by the interval length divided by \(54\log 2\)
minus \(.11\sqrt t\log t\) at each endpoint, over
2,654,473 primes. For every such \(p\) form two vectors
modulo \(p^2\),
\[
              R_p(x)=(A_l,s_l),\qquad
              C_p(y)=(p-A_h,-s_h).
\]
If they coincide then \(A=p,\ s=0\bmod p^2\).
Every label has valuation one at \(p\). A representation
\(4X^2+3Y^2\) would force \(p\) to divide both coordinates
by inertness, a contradiction. The entry is zero even
before taking parity. This also works for any interval
of slots in the row.

Define \(P=\prod p^2<2^{81000000}\). The four word
pieces each have a range of size at least
\(2^{83048394}\). Multiplication by the step and any
power of two permutes the residues. Thus each piece's
law modulo \(P\) has density at most
\(D=1+2^{-100}\) relative to uniform, by counting lifts
of one class. On each side the vector law has density
at most \(D^2\) relative to the product of uniform
alphabets of sizes \(p^4\).

### Rank over any field

Group the ones by the unordered pair of vectors at
every prime, as in the [one-index argument](prime_rank.md).
There are at most \(P^4/2^h\) groups. In any one group,
an ordered signature determines all four pieces modulo
\(P\), giving raw mass at most \(D^4/P^4\). Some group
therefore has at least \(\delta2^h/D^4>2^{1499997}\)
different orientations. Keep one entry from each.
Every two differ by a swap at some prime, forcing
**both** crosses zero at that prime, simultaneously
across every slot. They form an identity minor.
The same argument applied to any nonempty fixed
prefix uses the weaker density \((u-c-\epsilon)/L\),
since the prime and extra-mark terms scale linearly
and the pair debit at most quadratically. This is a
rank bound on the completed answer, with arbitrary
cancellations allowed in its calculation.

## Active terms without a dense table

For a finite separated sum
\(M(x,y)=\sum_t U_t(x)V_t(y)\) call an index active
on a side when its corresponding factor is nonzero.
The two functions of a term may each use the entire
input on their side. First allow signed or complex
factors with \(\|U_t\|_\infty\|V_t\|_\infty\le1\).
By rescaling any nonzero term take both norms at most
one. A factor that knows both inputs lies outside
this formulation.

For the uniform CRT product law define the kernel
\[
             W=\prod_p\left(1-\tfrac12 p^4
                                    [R_p=C_p]\right).
\]
It equals one away from all forced zeros. At an
alphabet of size \(q=p^4\) its normalized operator
is the projection onto constants minus half the
identity, with norm \(1/2\). Tensoring yields norm
\(2^{-h}\). To transfer this to the physical input
law, condition each side's function on its signature
and multiply the conditional mean by its relative
density. The new squared norm under uniform signatures
is at most \(D^2\) times the original squared norm
by Jensen. Hence for any separated sum
\[
 |\mathbb E WM|\le D^2 2^{-h}
     \sum_t\|U_t\|_2\|V_t\|_2 .                             \tag{1}
\]
The last sum is bounded by the geometric mean of the
two expected active list lengths by Cauchy–Schwarz.
This bound allows exact signed cancellations both
on and off the forced cells.

For \(M=F\) the left side equals \(\delta\). More
generally multiply each side's functions by its
own indicator of list length at most \(B\), without
renormalizing the input measure. For an exact reader
\[
 \Pr(F=1,\ \text{both lists have length at most } B)
                   \le D^2 B2^{-h}.                        \tag{2}
\]
This remains true with false negatives if the read
is nonnegative, zero on the forced cells and at least
one on the positives counted on the left. It also
applies to an OR of rectangles avoiding forced cells,
using the nonnegative number of covering rectangles.
For the exact real or complex matrix, expanding by
singular values in (1) instead gives
\(\delta\le D^2 2^{-h}\sqrt{\operatorname{rank}(F)\delta}\)
using the normalized Frobenius norm. This last
consequence needs no amplitude bound.

### Allowing some binary cancellations at forced zeros

Let \(t\) now count the intersection of two active
lists in a binary dot product, so the answer is
\(t\bmod2\). Suppose every forced zero has
\(t\le16000\). On all other inputs allow arbitrary
overlap. Use the odd degree \(d=16001\) and
\[
                   P_d(t)=\sum_{j=1}^d(-2)^{j-1}\binom tj .
\]
It agrees with parity through \(d\) by the binomial
theorem. Write \(E_d(t)=P_d(t)-(t\bmod2)\) and
\(P_0=0\). Pascal's identity gives
\(E_d(t+1)-E_d(t)=-2E_{d-1}(t)\). Starting with
\(E_0\le0,\ E_d(0)=0\) proves \(E_d\ge0\) for odd
\(d\) and \(E_d\le0\) for even \(d\) at every
nonnegative integer. Thus \(P_d\) stays zero on the
forced cells and majorizes the answer everywhere else.

For each \(j\), the binomial coefficient is a sum of
products of indicators that a specified \(j\)-subset
is contained on each side. Restrict as above to lists
of length at most \(B=2^{80}\). Each side activates
at most \(\binom Bj\) terms. Applying (1) with the
absolute coefficients yields
\[
 \Pr(F=1,\ \text{both lists short})\le
 D^2 2^{-h}\sum_{j=1}^d 2^{j-1}\binom Bj
 \le D^2 2^{-h}d(2B)^d<2^{-200000}.
\]
A general XOR evaluation with larger overlaps on the
forced cells is still subject to the identity minor,
but this active-work conclusion uses the overlap cap.

## Reliability with internal randomness

The previous kernel can magnify small errors. Replace
it by extrapolation on the number of coordinates forced
equal. Let \(K_j\) be the uniform average over \(j\)-subsets
\(S\) of \(\prod_{p\in S}p^4[R_p=C_p]\), so \(K_0=1\).
Under uniform signatures the corresponding operator
retains the coordinates in \(S\) and averages out
all others. On a tensor nonconstant and centered in
exactly \(r\) coordinates and constant elsewhere,
its average eigenvalue is
\(\binom jr/\binom hr\). This includes the constant
tensor at \(r=0\).

For the 16 positive nodes \(j\) above put
\(\alpha_j=\prod_{k\ne j} k/(k-j)\) over the other
nodes and \(W_*=K_0-\sum_j\alpha_j K_j\).
Lagrange interpolation kills all eigenvalues for
\(r<16\). For \(r\ge16\) bound the ratio by
\((16384/h)^{16}\). The [integer replay](prime_norm_prefix_rank.py)
gives
\[
 \sum_j|\alpha_j|<1.027593,\qquad
 D^2\sum_{\alpha_j>0}\alpha_j<1.014,\qquad
 D^2\|W_*\|_{\rm op}<2^{-104}.
\]
The norm here is for uniform signatures.

Suppose the output \(M\) is nonnegative for every input
and coin outcome, a sum of amplitude-bounded separated
terms for each fixed choice of coins. Let \(M'\) be
zeroed out when either list exceeds \(B=2^{80}\).
If on every forced zero the expected output is at most
\(\zeta=.002002\), the same is true of \(M'\). Since
\(K_j\ge0\) is supported on forced zeros for \(j>0\)
and has physical mean at most \(D^4\), we obtain
\[
 \mathbb E M'
 \le D^2 B\|W_*\|_{\rm op}
        +D^4\zeta\sum_{\alpha_j>0}\alpha_j < .002031 .
\]
Indeed apply (1) with the new norm for each coin
outcome, then average and keep only the positive
interpolation weights. A Boolean reader with failure
probability at most \(\zeta\) on every input must
answer one on a true positive with probability at
least \((1-\zeta)\delta\) over inputs and coins.
Consequently over .1987 of the joint draws have a
true positive and a long list. This is an illustrative
pointwise reliability assumption, stronger than the
joint execution allowance of the calendar.

## Price, scope and controls

Touching \(2^{80}\) separate active entries at even
one bit each at 320 decimal GB/s takes over \(2^{13}\)
years. The lower bounds price explicit active-list
evaluation and dense linear representations. A symbolic
evaluation could skip those lists. The crossed cells
are also very unusual. Their total ordinary probability
is at most \(hD^4/2^{100}<2^{-79}\). Each has a common
prime of \(A,s\). An algorithm that processes these
jointly first, or uses the entire ordinary error budget
there, escapes the sparse-work argument. In particular
the result gives no comparable price for a general
nonlinear reader.

More concretely, allow a single joint check of
\(\gcd(A,s)\) at row creation and abort on any
nonunit result. The entire forced set is then absent.
Every common prime is beyond \(Y=2^{25}\) and divides
\(\Delta\). For primes through \(J\) independence
of the original words gives a total loss at most
\[
 \sum_{Y<p\le J}(1/p+1/K)(1/p+1/J)
 \le 1/Y+(1+\log J)(1/K+1/J)+1/K.
\]
For each fixed slope at most one prime above \(J\)
divides \(\Delta\), since \(\Delta<J^2\). Its anchor
loss is at most \(1/J+1/K\). Thus even charging
every common divisor in all four rows costs below
\(1.20\cdot10^{-7}\) overall by the union bound,
including on the common slope. The calendar would
have to pay for the checks. This explicit escape
motivates studying the remaining coprime input set.

The [replay](prime_norm_prefix_rank.py) first detected
a reversed sign in the conversion of the high anchor
signature. Correcting it gave a four-by-four identity
minor at seed 23 with all 12 crossed cells empty
and 16 simultaneous congruence checks. At both toy
inert primes the square-divisibility control explains
the need for valuation one. The replay checked 12
local operator variants, 1,734 signed products, 147
cube eigenvalues, 1,105 interpolation comparisons,
440 even-degree failures and 3,072 subset expansions.
A prime-researcher independently checked the minor,
active-list normalization, parity majorant and
spectral extrapolation.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_prefix_rank.py
~~~

The failed, corrected, extended and final verification
runs together used .52 M4 CPU seconds and 1.00 wall
seconds with peak RSS
28,835,840 bytes. No physical CRT was built.
