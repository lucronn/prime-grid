# A single quadratic strip for the pooled answer

## Protocol · 2026-12-18

In the [pooled array](quadratic_line_radius_pool.md) replace
the product of a changing seed and an odd slope by a signed
odd integer in one additive residue class. Put the modular
wrap into the bilateral index. Predict an ordinary square of
one linear form, an exact geometric weight adjustment, and
one fixed Laurent polynomial that works for every period.
Check whether the mean, composite cost, prize cutoff, and
deterministic proof can be supplied on the new distribution.
The [separate sieve study](quadratic_line_radius_strip_sieve.md)
handles exceptional primes, joint moments and discovery cost.

* At odd \(a=7,\ldots,15\), wheel \(L=1,7\) and widths
  \(n=4,8,16\), take the first two odd periods above
  \(Y/n\), \(Y=(2^a-1)/(L\sqrt{2^a})\), retaining
  \(3\le P\le63\) and \((n-1)P<Y<nP\). Check all
  centered classes and each positive odd argument in range.
  Compare the two theta parities by positive point counts.
  Verify the exact cutoff at the production relative margin
  and at the toy margin \(1/(4n)\), and require a clipped
  boundary in the tests. Count both signs, exceptional
  self-opposite rows and all overlaps.
* For array length four check all seed pairs through
  \(P\le31\) by enumeration, including noninvertible
  differences. For each geometry use \((a_0,b)=(0,0)\),
  \((P-1,P-1),(\lfloor P/2\rfloor,1),(P-1,3\bmod P)\)
  and \((1,\lfloor P/2\rfloor)\). Test every nonempty
  contiguous query with inner twist of order 17 and outer
  exponent \(0,1,7\). Compare direct strip enumeration,
  reindexing and twisted polynomial reduction, including a
  singular geometric denominator. Require a failure when
  ignoring the wrap scalar.
* Check the production exponents, wheel modulus and eligibility
  using small integers. Use a single local thread, no production
  powers, new predictor data, accelerator or cloud.

## An additive signed row

Set \(k=83048208,\ X=2^{2k+1},\ A=X-1,\ n=65536\).
Use the [41,003-prime wheel](quadratic_line_proth_density.md)
\(L\) of all primes splitting two through \(2^{20}\). Write
\[
 Y=\frac{A}{L\sqrt X},\qquad
 N_y=A^2-XL^2 y^2,\qquad
 Y_c=(1-2^{-27})Y .
\]
The queried odd integers satisfy \(|y|<Y\). We count
primes only in the core \(|y|<Y_c\). The exterior positive
labels still enter the coefficient and their marks must
be charged. For \(F=\Delta^9\) or \(\Delta^{17}\) over
the binary field put \(f_y=[q^{N_y}]F\), zero outside
the queried interval. The [Gaussian identity](quadratic_line_radius_euler_sources.md)
gives equality at every positive label, including common
factors. In particular \(f_{-y}=f_y\).

Let \(D\) be the product of the 31 primes through 127,
a 162-bit integer. Take \(P_0\) least above \(Y/n\)
and congruent to one modulo \(D\). For each array draw
independently
\[
 P=P_0+Dk',\qquad 0\le k'<2^{82292400}
                       \quad\text{uniformly}.
\]
The [wheel width](quadratic_line_radius_reciprocal.md)
\(2^{755449}\le L<2^{755450}\) gives
\[
 2^{82292742}<P<2^{82292744},\qquad
             1<nP/Y<1+2^{-140}.
\]
Indeed \(0<P-Y/n\le D2^{82292400}\).
The start can use the exact integer square root of
\(\lfloor(X-2)/(nL)^2\rfloor\) for \(\lfloor Y/n\rfloor\),
since \(A^2/X=X-2+1/X\). For the core endpoint use
the integer square root of
\(\lfloor (X-2)(2^{27}-1)^2/(2^{54}L^2)\rfloor\).
The dropped fractional numerator is positive and below one.

For each centered residue \(|h|\le(P-1)/2\) put
\[
 y_i(h)=(2i+1)P+2h,\quad
 S_h=\sum_{i\in\mathbb Z}\alpha^i f_{y_i(h)}
 \qquad (\operatorname{ord}\alpha=65537).
\]
Here \(\alpha\) is the [norm-one tag](quadratic_line_radius_code.md).
Since \(Y<nP\), the only possible indices are
\(-n/2\le i<n/2\). Every interior index has
\(|y_i(h)|<(n-2)P<Y_c\). All positive labels at the
two endpoints are retained. The \(n\) indices have distinct
tags. A singleton or pair is recovered by the signed
decoder of the [original pool](quadratic_line_radius_pool.md).

### Supply, eligibility and overlap

Each signed odd \(y\) in range has a unique representation.
Choose \(h\) as the centered residue of \((y-P)/2\bmod P\),
then \(i=((y-P)/2-h)/P\). Sign reversal sends
\((i,h)\) to \((-1-i,-h)\). A row contains a repeated
absolute label only at \(h=0\), an event of probability
\(1/P\). The two opposite rows have the same labels with
reversed indices and
\(S_{-h}=\alpha^{-1}S_h^{65536}\). Other rows at fixed
\(P\) have disjoint labels.

There are \(M_c=\lfloor(Y_c+1)/2\rfloor>2^{82292757}\)
distinct positive odd core arguments. The corresponding
labels decrease strictly. Each has
\[
 N_y>A^2(2^{-26}-2^{-54})>2^{332192807}
                 >10^{99999999}.
\]
For the last inequality one can use
\(\log_{10}2>.30102999566398\). For example bound the
logarithms of 2 and 10 by summing
\(2\sum_{j=0}^{199}z^{2j+1}/(2j+1)\) with
\(z=(x-1)/(x+1)\) and adding at most
\(2z^{401}/(401(1-z^2))\) for the tail.

Define \(C\) as the number of signed positions in one
row giving a core prime. The exact mean for uniform \(h\)
at every fixed \(P\) is
\[
 \mathbb E(C\mid P)=\frac2P
       \#\{0<y<Y_c:\ y\ \text{odd},\ N_y\ \text{prime}\}.
\]
Assume a fresh prime proportion at least \(.87/2^{23}\)
among the \(M_c\) core arguments. The displayed expectation
is then at least
\[
 \frac{.87 n}{2^{23}}(1-2^{-27})(1-2^{-139}).
\]
This counts the two signs separately, including the
exceptional row. One may charge that row in full in a
probability lower bound. The prior multiplicative sampling
mean alone does not establish this new assumption.

## Removing the wraps in the coefficient

Draw \(a_0,b\) independently and uniformly modulo \(P\),
using representatives in \([0,P)\). Set
\[
 k_v=\left\lfloor\frac{a_0+bv+(P-1)/2}{P}\right\rfloor,
 \qquad h_v=a_0+bv-Pk_v .
\]
At any two distinct positions in \(0\le v<128\), the
difference is a unit modulo \(P\). Inverting the two
linear equations gives pairwise independent centered
rows conditional on \(P\). This includes nonunit \(b\)
and \(b=0\). The two arrays are fully independent.
Within one array a pair of positions shares labels only
if \(h_w=\pm h_v\), of probability at most \(2/P\).
Across two independent arrays, each of at most \(n\)
absolute arguments in the first row occupies at most
two possible rows of the second. Thus a union bound for
any overlap between sampled rows among 255 positions is
\(\binom{255}2\,2n/2^{82292742}\). Pairwise independence
of the input samples already includes these coincidences.

For a consecutive interval \(T\) and an independent random
norm-one \(\beta\), request
\[
 \boxed{\quad
 [q^{A^2}]F(q)\sum_{v\in T}\sum_{i\in\mathbb Z}
 \beta^v\alpha^i
 q^{XL^2(P+2a_0+2Pi+2bv)^2}
       =\sum_{v\in T}\beta^v\alpha^{-k_v}S_{h_v}.\quad}
\]
In the inner sum substitute \(i'=i+k_v\). The unrestricted
signed index absorbs every wrap. The result is the square
of a linear form in two integer variables, on one strip
with \(v\) bounded. No search for a favorable step is
required. The known nonzero row scalings preserve the
two-term cancellation argument conditional on the array.
Multiply a recovered weighted leaf by
\(\beta^{-v}\alpha^{k_v}\) before decoding. The [sieve and
probability calculation](quadratic_line_radius_strip_sieve.md)
prices this acquisition target.

## One fixed univariate input

There is an equivalent computation in a single Laurent
variable. Write
\[
 B(z)=[q^{A^2}]F(q)
     \sum_{r\in\mathbb Z} z^r q^{XL^2(1+2r)^2}
     =\sum_{r\in\mathbb Z} f_{1+2r} z^r .
\]
This finite input is common to all periods, seeds, slopes
and masks. With \(Q=q^{8XL^2}\), the last theta before
coefficient extraction equals the Jacobi product
\[
 q^{XL^2}\prod_{j\ge1}
 (1+Q^j)(1+z Q^j)(1+z^{-1}Q^{j-1}).
\]
In \(\mathbb F_{2^{32}}[z,z^{-1}]/(z^P-\alpha)\)
use the basis \(1,z,\ldots,z^{P-1}\). The requested value is
\[
 \boxed{\ [z^{a_0}]\ z^{-(P-1)/2}B(z)
                 \sum_{v\in T}(\beta z^{-b})^v .\ }
\]
Indeed the residue test gives
\(r=(P-1)/2+a_0+bv+Pi\) and the reduction contributes
\(\alpha^i\) even for negative \(i\). For the geometric
mask one may concatenate blocks using
\(G_{r+s}(w)=G_r(w)+w^rG_s(w)\) with
\(G_j(w)=1+\cdots+w^{j-1}\), then shift by the start.
This works even when \(1+\beta z^{-b}\) is singular.
Writing \(g=(b,P)\), singularity is equivalent to
\(\beta^{P/g}=\alpha^{b/g}\) by the compatibility of
\(z^b=\beta,\ z^P=\alpha\) in the algebraic closure.

### Why the proof and composite estimate still apply

For every positive label let \(s=L|y|\). The high word
\((N_y-1)/X=X-2-s^2\) is five modulo eight, hence
\(N_y\ge5X+1\), including in the exterior region.
The arguments in the [radius proof](quadratic_line_radius.md)
exclude squares and proper odd powers using only
\(0<s^2<X-2\) and oddness. Every prime divisor of
\(A\) exceeds \(2^{25}\). An inert prime dividing a
label would have to divide \(A\), where two is a square.
The wheel then excludes every prime through \(2^{20}\).
The [quarter-exponent proof](quadratic_line_proth_fold.md)
with \(d=KL|y|,\ K=2^k\), gives exactly
\[
       N_y\ \text{prime}\quad\Longleftrightarrow\quad
       2^{(N_y-1)/4}=-1\bmod N_y .
\]
At a prime, \(A/d\) is a square root of two with
quadratic character \(-1\) by reciprocity. On a pass,
the order of two at each prime divisor has two-part
\(X/2\). That divisor is one modulo eight, so two is
a square there and the divisor is at least \(X+1\),
above \(\sqrt{N_y}\). Every selected label still needs
this test and independent replay.

The [mark law](quadratic_line_radius.md) charges a false
positive only for \(N_y=pw^2\), \(p\) prime and \(w>1\).
For fixed \(i\), varying \(h\) supplies one step-two
interval of \(P\) odd absolute arguments with constant
sign before taking absolute values. At the two boundaries
count only the positive labels. For upper bounds use the
full containing progression and retain the positivity
condition whenever imposing the cofactor size.

To apply the [expanded square-tail calculation](quadratic_line_radius_short_word.md),
the multiplier in the norm is now \(Z=KL\), with
no slope factor. For \(g=(A,y)\), \(g\mid w\).
For \(g\le2^{256}\) the containing progression in
\(|y|/g\) has length \(V=P/g+O(1)>2^{82292485}\)
with rounding error below one, and
\[
                  (X/g)/(ZV)<2^{18}.
\]
These improve the respective inputs \(2^{82292457}\)
and \(2^{47}\) in that calculation. For \(w/g\le2^{100}\)
the prime cofactor exceeds \(2^{36000000}\) even at the
extreme boundary, since \(N_y>5X,\ w\le2^{356}\).
The reduced root classes still have step \(2(w/g)^2\).
The possible large gcd, the intermediate square range,
and the large-square boxes use the same \(A\), a longer
containing interval and the odd multiplier \(L\) alone.
No additional auxiliary prime or odd-period factor is lost.
Thus the same upper debit \(.0004 n/2^{23}\) applies to
composite marks anywhere in the row. Primes outside the
core incur a separate probability charge.

## Replay and acquisition cost

Run the [standalone control](quadratic_line_radius_pool_geometry.py)
with

    rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_pool_geometry.py

The M4 used .08 CPU seconds, .10 wall seconds and
16,384,000 bytes peak RSS. The two positive counts
agreed in parity on 201 labels. Thirteen geometries
gave 243 rows, 564 opposite-sign pairs, 38 of those
self-opposite in their row assignment, and 84 clipped
slots. All 36 pair laws agreed, including two failures
of independence at nonunit differences. The direct
strip terms agreed with reindexed rows and the folded
tape on every term of 1,950 interval queries. There
were 1,428 nonzero answers and 200 queries at singular
denominators. Omitting the wrap scalar broke 1,219 answers.

A length-128 query uses at most 8,388,608 nominal slots.
The geometric mask has at most 128 terms. A dense reduced
polynomial would need \(4P>2^{82292744}\) bytes. Even
storing the common unreduced bit for each positive core
argument takes over \(2^{82292757}\) bits, exceeding
\(2^{82292690}\) years of streaming at 320 decimal GB/s.
These charges apply to explicit tables. A direct scalar
evaluation of the Jacobi product against the finite
geometric mask would avoid writing them. The change in
geometry removes the mixed quartic and separate wrap
runs, with no measured improvement in the cost of acquiring
the bit or proof. No training or predictive holdout entered
the arithmetic checks.
