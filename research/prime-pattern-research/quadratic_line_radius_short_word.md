# One short signed twist and a nonzero child

## Protocol · 2026-12-18

Test a different use of a field answer. Require a
nonzero sum on singletons and most pairs. Recurse on
one signed progression at a time to find a mark.
Compare this with the [32-bit pair decoder](quadratic_line_radius_code.md)
and [ordinary parity](quadratic_line_radius_moments.md).
Pay for every repeated call. Predict that a one-byte
answer should approach the list threshold, even when
one cannot uniquely decode a single address from it.

* Take \(1\le n\le2^{17}\), \(r=\lceil\log_2 n\rceil\)
  and \(I=k-h-2r-10\) in the [same radius law](quadratic_line_radius.md).
  Extend the supply, proof and composite charge to
  nonpowers of two. Check the joint sieve at the
  shortest interval. For each tested width assume a
  fresh normalized mean at least .87. Keep
  \(W=2^{23}\) as the normalization for both mean
  and error, charging every slot even beyond \(W\).
* Put \(t=|1+4i|\) for consecutive signed \(i\),
  and use tags \(\alpha^i\) of period \(2^d-1\)
  at \(d=1,2,3,4,5,6,7,8,17\). Try to prove
  optimality for root detection from the given
  two moment bounds and a linear binary answer of
  that width. Charge all equal-tag pairs. Compare
  first crossings at 32,768, 65,536 and 69,141
  slots, including a negative case. Optimize the
  sufficient bound over integer widths for fixed
  independent batches, with and without \(Mn\le W\).
  Check both sides of each crossing, recovery depth,
  radius setup and acquisition budget.
* Test the signed weighted Jacobi product for each
  node through depth five and the corresponding
  positive-point count on \(a=9,11\), odd \(U\)
  through 11 whenever nonempty. Verify all words
  and recovery paths on all supports of up to ten
  slots, including multiple cancellations, negative
  indices and the two boundaries. Try dropping the
  sign in the exponent and omitting a class collision.
  Compare explicit tag multiplicities with the formula
  at production widths, without building a target
  number. Use the existing proof and replay prices,
  one low-priority core, no new prediction data or
  accelerator work.

## The width can vary through 131,072

Put \(k=83048208,\ X=2^{2k+1},\ A=X-1\). Keep
the 755,450-bit wheel \(L\) of all primes \(1,7\bmod8\)
through \(2^{20}\). Write \(h=755450,\ n\) for the
chosen width and \(r=(n-1).\mathrm{bit\_length}()\).
Choose \(u_0\) as the first odd integer above
\(u_*=\sqrt X/(2nL)\), then \(u=u_0+2j\) with
\(0\le j<2^I,\ I=k-h-2r-10\) uniform.
Write \(U=Lu\), \(N_t=A^2-XU^2t^2\).

Since \(n\le2^r\),
\[
  0<(u-u_*)/u_*<2^{-r-8.5},\qquad
  2n-\tfrac12<A/(\sqrt XU)<2n.
\]
Thus the positive labels have odd \(1\le t<2n\).
They are distinct over all seeds at that width by
the slope-ratio argument in the [original construction](quadratic_line_radius.md).
Different widths need not give disjoint populations.
The minimum label obeys the stronger bound
\[
 N_t>A^2\left(1-\left(\frac{2n-1}{2n-1/2}\right)^2\right)
     >A^2/(2n)>2^{4k-17}>10^{99999999}.
\]
The middle inequality follows from \(n/2-1/4>0\).
The upper bound \(N_t<X^2\), wheel, exclusion of
proper powers and deterministic quarter-exponent
test at base two carry over. A contracted triangular
table through \(\lfloor(A^2-XU^2-1)/(8XU^2)\rfloor\)
needs at most \(\lceil n^2/2\rceil\) bits.

### Rechecking both error terms

The smallest \(I\) is 82,292,714. In the
[composite charge](quadratic_line_radius.md)
the slope now has at most 18 bits, still below
every prime divisor of \(A\). The lower interval
exponent for \(V\) becomes 82,292,457 and
\(X_g/(Z_t V)<2^{47}\). In the large-square
range this gives \(T/D<2^{694}\) and
\(MT/D<2^{394}V\) in its box notation. At most
five of the 1,215 auxiliary primes at least 11
can be lost, since \(2^{18}<11^6\). Keeping
1,200 leaves the zero term below \(2^{-461}V\).
The odd period uses \(h+18\) in place of \(h+15\).
The Cauchy bound stays below \(2^{79206555}\).
The reduced main term costs at most \(2^{-999878}V\).
The divisor factor uses \(27+41003+18\) bits
in its exponent bound. The two remaining counts
are below \(2^{79926850}\) and \(2^{19508333}\).
Hence the large-square tail remains below
\(2^{-400}V\). The small-square and gcd bounds
still give combined loss below .000396261 per
\(W=2^{23}\) slots including this tail. Use the
old upward rounding to .0004.

As \(4n\le2^{19}<2^{20}\), every pair still
has four distinct roots at the active split
primes of the [joint sieve](quadratic_line_radius_moments.md).
At \(z=2^{41146000}\) its endpoint is below
\(2^{-564}\). The denominator lower bound
\(666759272324\) and joint prime ceiling
\(v=1.5\cdot10^{-12}\) survive. This step
concerns the unsampled finite population.
For each width separately we **assume**
\(\mathbb E C\ge n\ell,\ \ell=.87/W\), where
\(C\) counts genuine primes in the batch.
The local prediction .89969000–.89972519 for
\(W\mathbb E C/n\) uses the same wheel and
log-height bounds. The enlarged intervals
have their own unverified means.

## A signed twist on one bilateral product

For each slope use its unique representation
\[
 t=|1+4i|,\qquad -\lfloor n/2\rfloor\le i<\lceil n/2\rceil .
\]
Take a primitive element \(\alpha\) of the binary
field of degree \(d\), of order \(R=2^d-1\).
At \(d=1\) use \(\alpha=1\). For the actual
ordinary marks \(f_t\) the requested answer is
\[
       S=\bigoplus_i f_{|1+4i|}\alpha^i .
\]
The signed index matters. Writing \(T(t)=(t^2-1)/8\)
gives \(T(1+4i)=2i^2+i\). For a child
\(i=c\bmod M,\ M=2^j\), choose the signed
representative \(c\) with \(|b|<2M,\ b=1+4c\).
After taking out the initial monomial \(y^{T(b)}\)
and putting \(x=y^M\), the last factor is
\[
 \begin{aligned}
 P_{M,c}(x)
   &=\alpha^c\sum_{s\in\mathbb Z}\alpha^{Ms}x^{2Ms^2+bs}\\
   &=\alpha^c\prod_{j\ge1}(1+x^{4Mj})
     (1+\alpha^M x^{4Mj-2M+b})
     (1+\alpha^{-M}x^{4Mj-2M-b}).
 \end{aligned}
\]
This is Jacobi's triple product with base \(x^{4M}\).
Taking \(y=q^{8XU^2}\) and restoring \(q^{XU^2}\)
gives the third factor of the coefficient at \(A^2\)
with either \(\Delta^9\) or \(\Delta^{17}\).
Its other factor is still binary. The
[initial sections](quadratic_line_radius_bilateral.md)
and [Gaussian substitution](quadratic_line_radius_rotation.md)
apply termwise.

### Stop when the remaining tags form a basis of their span

On a nonzero parent query just one child. If
its answer is nonzero retain it. If it is zero
retain the other child with the parent's word.
A nonzero branch always contains a mark, even
when many other contributions cancel. At depth
\(j\) a surviving progression has at most
\(\lceil n/2^j\rceil\) consecutive values of
the progression index. Its tags are consecutive
powers of \(\alpha^{2^j}\) times a nonzero scalar.
As Frobenius is an automorphism and \(\alpha\)
has degree \(d\), the first \(d\) powers are a
binary basis. Solve the at most \(d\)-column
system in the retained branch to recover all
its marks. Thus only
\[
       k_d(n)=\max(0,\lceil\log_2(n/d)\rceil)
\]
additional calls are required **once**. This
basis observation was supplied independently
by a prime-researcher. Unique pair decoding
of each root word is unnecessary.

## A sharp detection bound for the two given moments

First replace marks by true prime flags. For
\(n=qR+a,\ 0\le a<R\) the number of unordered
pairs with the same tag is
\(H(n,R)=R\binom q2+aq\), since the signed
indices form an interval. If \(D\) counts such
pairs among the primes, then pointwise
\[
 [S\ne0]\ \ge\ C-\binom C2-D .
\]
Check \(C=0,1,2\) directly. For \(C\ge3\)
the right side is nonpositive. Each pair of
positions costs at most \(v\), yielding
\[
 p(n,R)=n\ell-v\left(\binom n2+H(n,R)\right),
 \qquad
 F_M(n,R)=1-(1-p(n,R))^M-\kappa Mn,
 \quad \kappa=.0004/W .
\]
Use the raw expression even where negative as a
vacuous lower bound. With \(M\) independent uniform
draws, a nonzero prime-only word somewhere gives
success except on the event of a composite mark
in the planned slots. The last term charges
that event even on unused draws. Every recovered
candidate proceeds to deterministic proof.

Among binary linear \(d\)-bit responses detecting
every singleton, all tags must be nonzero, so
there are at most \(R\) available labels. Balancing
their counts minimizes equal pairs by convexity.
The signed interval attains this minimum.
For \(n\le69142\) assign probability \(v\) to
each pair alone, \(\ell-(n-1)v\) to each singleton
alone and the rest to the empty set. All masses
are nonnegative and the mean and pair ceilings
are attained. Detection on this law attains the
one-draw bound for balanced tags. This proves
worst-case optimality for **nonzero root detection**
in this class under the two moments. All optimized
widths below lie in this range. This artificial law
says nothing about attainment on actual primes,
performance on zero words, or acquisition cost.

## Optimizing the number of independent draws

For fixed \(M\) the sufficient bound is discretely
concave in \(n\). Indeed \(p(n+1)-p(n)=
\ell-v(n+\lfloor n/R\rfloor)\) decreases weakly,
and \(1-(1-p)^M\) is increasing and concave for
\(p<1\). Use neighboring comparisons to maximize
on the allowed integer interval. The tables give
the **first root count for the bound**, with one
maximizing width there. Recovery calls are extra.
The penultimate probability is maximized at its
own width. All budget columns include recovery.

| Bits | Width | Draws | Extra calls | Slots | Best floor one draw earlier | Floor | Seconds per call |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 14,004 | 599 | 14 | 8,388,396 | .49996444 | .50011917 | 29,984–33,609 |
| 2 | 21,024 | 399 | 14 | 8,388,576 | .49992077 | .50015185 | 44,505–49,886 |
| 3 | 24,528 | 342 | 13 | 8,388,576 | .49994506 | .50020216 | 51,776–58,036 |
| 4 | 26,296 | 319 | 13 | 8,388,424 | .49989391 | .50016754 | 55,363–62,056 |
| 5 | 27,147 | 309 | 13 | 8,388,423 | .49997611 | .50026271 | 57,082–63,984 |
| 6 | 27,594 | 304 | 13 | 8,388,576 | .49995546 | .50024619 | 57,982–64,993 |
| 7 | 27,869 | 301 | 12 | 8,388,569 | .49977937 | .50007210 | 58,723–65,824 |
| 8 | 27,962 | 300 | 12 | 8,388,600 | .49982837 | .50012758 | 58,912–66,035 |
| 17 | 28,055 | 299 | 11 | 8,388,445 | .49987528 | .50017183 | 59,292–66,461 |

This first table requires \(Mn\le W\). The second
allows more slots and charges every one at the
same rate.

| Bits | Width | Draws | Extra calls | Slots | Best floor one draw earlier | Floor | Seconds per call |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 34,539 | 388 | 16 | 13,401,132 | .49999701 | .50089060 | 45,484–50,984 |
| 2 | 51,809 | 258 | 15 | 13,366,722 | .49880914 | .50015273 | 67,309–75,450 |
| 3 | 60,444 | 221 | 15 | 13,358,124 | .49843826 | .50000695 | 77,862–87,279 |
| 4 | 64,761 | 207 | 14 | 13,405,527 | .49959820 | .50127503 | 83,147–93,203 |
| 5 | 66,920 | 200 | 14 | 13,384,000 | .49900141 | .50073621 | 85,867–96,251 |
| 6 | 67,999 | 197 | 14 | 13,395,803 | .49929136 | .50105311 | 87,088–97,620 |
| 7 | 68,539 | 195 | 14 | 13,365,105 | .49848316 | .50026177 | 87,921–98,554 |
| 8 | 68,809 | 195 | 14 | 13,417,755 | .49984464 | .50162538 | 87,921–98,554 |
| 17 | 69,078 | 194 | 12 | 13,401,132 | .49940813 | .50119740 | 89,201–99,989 |

Probabilities are displayed to eight decimals.
For 65,536 positions and a byte, 195 draws also
work, with just 13 additional calls. At 69,141
positions the ordinary bit gives \(p<\kappa n\),
so this sufficient bound never reaches half.
The independent exact-fraction check gave the
following crossings, also matched by ball arithmetic.

| Bits | 32,768 | 65,536 | 69,141 |
| ---: | ---: | ---: | ---: |
| 1 | 389 | 1,991 | none |
| 2 | 299 | 278 | 291 |
| 3 | 280 | 223 | 226 |
| 4 | 273 | 207 | 208 |
| 5 | 270 | 200 | 200 |
| 6 | 269 | 197 | 197 |
| 7 | 268 | 196 | 195 |
| 8 | 268 | 195 | 195 |
| 17 | 268 | 194 | 194 |

### Excluding earlier crossings

Without the cap any width passing by draw 400
requires \(p\ge .5/400\) by the union bound.
Always \(p<.0036\) by maximizing the quadratic
with \(H\) dropped. On these widths the increment
\(p(1-p)^M-\kappa n\) is positive through draw 400
since \(.00125(1-.0036)^{400}>\kappa 2^{17}\).
It suffices to check the best width one draw before
each crossing.

With the cap, let \(p_*(x)=a x-bx^2\) for real \(x\),
\(a=\ell+v,\ b=v(1+1/R)/2\). At integer widths
\(p\le p_*\) by the square-mean bound on tag counts.
The function \(-\log(1-p_*(x))/x\) is decreasing
for \(x>0,\ p_*\ge0\), since its derivative times
\(x^2\) is at most
\((p_*^2-bx^2)/(1-p_*)<0\) using \(a^2<b\).
Thus at fixed total slots the relaxed bound only
improves when spread over more draws. Take \(M_0\)
one below each reported cap crossing. Through
\(x=W/M_0\) the relaxed bound is increasing in
width. Indeed \(1-p_*\ge1-aW/M_0\) and
\((1-aW/M_0)^{M_0}>.3\) for \(M_0\ge280\).
The replay checks \(.3(a-2bW/M_0)>\kappa\).
Even at the fractional endpoint the relaxed
bound is below .5 in each row. Hence no smaller
draw count can pass. This optimizes the given
formula for a common width and a fixed response
degree. It does not optimize the cost of computing
different answers.

## Replay and costs

Run the [replay](quadratic_line_radius_short_word.py)
using the [one-thread command](quadratic_line_supply.md)
with the script name replaced. A prime-researcher
independently checked the width extension, and
another reproduced all 27 fixed-width crossings
or failures with rational arithmetic. The M4
used .72 CPU seconds, .78 wall seconds and
78,266,368 bytes peak RSS. The run rechecked the
old and new square-tail exponents, 322 miniature
radius endpoints, all finite field periods and
1,507,005 tag positions. The 2,142 products with
17,280 normalized coefficients agreed with direct
signed progressions and positive-point sums.
Using unsigned exponents broke 259 answers.
Among 18,414 miniature masks and 81 planted full
width singletons there were 16,425 nonzero
answers. All recovered a mark, with 21,983
additional calls. There were 1,980 nonempty
cancellations including 210 pairs. Omitting the
extra equal-pair charge fails on every such pair.

A 27,962-slot draw has \(2^{82292718}\) possible
seeds, requiring 10,286,590 bytes for one stored
seed. Its full triangular table would occupy
48,867,091 bytes. The byte plan asks for at most
312 responses including the successful descent.
An implementation can keep a single active
seed and stop on the first nonzero response.
The 65,536-slot alternative has \(2^{82292716}\)
seeds and a 256 MiB triangular table if materialized.
Generation of such a table is an open cost.

Budget 75 days of reserves including initialization,
retries and validation, one millisecond per planned
slot, and two full paths of 25.722–38.582 modeled
T4 days for proof and independent replay, including
the successful attempt. Divide what remains in
365 days by all root and child calls to obtain the
average allowances in the tables, rounding down.
The prime mean, hardware estimates, setup, acquisition
of the weighted coefficients and delivery within these
allowances are unverified. Reducing the number of
answers gives no measured reduction in search time.
