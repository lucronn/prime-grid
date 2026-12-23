# Single prefix parities on a wheel without spill guards

## Protocol · 2026-12-19

Replace the [two-bit reading rule](prime_norm_ideal_read.md)
by one bit of the ordinary positive norm count on one
contiguous interval. Use the [low origin](prime_row_origin.md)
and no cyclic wrapping. Spend the saved guard space on an
odd primorial through \(2^{25}\). Compare three independent
rows of \(L=2^{21}\) positions with an enlarged first row of
\(7L/4\) or \(2L\). Query roots in order until an odd answer.
Skip the last root and recover by keeping an odd left child
or taking the right child. Test the extra pair coverage on
the untested root. Compare equal widths with the ceiling
from 22 arbitrary hidden bits and one output. Price one
deterministic primary and a separate signed replay at the
previous T4 rates, 75 days reserve, three hours for setup
and bookkeeping, 12–60 input seconds and .002002 execution
loss. Require at least .502 after all debits and zero prior
exclusions. Retain the earlier direct projection until an
exact reader is priced.

Try one common slope and four independent anchors of widths
\(2L,L,L/2,L/2\) so that all answers are coefficients of
the same formal series. Bound the union of successes at
fixed slope before averaging the pair terms. Also test the
three-row version at \(2L,L,L\) and the four-row version
with the wheel through \(2^{24}\). Include both orders of
the telescoping inequality. Use directed analytical wheel
bounds and the two-endpoint prime count, assuming Dirichlet
GRH. The physical schedule choices were informed by
preliminary estimates. The replay tests sufficient bounds
and identities, with no fitted prime rate.

* Check all binary words through length 16 at dyadic sizes,
  including singletons, empty inputs, every pair and every
  higher weight. Compare direct child queries to prefix
  descent, both orientations, clipped padding, call counts,
  the exact missed pairs and an incorrect direction. At
  physical size use sparse singleton and pair placements
  on both sides of each split, including the last real slot.
  Test the stopping rule and the ordering bound on a small
  product of row laws.
* For \(m=480,\ A=127+480a,\ 0\le a<8\), test strides
  \(480\Delta,\ 9\le\Delta<13\), lengths 4, 8, 14 and
  16. Compare every prefix of the deleted Euler product to
  direct positive representation counts and FLINT-certified
  primes. Include a false mark, a nonempty even count and
  a wrong denominator. Compare all fixed-slot pair counts
  with an independent frozen-first-label sum clipped to
  the real anchor and slope limits. Use small disjoint
  intervals to test the data path. No physical labels,
  FFT or production sieve.

### Selection using a compressed input

Separately test whether a small explicit table on the
[outer bits](prime_norm_section_shift.md) can identify
a prime by another policy even with unlimited evaluation
on the remainder. In each of the three equal independent
rows pick 128 bits across both ends of the two words
before the draw. Compress all 384 bits jointly before
seeing the middle bits. Grant the selector the full
middle words and the joint message. Test a 100-bit
message and the case of one missing anchor bit per row.
Use an additive large sieve on two shifted linear forms
and count coincident slots. Test the implications on toy
progressions with repeated contexts, zero shifts, unequal
buckets and an encoder that sees the middle as a control.
Require a bound on the final single proposal. A lower
bound on mistakes of an intermediate answer alone does
not settle this test.

### Stronger bound after the initial design

Also allow 378 joint message bits. Use the first four
conditional context masses in each row in decreasing
order. Dominate prime presence by mutually exclusive draws
with probabilities \(v,v,v,1-3v\). For each interleaving
sum the positive excess over the two-row ceiling across
the 64 tuples. Preliminary counts suggest an extremum
at order 011222200011. Confirm using an integer replay
including ties and row symmetry. Test the limitation
at five missing bits with a product of sizes 1, 2 and
16. For the arithmetic use small prime-pair sieves
and direct context tables, with the actual matched-slot
cross terms retained. The resulting estimate should
hold for the **best** policy allowed by the message,
including an unlimited-cost final decision.

## Unguarded progression and price

Write \(H=332192840=2k,\ X=2^H,\ K=2^{k+400},\)
\(J=K/2^{32}\). Take \(W\) to be the odd primorial through
\(Y=2^b\), with \(b=25\) unless specified. As in the
[low-origin design](prime_row_origin.md), put
\[
 w=\operatorname{bits}(W),\quad
 \ell=\min\{j\ge w+457:j\text{ odd}\},\quad
 d=k-\ell,\quad D=2^d,\quad m=2DW .
\]
By the [primorial estimate](quadratic_line_radius_strip_grh.md)
including the factor three gives \(w\le48574163\).
Thus \(\ell\le48574621,\ d\ge117521799\) and
\(2^{k-458}<m<2^{k-456}\). Choose the odd residue
\(0<c_0<2W\) such that \(Dc_0-1\) is one at every
odd wheel prime except two at five. For row capacity
\(n_*\) let
\[
 \begin{aligned}
 A_0&=m\lceil X/(2^{27}m)\rceil+Dc_0-1,\qquad
 A=A_0+ma,\quad 0\le a<K,\\
 \Delta_0&=\lfloor255X/(256n_*m)\rfloor,\qquad
 s=m(\Delta_0+b'),\quad 0\le b'<J,\quad
 N_i=A+is,\quad 0\le i<n\le n_*.
 \end{aligned}
\]
Use independent uniform words. The independent designs
take \(n_*=n\) in each row. The shared design uses
\(n_*=2L\) for all rows and one common slope word.
Every draw is accepted. Since \(mK/X<2^{-56}\),
\(mJ/X<2^{-88}\) and \(n_*\le2^{22}\), we have
\[
 X/2^{27}<A<X/2^{26}<s,\qquad N_i<511X/512 .
\]
The labels have at least 100 million decimal digits,
are 31 modulo 96, are two modulo five and avoid every
wheel prime. There are \(n\) distinct labels per row.
Independent draws can coincide.

For \(Z\) the number of primes in a row, use the
following uniform bounds per slot and per distinct pair.
Singles are conditional on **every** slope, pairs
averaged over the slope. Set
\[
 \eta_b=\frac1{2(.69314 b)^2},\quad
 u_0=\frac{1.781\,bL(1-\eta_b)}{H},\quad
 v_0=\frac{1.782\,bL(1+\eta_b)}{H-27},\qquad
 \delta=2^{-180}.
\]
With \(u=u_0(1-\delta),\ v=v_0(1+\delta),\)
\(c=v_0^2(1+\delta)\), the single probability is in
\([u/L,v/L]\) and the pair probability at most \(c/L^2\).
The [two-sided product bounds](quadratic_line_radius_strip_square_budget.md)
applied at \(Y\) give the displayed main terms. Assume
Dirichlet GRH and apply the [two-endpoint count](quadratic_line_radius_strip_grh.md)
at step \(q=m\) for the first slot and \(q=m(j-i)\)
for the second at \(i<j\). Count from the first term
minus one to the last term plus \(q-1\), giving a
length of exactly \(q\) times the number of terms.
The endpoints are between \(X/2^{27}\) and \(X\).
Both steps have exactly the same prime support since
\(j-i<Y\).

For the pair freeze \(z=a+i\Delta,\ \Delta=\Delta_0+b'\).
The allowed slopes form a contiguous interval of
length \(T_z\). For the main term sum \(T_z\) over
first-prime hits by returning to fixed slopes. There
are fewer than \(2K\) values of \(z\) because
\(n_*J<K\). Each endpoint pair costs at most
\(2^{k+29}\) in the prime count, giving the additive
errors \(2^{-371}\) for singles and at most
\((v_0/L)2^{-371}+2^{-338}\) for pairs. Both fit the
stated relative slack. In particular, under GRH
each slot has more than \(2^{k+377}\) prime anchors
at every slope even after the distance check below.

Use the [ordinary mark](prime_row_lambert.md), the
parity of positive solutions to \(4x^2+3y^2=N\).
Each prime is marked. A composite mark requires
\(pf^2\) with \(p\) prime and \(f>Y\). The
[cofactor calculation](prime_cube_wheel.md) for
\(f\le2^{128}\) uses the same interval divided by
\(f^2\), with lower logarithm \((H-283)\log2\).
There is one reduced prime class for each coprime
\(f\). The summed endpoint error per slot is at most
\(2^{-371}\sum_{f\le2^{128}}1/f\). Larger \(f\)
cost at most \(K/f^2+1\) anchors per eligible \(f<2^k\).
Thus the probability of any false mark on \(n\) slots
is at most \(n\epsilon/L\), with
\[
 \epsilon=\frac{v_0(H-27)}{Y(H-283)}+L2^{-127}.
\]
For \(b=25\), \(u>.28062076,\ v<.281715,\)
\(c<.07936333,\ \epsilon<8.4\cdot10^{-9}\).

At any fixed slope \((N_i+1)/D\) is uniform over
odd residues modulo \(D\). Require distance from
\(D\mathbb Z\) of at least \(2^{H-2d}\) on the
selected label. The [proof](prime_cube_certificate.md)
applies with \(N_i+1\le511X/512\) and \(D>512\).
The union loss over all rows is at most \(2^{H-3d+24}\)
with \(3d-H-24\ge20372533\). Budget \(2^{-60}\)
for this. Use the [trace-three proof and signed
independent replay](prime_cube_compact.md) on just
the proposed integer. Each path uses at most
\(3k+\ell-4=546863877\) squares and
\(4k+2\ell-5=761534917\) linear steps at the upper
\(\ell\). On the projected T4 at .0066899224 seconds
per square and zero to .001 per linear step, the
remaining annual allowance after the stated reserve,
setup, bookkeeping and input is **16,205,116–17,728,234
seconds**, or **195.71–214.10 hours per prefix** if
spread uniformly over 23 calls. This must cover the
wheel, residue construction, generation, acquisition,
traffic, retries and recovery. Three independent rows
cost 124,572,603 packed random bytes, four with common
slope 103,810,509. These are total stream lengths.

## One bit per prefix

Write \(E(q)=\prod_{j\ge1}(1+q^j)\) over the binary
field. As in the [earlier single deletion](quadratic_line_radius_strip_singular_cube_grid.md),
Euler and Jacobi give \(E^7=E(q^4)E^3\) with exponents
\(2j(3j-1)+t(t+1)/2\) for integer \(j\) and \(t\ge0\).
Multiplication by 24 and addition of seven give
\(4(6j-1)^2+3(2t+1)^2\), ranging over each possible
positive pair exactly once on these labels. Because
\(0<A<s\), the prefix through index \(i\) is exactly
\[
 [q^{(N_i-7)/24}]\frac{E(q)^7}{1+q^{s/24}}.
\]
This is a formal power series with an ordinary lower
endpoint. No cyclic reduction or upper spill guard
is used. One shared slope fixes the entire series.

Query each full row up to the penultimate one until
an odd answer. Descend that row, or the untested last
row if all earlier answers are even. Pad the first
row to its next power of two with known zeros when
needed. At each split ask for the prefix through
the midpoint, clamped to the real range. Keep the
left part on odd and the right part on even. The
prefix before the retained part is always even,
so every answer equals the parity on the left child.
An odd parent always leaves an odd child. A selected
padding position or failed primary ends the attempt.

First analyze exact prime indicators. For a tested
root of size \(n\) the probability of an odd count
is at least
\[
 p_n=nu/L-2\binom n2 c/L^2
\]
by the pointwise minorant \(Z-Z(Z-1)\). On the
untested final row of size \(n\) a single prime is
always found. A pair is found exactly when it first
separates after a possibly empty chain of right
halves. If both enter the same discarded left block
then every remaining query is empty. The successive
discardable blocks have lengths \(n/2,n/4,\ldots,1\),
so the number of missed pairs is
\((n-1)(n-2)/6\). The success indicator is at least
\(Z-\binom Z2\) minus the number of such pairs on
the row. For \(Z\ge3\) this is nonpositive. Use
\[
 t_n=nu/L-\left(\binom n2+(n-1)(n-2)/6\right)c/L^2 .
\]

At independent slopes let \(p_j\) be these lower
bounds, using \(t_n\) only on the last row. Success
is at least \(1-\prod_j(1-p_j)\) before debits.
At a common slope the average pair estimate is
insufficient for that product. Conditional on the
slope the anchor draws are independent and each
success probability is at most \(n_jv/L\). Expand
the conditional union in **reverse** order, replacing
each preceding failure factor by its uniform lower
bound before averaging. This gives the floor
\[
 \sum_j p_j\prod_{k>j}(1-n_k v/L)
 -\epsilon\sum_j n_j/L-.002002-2^{-60}.
\]
The change of order concerns only the union of
ideal successes. The physical procedure always scans
the largest rows first. A false mark anywhere is
debited even if never queried.

| Slopes | Wheel bits \(b\) | Row sizes in units of \(L\) | Net floor |
|---|---:|---|---:|
| Independent | 25 | 1, 1, 1 without protected pairs | .48840853 |
| Independent | 25 | 1, 1, 1 | .50528619 |
| Independent | 25 | 1.75, 1, 1 | **.53414209** |
| Independent | 25 | 2, 1, 1 | .53152172 |
| Common | 25 | 2, 1, 1 | .49604863 |
| Common | 24 | 2, 1, .5, .5 | .50208608 |
| Common | 25 | 2, 1, .5, .5 | **.50638785** |

The largest independent floor here uses 7,864,320
slot occurrences. The common four-row schedule uses
8,388,608. Selecting the first, second or last branch
takes at most 23 answers, since each extra tested root
reduces the remaining depth by one. An independent
prime-researcher checked the three-row probabilities,
price and pair geometry. Neither the toy frequencies nor
the query counts provide a price for a physical read.

For independent equal rows, if only the replies and
independent coins determine the proposed index, 22
bits allow at most \(2^{22}=2L\) distinct outputs at
fixed coins. The union within each row costs at most
\(v/L\) times its number of outputs. Across independent
rows concentrate these counts into two whole rows to
maximize the union, by minimizing the product of the
failure factors at an endpoint of each two-way split.
The resulting ceiling \(1-(1-v)^2<.484067\) applies to
this equal-width hidden model only.

## Replay

The [prefix replay](prime_norm_prefix.py) passed 65,814
binary words, 43 missed pairs, 30 wrong-direction
controls, 286 physical-width singleton and 282 pair
checks. All 65,536 small stopping cases and 810
conditional telescoping inequalities passed. Of 188
distinct toy labels, 69 were FLINT primes, nine were
false marks and 48 were occupied with even counts.
All 1,344 prefixes matched, changing the denominator
failed 555 times and 120 clipped pair counts agreed
with 533 simultaneous prime occurrences.

~~~sh
nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_prefix.py
~~~

The reduced run used .52 M4 CPU seconds, .56 wall
seconds and 28,917,760 bytes peak RSS. The separate
[compressed selector](prime_norm_prefix_message.md)
test grants unlimited arithmetic on part of the input.
