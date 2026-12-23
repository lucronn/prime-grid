# Completing the central mask on certified Gaussian zeros

## Protocol · 2026-12-18

Keep the [single line](quadratic_line_radius_strip_single.md)
and its original addresses. Test a prime-researcher's
matching construction on the central cut of the
Gaussian section. Two entries may share a rectangle
if both crosses have valuation one at 3 or 11.
Build classes in linear time. Count the rectangles,
the original taps and the entries after literal
expansion. Require an expected rectangle count
below .497 times the width for the first three
line questions considered separately, charging
rounding, padding and true residue frequencies.
Try to prove a limitation of this completion
even with overlapping rectangles.

* Check every local pair inside opposite classes
  at both primes and find spurious matches from
  ignoring the second digit. Compute the exact
  distribution and the resulting square-root
  error term. Check the finite Fourier estimate
  on complete periods and every truncated ending
  at powers of two through 32.
* At \(a=13,19,\ X=2^a,L=1\) take all positive
  odd arguments within the radius. Check all
  matched rectangles directly on a shared Gaussian
  table, including both crossed entries. Compare
  the diagonal with the first positive form via
  an independent square table. Use both primes and
  then only 3. Require failure of at least one
  first-power shortcut on an actual crossed entry.
  At \(a=127,L=1\) use 32,768 positions in two
  length-16,384 progressions sharing a uniform step,
  at the first prime period above the radius.
  Use seed 3111089. Verify the actual valuations
  and arithmetic costs, with no high theta table.
  One low-priority local thread, no production powers,
  cloud or new prime-density sample.

## Crossed entries in the same binary section

Write \(X=2^{166096417}, A=X-1,\ R=2^{83048207}\).
Use the original wheel \(L\) and the uniform signed
odd argument \(y\) from the [unscreened line](quadratic_line_radius_strip_single.md).
Split \(T=((Ly)^2-1)/8=Rh+l\) with \(0\le l<R\).
At slot \(i\) set
\[
 U_i=A^2-X(1+8l_i),\qquad V_i=8XRh_i,\qquad
 N_{ij}=U_i-V_j.
\]
In the section \(B\) of the [agreement study](quadratic_line_radius_strip_agreement.md)
the coefficient for that cross counts positive
odd points of \(x^2+16z^2=N_{ij}\) modulo two.
Valuation one at 3 or 11 forces this count to
vanish. Both primes are three modulo eight, so
two is a nonsquare. Since the exponent of \(X\)
is odd and \(A\) is a unit there, neither prime
divides any diagonal \(N_{ii}\). We use only
\(\Delta^{17}\) at crossed labels.

For a group \(S\) in which every pair of different
slots gives zeros in both directions, replace
the diagonal sum by one rectangle,
\[
 [z^{X/8-1}]B(z)\left(\sum_{i\in S}z^{l_i}\right)
                       \left(\sum_{j\in S}z^{Rh_j}\right).
\]
It returns exactly the same parity. The method
also works after restricting each group on an
adaptive query. It leaves every original address
unchanged. In particular it needs no signed
overlap in the middle bits.

## Deterministic grouping with the square lifts checked

Set \(n_i=N_{ii}\). For each \(p=3,11\) use
the residue \(n_i\bmod p^2\). At \(p=3\)
the possible residues modulo nine are 1, 8, 2
and 5, since \(X=2\bmod9\). Orient the first
as plus and all others as minus, with \(d=1\).
At \(p=11\), \(X=95\bmod121\), \(A^2=3\bmod121\).
Orient \(3,4\bmod11\) as plus and \(8,7\) as
minus with \(d=3,4\) respectively. Pool the two
unmatched residues \(1,6\) into one key with a
fixed bit.

For a matched pair write \(n_+=d+pa,\ n_-=-d+pb\)
modulo \(p^2\). Take \(C=\{0,\ldots,(p-3)/2\}\)
and \(E=2C\). Choose deterministically
\[
 c\in C,\quad c+a\in E,\qquad
 e\notin E,\quad e+b\notin C\pmod p .
\]
At 11, \(E-C\) covers every residue. At three
the only plus type has \(a=0\). In both cases
the two complements have total size \(p+1\),
so the choice of \(e\) exists. Use the least
solutions. The local key is \(d\) together with
\(V_i-pc\bmod p^2\) on plus and
\(V_i-d-pe\bmod p^2\) on minus.

When the keys agree and the signs differ, the
two crossed labels modulo \(p^2\) are
\(p(a+c-e)\) and \(p(e+b-c)\). Both have valuation
one by construction. This is precisely where
checking only the first digit can fail.

In each joint key place the slots into lists by
their two orientation bits. Form a rectangle from
the first element of each nonempty list, then
from their second elements and so on. Any two
members differ in at least one orientation, so
one of the two primes certifies both crosses.
The cost is exactly the sum, over keys, of the
largest list length. There are \(9\cdot243=2187\)
keys and at most four lists per key. Arrays of
slot numbers and counts permit linear grouping.
At the widest stage three bytes per slot number
use 12,582,912 bytes, plus list offsets and counts.
The residues can be taken during address generation.
Full exponents must still be regenerated or stored.

## Why the two digits have the required distribution

The following calculation applies to a uniform
slot on the odd period \(Q\) of the line. Put
\(D=9\cdot121\). The pair \((Ly,V)\bmod D\)
is within relative error \(2^{-40000000}\)
of uniform in every cell. Since \(L\) is coprime
to \(D\), fix \(y\bmod D\). Write \(y=2t+1\)
on \(Q\) consecutive integers and \(t=t_0+Du\)
on the selected class. Then
\[
 l\equiv L^2t(t+1)/2+(L^2-1)/8\bmod R,\qquad
 V=X((Ly)^2-1-8l).
\]
At fixed \(y\bmod D\), the latter map is an
invertible affine change from \(l\bmod D\).

For nonzero frequency \(k\bmod R\), put
\(m=R/\gcd(k,R)\). The phase in \(u\) has odd
quadratic and linear coefficients over \(2m\).
Translation by \(m\) negates it, since \(m\) is
even. Only a residual interval of length below
\(2m\) remains. If its sum is \(S\), expanding
the squared magnitude at difference \(h\) gives
\[
 |S|^2\le 2m+2\sum_{1\le h<2m}
       \min(2m,1/(2\|ch/m\|)),\qquad c\ \text{odd},
\]
with \(2m\) at a zero denominator. Multiplication
by \(c\) permutes each period. Summing reciprocals
from both ends yields \(|S|\le4\sqrt{m(1+\log(2m))}\).
The set of \(l\in[0,R)\) congruent to a particular
digit modulo \(D\) is an arithmetic progression.
Its normalized Fourier coefficients have absolute
sum at most \(2+\log R\), by the geometric sum
and permutation by \(D\) modulo \(R\). Thus the
count in a joint cell differs from \(Q/D^2\) by
at most
\[
 4\sqrt{R(1+\log(2R))}(2+\log R)+Q/(DR)+2 .
\]
The last terms pay for rounding the progression
lengths at frequency zero. Since \(Q>2^{82292758}\),
this proves the relative estimate. No claim of
independence of every sampled position is needed.

## Expected count for one question

Under the uniform residue law the key within
each matched type is uniform, since its translation
depends only on the diagonal. The local masses
from enumerating \(Ly\bmod p^2\) are

| Prime | Plus, minus by type | Pooled |
| --- | --- | --- |
| 3 | \(1/3,2/3\) | 0 |
| 11 | \(1/11,2/11\) and \(2/11,2/11\) | \(4/11\) |

For \(M\) slots retain the more frequent orientation
at 3. For each remaining type at 11 keep a larger
orientation, breaking ties arbitrarily. Their
ideal total is \(16M/33\). We must pay for cases
where the empirical maximum differs from this
choice. For an imbalanced comparison let \(Z\)
be the count on the rarer side minus that on
the larger side, with expectation \(-g\).
Pairwise independence of all original slots,
including across the two starts, gives variance
at most the expected sum of both counts. In a
one-to-two comparison this is \(3g\) in the
ideal law. Since \(Z_+\le(Z+g)^2/(4g)\), the
mean excess is at most \(3/4\).

There are \(9(4\cdot121+1)=4365\) comparisons
at three, allowing a separate excess at each
orientation of 11. After keeping the larger
orientation at three, another \(9\cdot121=1089\)
imbalanced comparisons remain. For the 1,089
ties the retained total mass is \(8/33\), and
the mean excess via half the absolute difference
and Cauchy–Schwarz is at most
\(\sqrt{1089\cdot8M/33}/2=\sqrt{66M}\).
The finite cell error perturbs the ideal means
and variances by at most their relative error
for positive sums. Each imbalanced gap changes
by at most three times that relative error, and
any tie drift is bounded by the corresponding
sum times the relative error. For \(M\le2^{22}\)
these combined errors are below .01, absorbed
in the rounding of \(4090.5\) to 4,091.

Consequently
\[
           \mathbb E\,\#\text{rectangles}
                \le16M/33+4091+\sqrt{66M}.
\]
At the three widths \(2^{22},2^{21},2^{20}\)
the respective upper ratios are .489791, .492410
and .496684. Removing nonpositive addresses or
pairs of repeated addresses cannot increase a
maximum list length. Positive labels outside
the prize core still enter the query. These
are unconditional expectations for each planned
draw. No independence after an adaptive restriction
is presumed. The deterministic grouping remains
correct on every restricted list.

## A lower bound allowing overlapping rectangles

An independent prime-researcher supplied a rank
test. Use the \(M\) selected low and high indices
on the [distinct-address event](quadratic_line_radius_strip_single.md).
A completion matrix \(F\) has ones on the diagonal
and may have other ones only at certified zeros
from these primes. For each prime \(p\) inject
its residues into the field of 16 elements by
\(f_p\). The matrix
\[
 H_{ij}=\prod_{p=3,11}(f_p(U_i)+f_p(V_j))
\]
has rank at most four by expansion. It vanishes
at every allowed off-diagonal and is nonzero
on the diagonal. The entrywise product of \(F\)
and \(H\) therefore has rank \(M\). Multiplying
two rank-one matrices entrywise gives rank at
most one, so \(\operatorname{rank}F\ge M/4\).
Extending the field preserves the binary rank.
This also applies to overlapping rectangles and
cancellations. It covers completions using only
the two indicated prime witnesses.

## Arithmetic replay and costs

The [replay](quadratic_line_radius_strip_crosses.py)
verified 27 and 15,972 local opposite pairs and
5,456 complete or partial Fourier sums. On 45
and 362 positive arguments the two-prime method
used 42 and 309 rectangles. Using three alone
needed 31 and 241. Small lists often improve
when pooled into fewer keys. Every certified
cross was zero on the direct Gaussian section.
Dropping the second digit at three introduced
three nonzero crosses at exponent 13 and twelve
at exponent 19.

At exponent 127 the 32,768-slot draw used
21,856 rectangles at three and 17,719 with both
primes. Every one of the 43,466 additional
crosses in the latter case passed. Address setup
and grouping took 14.566 and 38.294 CPU ms.
The literal two-prime expansion thus visits
76,234 entries against 32,768 diagonal taps.
Pruning the known zeros returns to the original
list. The measured compression is in the number
of rectangles. An evaluator must still obtain
the associated theta coefficient.

The [seven-group line](quadratic_line_radius_strip_single.md)
keeps its conditional .502071896893 chance,
8,323,072 planned positions, 75-day preparation
and retry reserve, 1 ms per position and two
25.722–38.582 day T4 proof and replay paths.
The mean allowance is 799,158–895,782 seconds
per reply. Neither the upper bound on rectangle
count nor the rank inequality establishes a time
per coefficient or a production speedup.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_crosses.py
~~~

The M4 used .43 user and .04 system seconds,
.49 wall seconds and 88,866,816 bytes maximum
RSS. All additional calculations were on paper.
