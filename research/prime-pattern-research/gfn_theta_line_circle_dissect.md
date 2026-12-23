# How many binary sections survive the triangular dissection?

## Protocol before testing · December 21, 2026

Use the [indefinite triangular expression](gfn_theta_line_circle_section.md#three-equal-signed-counts)
on the [positive progression](gfn_theta_line_circle_cofactor.md#a-longer-interval-of-starts).
Try to merge low coordinate classes by taking the rank-mask
XOR **before** completing the two high words. Compare with
the actual masked modular predicate on the same coordinates.
Predict at least \(2^{55999983}\) independent binary rows
at one dyadic split for **every nonzero** mask on the
panel, including the [one- and three-bit selectors](gfn_theta_line_circle_half.md#binary-filters-at-one-index)
and each nonzero recovery lane. This tests an exact
separated representation of the modular filter. The final
scalar after integer equality is a separate question.

Require agreement with the ordinary Gaussian parity on
small admissible progressions including a larger transfer
shift. Compare the predicted affine line with a direct
quadratic table. Check every nonzero mask on eight slots
at small widths and keep a larger width for transfer.
Compare direct binary rank with the bound using generic
odd starts and the same masks. Drop the quadratic correction,
omit negative triangular indices, and remove two precision
bits from a complete rank sum. Require failures of the first
two changes and complete cancellation in the last control.
Reject the identity or rank claim on any counterexample.
Use one low-priority local thread, no fitting, GPU, cloud
or target-size tests. Aim for under one CPU second.

### Stronger test after the binary replay

All toy modular tables reached full row rank, above the
binary bound. Add **every** odd wheel prime and the
modulo-three condition jointly to the binary congruence.
Use the freedom in the high words to select a translate
through one prescribed row at a time. Predict full rank
\(2^{56000009}\) by bounding the weighted cost of other
retained rows using just two primes. Verify the two small
prime constants and the physical inequality exactly.
At smaller widths, test all translated conic intersections
at five, seven and eleven, then impose those primes and
three together. Check every pivot's retained cost and
compare the combined tables directly with the integer
congruences. Test that a rank-independent odd predicate
is essential by changing the multiplier of i.

## The triangular congruence

Let \(s=112000000,\ n=2^{23},\ H=2^s P w\), where w is
odd, P is the product of primes from five through \(2^{25}\),
and \(H=1\bmod3\). Put \(h_i=H(1+3i)/8\).
For \(f(x)=2x^2+x\), the values on signed integer x
are the triangular numbers exactly once, with index
\(\iota(x)=2x\) at \(x\ge0\) and \(-2x-1\) otherwise.
The signed triangular identity gives the parity at i as
the number modulo two of
\[
    2f(x)-f(y)=h_i,\qquad \iota(y)<\iota(x).
\]
For a fixed nonzero mask \(w_i\) in the binary field,
first ask for the pointwise precheck
\[
    \sum_{0\le i<n} w_i
      [\,2f(x)-f(y)=h_i\bmod L\,].
\]
Take \(r=56000009,\ D=2^r,\ M=4D,\ C=3P\).
We will use \(L=8D^2\) and \(8D^2 C\).
Rows are \((a,b)=(x\bmod D,y\bmod 2D)\).
Columns are the two high words \(u,v\) in
\(x=a+Du,\ y=b+2Dv\).

Since \(f(z)-f(t)=(z-t)(1+2z+2t)\), f permutes
every binary residue ring. Only one b per a is possible,
given by \(f(b)=2f(a)\bmod 2D\). There are D such
rows. At each one the binary congruence for slot i is
\[
 \begin{aligned}
 v&=c_a+S_a u+B_a i\bmod M,\\
 c_a&=\frac{2f(a)-f(b)-H/8}{2D}(1+4b)^{-1},\\
 S_a&=(1+4a+2D)(1+4b)^{-1},\qquad
 B_a=-\frac{3H}{16D}(1+4b)^{-1}.
 \end{aligned}
\]
Indeed after division by \(2D\) the quadratic terms
are \(2D u^2-4D v^2=2D u\bmod M\).
For distinct rows a and j,
\[
 v_2(b_a-b_j)=1+v_2(a-j),\qquad
 v_2(S_a-S_j)=2+v_2(a-j).
\]
The first follows from the permutation property and the
defining congruence. For the second, cross multiplication
gives two terms, one with \(4(a-j)\) times an odd unit
and one with \(4(b_a-b_j)\) times an odd unit.

## Isolating one row at a time

Work in \(A=\mathbb F_2[Z]/(Z^M+1)\), with \(t=1+Z\)
and \(t^M=0\). Encode a row for fixed u by its binary
polynomial on the \(M\) values of v. The polynomial is
\[
        R_a(u)=Z^{S_a u}F_a,\qquad
        F_a=Z^{c_a}\sum_i w_i Z^{B_a i}.
\]
We have \(2^{v_2(B_a)}=M/(2n)\). Thus the order of
\(Z^{B_a}+1\) at t is \(M/(2n)\) by Frobenius. A
nonzero mask polynomial of degree below n has order at
one at most \(n-1\). Substituting gives
\(\operatorname{ord}_t F_a<M/2=2D\), even for an
all-slot XOR. At **two fewer** binary digits that XOR
is identically zero, since slots i and \(i+n/2\)
then give the same congruence.

On any subset J of the rows and a pivot \(a\in J\),
use the polynomial
\[
     \prod_{j\in J,\ j\ne a}(X-Z^{S_j})
\]
to combine the columns \(u=0,\ldots,|J|-1\) in A,
using its coefficient of \(X^u\) as multiplier.
This annihilates all other rows. On the pivot the
additional t-order is exactly
\[
       V_a(J)=\sum_{j\in J,\ j\ne a}4\cdot 2^{v_2(a-j)}
\]
when this is below M. If \(V_a(J)\le2D\) the pivot
survives. Thus a binary dependence supported in J
must assign it zero. For the first \(K=2^k\) rows
every pivot costs \(2kK\) by counting the differences
of each order. Taking \(k=r-26\) proves at least
**\(2^{55999983}\)** independent rows with the binary
congruence alone.

## Why the whole odd wheel still allows full rank

For each pivot choose one pair of residues \(\alpha,\beta\)
modulo C solving \(2f(\alpha)-f(\beta)=H/8\bmod C\).
This condition is common to all slots since \(3H/8\)
is a multiple of C. For every requested binary column
\(u,v\bmod M\), lift both high words by CRT to obey
\[
        Du=\alpha-a\bmod C,\qquad
        2Dv=\beta-b_a\bmod C .
\]
The odd predicate on row j now depends only on
\((\alpha+j-a,\beta+b_j-b_a)\), independent of both
binary column indices. It retains a subset J containing
the pivot. We may choose a different submatrix of
columns to isolate each pivot in the **same** matrix.

At three take \((\alpha,\beta)=(2,0)\). At each prime
dividing P the equation is
\[
         2(4\alpha+1)^2-(4\beta+1)^2=1.
\]
The origin in the original coordinates works. At the
two primes \(p=65537,131071\) instead choose independently
and uniformly on this conic. There are \(p\pm1\) points,
by the split product or the norm from the quadratic
extension. A nontrivial translate has at most two
points in common, since subtraction gives a line and the
nonsingular projective conic contains no line. Thus a
second row j survives at p with probability at most
\(2/(p-1)+[p\mid j-a]\).

For any odd d, among the differences with
\(d\mid j-a\) and \(v_2(j-a)=e<r\), there are at most
\(2D/(d2^e)\) possibilities by counting both signs.
Their total contribution summed over e is at most
\(8rD/d\). Expand the product of the two probability
bounds to get
\[
 \mathbb E V_a(J)
 \le 8rD\prod_{p=65537,131071}
                 \left(\frac2{p-1}+\frac1p\right)
 <.47D .
\]
Some choice therefore isolates a in the preceding
polynomial argument. This works for each pivot, so
the combined predicate has **full binary rank
\(D=2^{56000009}\)** on the D viable rows.

The CRT columns fit inside the triangular cone. For
any requested slot of height h, choose high words in
the common interior rectangle
\[
 .52\sqrt h < x < .54\sqrt h,\qquad
 .24\sqrt h < y < .26\sqrt h.
\]
Both coordinates are positive with the required
ordering. The real level crosses this rectangle.
Each high word needs at most \(MC\) consecutive
values, with one extra step for all its low offsets.
The [odd primorial](gfn_theta_line_linear.md#two-complete-progressions)
has 48,402,919 bits, so \(2DMC<2^{160402940}\)
whereas each interval has width above \(2^{166096396}\).
The choices do not require enumerating negative indices
or exploiting a point outside the real search box.

## Scope, cost and replay

An exact sum of binary products of separate low and
high functions representing this modular predicate
requires D terms with the wheel. A linear state table
at this split needs at least D dimensions. One bit per
explicit term already exceeds the annual \(2^{67}\)-bit
transfer budget at 320 GB/s. The proof permits implicit
arithmetic, a different split or computing only the
final aggregate. In particular the rows can be evaluated
one at a time by the affine formula. Their rank gives
no lower bound on the final integer-equality answer.

The [shared affine reader](gfn_theta_line_circle_section.md#price-over-the-actual-starts)
uses over \(2^{110730951}\) setups at a different
precision. These counts price separate operations.
No measured discovery saving, 0% and 1.0000×.
Generation and reserves take 75 days and the proof and
independent replay each take 7,390,834.534344016 modeled
seconds. The remaining 10,295,930.931 seconds cover
all extraction and excess work. The matched estimate
stays [112,704.968230 / 113,828.111210 T4-years](gfn_wave_dispatch.md#repricing-on-the-same-valuations)
at nominal / .99 for just over 50%.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_dissect.py
~~~

The [direct checks](gfn_theta_line_circle_dissect.py)
matched 192 actual small Gaussian parities, with 75
errors omitting negative indices. At \(r=3,4,5,6\)
and odd multipliers one and seven, all 22,016 affine
entries matched the direct quadratic lookup. Omitting
the secant changed 11,008. Every one of 2,040 nonzero
mask matrices had full binary row rank. At five, seven
and eleven all 192 nonzero shifts had at most two
intersections each. With three restored, the 56 CRT
pivots gave 10,752 simultaneous checks, with 280 errors
changing the multiplier of i in the odd condition.
The chosen shifts in these small examples already
removed every other row. They do not measure physical
survival rates. The arithmetic proof covers all starts
and masks with no fitted features or multiplicity search.

The initial and extended M4 replays used .28 CPU / .36
summed wall seconds and 30,097,408 bytes peak RSS.
An independent check retained interfering rows on all
56 pivots at \(D=8,16,32,\ C=15\), using four slots
and every nonempty mask. Direct quadratic evaluation on
795,136 lifted coordinates and cyclic shift operations
reproduced 840 pivot orders and 3,045 annihilations.
Omitting a required factor failed 2,991 times.
This cost .55 CPU / .59 elapsed seconds, peak
17,301,504 bytes. The next test is
whether summing over the high words with the **exact**
integer constraint permits cancellation that cannot
occur in a pointwise representation of the precheck.
