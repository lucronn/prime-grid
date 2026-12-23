# Short recurrences at rational slopes

## Hypotheses and controls · 2026-12-19

The [first slope polynomials](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalslope.md)
had minimum weights \(1,1,2,3,5,8\). Test the following conjecture
from the first four exact polynomials for the **fixed** slope three.
For \(Y=X^{24}\), \(X=qE(q^{24})\), let \(H_{a,P}\) count
positive odd pairs \((r,z)\) with \(3\nmid r\) and
\(r/z=\pm a\bmod P\) at \(N=r^2+6z^2\). Put
\(H_{a,P}=X^7 R_{a,P}(Y)\).
We predict for powers of two \(P\ge4\)
\[
             R_{3,4P}=Y^{P^2/4}(R_{3,2P}+R_{3,P}).
\]
Check periods through 256. Use a direct recomputation with only
the two required slopes, higher precision, and an independent
orientation of the same pairs. Hold back the period 256 result
for the conjecture. The minimum across other slopes might be
smaller. For slope one try a three-term recurrence on the
differences \(U_P=R_{1,P}+R_{1,2P}\). Infer coefficients from
periods through 256 by a Frobenius-linear system and check at
512 without refitting. Use a separately priced finite run.
Try to prove both statements or reject on any discrepancy.

For any exact rule count the terms of the expansion and what
happens at the requested addresses. Compare clipped toy masks
and direct pairs. Check whether neighboring terms collide and
whether selecting only a few slopes could work at the original
budget. Count zero-valued requests. Credit a saving only for an
algorithm computing the scalar including initialization, all
auxiliary coefficients, and decoding.

## A finite proof from exact seeds

Use the [joint degree theorem](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminaltrace.md)
and the [rational-slope rotation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalhankel.md).
The first says that the coefficients through energy
\(P^2/2-1\) determine the whole polynomial, since
\(\deg R_{a,P}=(P^2-16)/48\) and \(X\) has leading term \(q\).
Hence one can prove a small seed by finite enumeration.

The second gives a vector of dimension two for slope three and
three for the differences at slope one. For clarity, orient the
signed pair by \(r=az+Pk\), \(k>0\). At slope three
\[
 5N=3(5z+Pk)^2+2P^2k^2,\qquad 3\nmid k.
\]
At slope one
\[
 7N=(7z+Pk)^2+6P^2k^2,\qquad 3\nmid (7z+Pk).
\]
The line \(k=0\) contributes \(X(q^7)\) in the second case.
Taking the difference between periods \(P,2P\) removes that
line and keeps exactly odd \(k\). For each fixed \(k\), the
signed square variable lies in the class \(Pk\) modulo five
or seven. The zero class cancels by sign. Doubling \(P\)
permutes the paired classes of \(k\) and raises the series in
the \(k\) coordinate to their fourth powers.

For either sequence let \(b_n\) be its value at
\(P=4\cdot2^n\), normalized by \(X^7\), and \(m=2\) or 3
its ambient dimension. The first \(m+1\) vector iterates
are dependent. If the \(m\)-square matrix
\[
     M_{ij}=b_{i+j}^{\,4^{m-1-i}},\quad 0\le i,j<m
\]
is invertible, the first \(m\) vectors are independent. Indeed
a dependence pushes forward by the iterated fourth-power map
and gives a dependence of the displayed columns. Expressing
the last vector in that basis gives
\(b_{n+m}=\sum_{j<m}c_j^{4^n} b_{n+j}\).
Solving against the column at \(j=m\) recovers
\(c_j^{4^{m-1}}\) by Cramer's rule. Each root in the formulas
below is a monomial or polynomial with all exponents integral.
Injectivity of Frobenius determines the root uniquely.

### Slope three

At \(P=4,8,16,32\) the exact seeds are
\[
             1,\quad Y,\quad Y^4+Y^5,\quad Y^{17}+Y^{20}+Y^{21}.
\]
The determinant is \(Y^4\) and both solutions are \(Y^{16}\).
Thus both \(c_j=Y^4\). This proves the proposed identity at
**every** dyadic \(P\ge4\), or equivalently
\[
                  H_{3,4P}=X^{6P^2}(H_{3,P}+H_{3,2P}).
\]
The two summands in parentheses have disjoint polynomial
supports after normalization. At \(P=4\) this is immediate.
The next step shifts by \(P^2/4\), strictly above the degree
of \(R_{3,2P}\). Induction proves the number of surviving
monomials at period \(4\cdot2^n\) is the Fibonacci number
\(F_{n+1}\), with \(F_1=F_2=1\). This also proves that
listing even this sparse representation remains exponential
in the bit length of the period. An alternative proof via
[discriminant minus fifteen](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalfifteen.md)
contracts the entire convolution with the sibling at once.

### Slope one

Here \(b_n=U_P=R_{1,P}+R_{1,2P}\).
The six seeds through \(P=128\) use ordinary periods through
256. The determinant is \(Y^{186}\). The three solutions
in increasing order of delay are
\[
            Y^{576},\qquad Y^{768},\qquad Y^{512}+Y^{1024}.
\]
All polynomial divisions are exact. Taking sixteenth roots
and iterating gives
\[
 U_{8P}=Y^{9P^2/4}U_P+Y^{3P^2}U_{2P}
                 +(Y^{2P^2}+Y^{4P^2})U_{4P}.               \tag{1}
\]
Thus an apparent four-branch series contains a cancellation
between two different scales.

Write \(V_{4P}=U_{4P}+Y^{P^2}U_{2P}\). We show that
\(Y^{P^2}U_{2P}\) is precisely the separated upper part of
\(U_{4P}\), with \(\deg V_{4P}<P^2\). The base case uses
\[
 U_4=Y,\quad U_8=Y^2+Y^5,\quad
 U_{16}=Y^9+Y^{10}+Y^{18}+Y^{21}.
\]
For any \(P\) the nonzero odd \(k\) gives \(N\ge(6P^2+1)/7\).
The first exponent of \(U_P\) is therefore at least
\(P^2/28-2/7\) and in particular \(P^2/32\), checking
\(P=4,8\) directly. Its largest exponent is
\(P^2/12-1/3\). In (1) combine the middle two matching terms
to obtain
\[
 U_{8P}=Y^{9P^2/4}U_P+Y^{2P^2}V_{4P}+Y^{4P^2}U_{4P}.
\]
The first block lies below \(7P^2/3\), the second lies in
\([5P^2/2,3P^2)\) by the induction hypothesis and the lower
bound for \(U_{4P}\), and the last starts above \(4P^2\).
This proves disjointness and the asserted upper-part induction.
Consequently the weights \(w_n\) of \(U_{4\cdot2^n}\) obey
\[
 w_0=1,\qquad w_1=2,\qquad w_2=4,\qquad
 w_{n+3}=2w_{n+2}-w_{n+1}+w_n.
\]
Since \(\deg R_{1,P}<P^2/32\), each \(U_P\) adds its
entire weight to the growing polynomial for slope one.

## Independent finite checks

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalfib.py) builds the Euler coordinate
from odd squares prime to three and uses direct congruence
enumeration and signed orientation independently. All
series agree through \(N=135151\) on their admissible class.
The slope-three weights through 256 were \(1,1,2,3,5,8,13\).
The slope-one weights through 512 were
\(1,2,4,8,15,27,48,85\), with difference weights
\(1,2,4,7,12,21,37\). The two reserved periods agreed.
The first implementation of the recovery check compared
the powered Cramer coefficients with unpowered series, so
it stopped on the already known order-two case, before
either reserved period was tested. Applying \(4^{m-1}\)
to the series in that comparison corrected the verifier.

The [general rotation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalhankel.md)
passed 10,260 bit comparisons for both the original slope
and its sibling at periods 4 through 64, for rational slopes
\(1,3,7,1/3,9,3/5\). Omitting the exact line changed
70 bits. These checks include different slopes with the same
norm parameter 55. A small ambient dimension \(h\le H\)
covers only \(O(H/P)\) of all slopes at period \(P\).
The [exact order proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalhankel.md)
subsequently showed that each individual difference sequence
needs its full dimension. The [mixture bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalorder.md)
addresses cancellations between different rational lifts.

The independent identity at discriminant minus fifteen passed
135,152 bits. Omitting both odd-prime exclusions changed 198.
At \(P=4,8,16,32,64\) on the three clipped grids there were
150 slot checks, 13 odd outcomes and 15 pooled checks, nine
odd. Of 482 inner requests 376 survived after cancellation
within a pool, 93 of them with positive bit. The shifted
product gave the same answers without these internal requests.
Omitting the exclusion at five changed three slot answers.
The signed-root calculation used 1,046 square checks on 180
clipped positions at six periods through 128, yielding 64 hits.
Using the unadjusted sign at five would miss 22 of these.
All 174 affine predictions with \(Q\mid S\) held, and
75 beyond the stated precision failed.

For the production moduli \(Q\ge 2^{K/2}\), slope three
needs at most two square checks per position after finding
the prescribed dyadic root. Yet the chance of finding even
one represented position there across 256 starts is below
\(2^{-41622661}\), without a prime-density assumption.
At \(Q=D\), even using every ratio of positive odd integers
through \(2^{27872461}\), selected after seeing the starts,
gives an upper below \(2^{-145}\) on any representation.
See the [size and multiplicity bounds](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalfifteen.md).
These shortcuts meet the scalar requirement only in a region
that cannot supply the target odds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalfib.py
~~~

On Apple M4 with Python 3.14.6 the final run used .77 CPU
seconds, .80 wall seconds and 52,248,576 bytes peak RSS.
Including the failed checker and successive extensions, the
five runs used 2.29 CPU seconds and 2.38 summed wall seconds.
The [pooled acquisition price](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
still requires a fast computation covering the full set
of slopes.
