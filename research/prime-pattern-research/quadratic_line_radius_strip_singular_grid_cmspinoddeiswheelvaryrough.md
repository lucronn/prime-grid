# Can all the shifted ordinary coefficients cancel or be sieved away?

## Protocol · 2026-12-19

Use the [isolated terms](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarysection.md)
\(H_J=X^7Y^{J^2}\), where \(J\) is any positive power of
two, including one. Allow arbitrary finite mixtures of
different \(J\) and different Hecke scales \(L=1\bmod24\)
below \(2^{111490500}\). Charge only the ordinary addresses
left after pooling, merging all repeated terms, applying
all common-divisor corrections and removing any address
with any prime divisor through \(2^{1000000}\) for free.
Test whether converting a universal identity for \(X^7\)
to such addresses can leave a short explicit list. Also
consider identities whose correctness is required only
on the [actual wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md).
Allow an implicit reader with no list as a separate question.

For finite tests, use the five first-span witnesses from the
[Hecke replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhecke.md) on all norms \(7+24i\)
for \(0\le i<64\). Include every common-divisor correction.
Use duplicate and distinct inputs on pooled lists and cancel
modulo two. Compare the dot product against ordinary positive
pairs by trial division of the remaining toy addresses.
Test the exact reconstruction of collision pairs across
dyadic scales by the difference of squares, including
repeated centers. Compare the order-three and order-five
Bonferroni truncations to direct counting on odd \(s\)
through 511 with small-prime sieves through 19 and 29.
Verify the production inequalities using just logarithms.

Separately check the [signed ternary involution](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarypair.md)
through norm 4,095 at \(J=2,4,8,16\) for four mask choices
per period using the bottom child, the top child and two
nonconstant choices on parent labels. On each actual norm
class build the unary weights by the dyadic contraction.
Compare the signed triples, both high terms independently,
the diagonal and the original masked conic. Try dropping
the sign gate, the boundary or the full smaller correction.
Test the obstruction using 13 at powers of two from 128 to
4,096. Reject any exact identity on one incorrect response.
These are deterministic controls, with no prime prediction
or training and no selection of apparently favorable runs.

## A lower bound after free screening and global cancellation

Let \(K=166490646,\ D=2^{111490646}\). Use any nonempty
pool of fewer than \(2^{24}\) distinct retained norms,
after removing duplicates modulo two.
Thus \(2^{2K-133}<N<2^{2K-1}\),
\(N=D-1\bmod2D,\ N=1\bmod3\).
For each norm take an exact identity
\[
             X^7=\sum_{(J,L)} T_L H_J,                       \tag{1}
\]
with positive dyadic \(J\), \(1\le L<2^{111490500}\),
\(L=1\bmod24\), and no repeated pair at a given norm.
The identity can vary by norm. Apply it to that norm and
expand only the square variable, leaving the ordinary
\(X^7\) coefficients as the requested data.

**Claim.** For each retained norm more than \(2^{K-149}\)
distinct ordinary addresses survive all the following
operations together.

* Identify equal integer addresses across every scale,
  every common-divisor correction and every norm.
* Cancel equal terms modulo two.
* Discard for free every address having any prime divisor
  through \(2^{1000000}\).

This is a lower on the support in the formal dot product.
The value of \(X^7\) at a surviving address can still be zero.
Other identities can cancel terms after evaluating the
conic or some part of it. The result leaves open any method
that avoids listing this support.

### One long square progression per input

At output index seven the left side of (1) has coefficient
one. By the [Hecke formula](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhecke.md),
at least one term has \(7L\ge7+24J^2\). For that \(J\)
take the **largest** \(L\) occurring at this norm. Use
its divisor-one term with odd \(0<s<2^{K-70}\), yielding
\(2^{K-71}\) different ordinary addresses
\[
                    A_s=LN-24(Js)^2.
\]
All exceed \((121/128)LN>N\), using \(24J^2<7L\).
They are seven modulo 24. These facts only require the
displayed scale inequality for at least one term. They
also hold if this inequality can be justified without
assuming (1) as an identity at every input.

For a fixed formula of the stated kind with \(J\le512\)
throughout, agreement on just the **entire retained grid**
for one width already forces (1). Indeed any nonzero
difference has height at most 1,025, and the
[finite-band separation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarysection.md)
detects it in that width. This also applies to raw
dilations when every scale factors over the wheel.
The implication requires one formula over the whole grid.
It does not follow from agreement at one particular norm.

### Removing an arbitrarily strong small-factor screen up to the stated depth

Write \(z=2^{1000000},\ M=2^{K-71}\) in this paragraph.
Among the \(M\) odd trial indices, each prime \(5\le p\le z\)
excludes \(a_p\le2\) residue classes since \(J\) is dyadic.
Let \(w_p=a_p/p\). For any set of distinct such primes the
joint count equals \(M\prod w_p\) with absolute error at
most \(\prod a_p\) by CRT on the consecutive indices
\((s-1)/2\). The sum of weights satisfies
\[
 \lambda=\sum_p w_p
 \le 2\big(\log(1+\log z)+2\big)<32 .
\]
Indeed with \(\sigma=1+1/\log z\), the Euler product gives
\(\sum p^{-\sigma}\le\log\zeta(\sigma)\le\log(1+\log z)\).
For \(p\le z\), \(1/p-p^{-\sigma}\le(\log p)/(p\log z)\).
Finally \(\log(z!)\ge\sum_{p\le z}(z/p-1)\log p\) while
both \(\log(z!)\) and \(\sum_{p\le z}\log p\) are at most
\(z\log z\).

Use Bonferroni through intersection order 155 for a lower.
The product \(\prod(1-w_p)\) exceeds \(2^{-77}\), since
\(-\log(1-w_p)\le5w_p/3\). Its shortfall under the odd
truncation is at most the order-156 elementary symmetric
sum, bounded by
\[
           \lambda^{156}/156!\le(32e/156)^{156}<2^{-120}.
\]
This second use of Bonferroni is for independent events
with probabilities \(w_p\), to bound a polynomial only.
The actual integer count used CRT. The total of the
integer errors at orders zero through 155 is below
\((2z)^{156}=2^{156000156}\). Thus the number still
available is greater than
\[
              M(2^{-77}-2^{-120})-2^{156000156}.             \tag{2}
\]
No assumption about prime densities or independence
of primality tests enters this estimate.

### Collisions among every order and scale

Each other center has form \(C=L'N'/d^2\) with
\(d\mid(L',N')\). If \(C=LN\), then
\(Ld^2=L'N'/N<2^{132}L'<2D\). Reduction modulo
\(2D\), using the common odd norm class, forces
\(Ld^2=L'\) and then \(N=N'\). A colliding shift
requires \(Js=J's'\). Since both indices are positive
odd and both multipliers dyadic, \(J=J'\) and \(s=s'\).
Maximality at this \(J,N\) forces \(d=1,\ L'=L\).
This is the original term.

Otherwise
\[
                  (Js)^2-(J's')^2=(LN-C)/24 .
\]
A nonzero integral right-hand side permits at most
\(\tau(|LN-C|/24)\) pairs of positive roots, by their
sum and absolute difference with the sign fixed.
This counts **all** \(J'\) at the same center at once,
since a positive second root determines its dyadic part.
For any \(0<m<2^b,\ b<2^{29}-1\), primes below \(2^{16}\)
cost at most \(2^{29}\) per prime in the divisor product.
Larger primes cost at most \(2^{b/16}\) in total.
Consequently \(\tau(L')<2^{9000000}\) and the collision
bound per center is \(<2^{30000000}\), using respectively
\(b=111490500\) and \(b=2K+111490500\).

Charge every norm, every possible scale and every divisor.
The loss is below
\[
                   2^{24+111490500+9000000+30000000}
                   =2^{150490524}.
\]
Subtracting it from (2) proves the claim. A separate
researcher checked the CRT, sieve and collision bounds,
including the use of \(L'\) in the equal-center argument.

## Finite controls and time

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough.py) used 340 norm visits
including deliberate duplicates. It generated 225 extra
common-divisor terms. The 7,710 shifted-address visits
left 5,920 across the five separately pooled lists.
All individual and pooled bits agreed, with 4,919
distinct ordinary addresses evaluated by trial division
and divisor parity. All 153 equal-center comparisons
and 1,800 unequal-center comparisons agreed with the
factor-pair rule, including 18 unequal-center collisions.
All 80 miniature sieve lowers held, 12 strictly. The
production mass upper before rounding was 30.8979982
and the base-two log of the rounded tail bound was
\(-131.4623\).

The signed ternary replay tested 60,880 ordered triple
visits and 2,736 norm and mask combinations including
empty answers. All final and individual high terms
agreed with independent counts. Omitting the gate,
omitting the boundary and keeping only the two top terms
changed respectively 1,056, 976 and 1,219 answers. All six
large-\(J\) examples produced the stated obstruction.
The first run repeated one parent pattern at \(J=2\).
Replacing the last pattern by the complement of a single
parent makes all four distinct at each period. The counts
above use the revised run.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough.py
~~~

On Apple M4 and Python 3.14.6 the two runs used .53 and
.22 CPU seconds, .61 and .23 wall seconds. Peak RSS
37,847,040 bytes. All tests were local and single threaded.
The hypothetical sieve is granted for free in the proof.
The replay used only the small cutoffs in the protocol.
