# Finite checks for triangular sections and scaled shifts

## Protocol · 2026-12-19

Test the [twisted word](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarytwist.md)
and its [section transport](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarytransport.md).
Compute binary ranks in six disjoint blocks of 128 first-row
tags, beginning at root one. Require rank 56 in each block.
Use constant tags for a negative control. Compute consecutive
tags by two multiplicative differences, checking both ends
of each block by direct powering. For odd strides 1, 9 and 25,
compare all the children of depths zero through seven with
direct triangular series through root index 256. Include both
signs of the child summation, leading constants, monomial
shifts and a negative control dropping the negative branch.
Check twist return at depth 56.

Test the proposed [short rational draw](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryshape.md)
using denominators that are squares of products of primes
five modulo six, including a repeated prime. On all inputs
seven modulo 24 below 4096 compare half-divisor parity under
scaling. Include a bad prime seven for the counterexample.
For the old square shift obtain the exact endpoint of the
second arithmetic section, test its range at miniature
parameters, and check the projected second-section input
volume before attempting any listing. These checks test
identities, not production coefficients or learned scores.

## Endpoint and size of the second section

In the previous [pure square sampler](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryaverage.md)
write \(V=6DF^2,\ w_0=3R/2^{27},\ A_{\rm ref}=27X/128\).
The binary tape at center \(A\) is
\[
             C_t=O(A-Vw^2(8t+1)),\qquad
               0\le t\le \left\lfloor\frac{A-Vw^2}{8Vw^2}\right\rfloor .
\]
Its desired terms occur at \(t=k(k+1)/2,\ 0\le k<2^{22}\).
The endpoint agrees with \(\lfloor H_j/w^2\rfloor\)
of the previous section since the discarded remainder
is below \(8V\). Indeed the positive labels are seven
modulo 24, so equality to zero is impossible.

Use \(0<w-w_0<R/2^{250}\),
\(0\le A-A_{\rm ref}<LG\le6X/2^{44}\) and
\(A_{\rm ref}/(8Vw_0^2)=2^{43}\). The unfloored
endpoint lies between
\[
 \frac{2^{43}}{(1+2^{-223}/3)^2}-\frac18,\qquad
 2^{43}\left(1+\frac{6\cdot128}{27\cdot2^{44}}\right)-\frac18 .
\]
Its floor is between \(2^{43}-1\) and \(2^{43}+14\),
so each tape has \(2^{43}\) to \(2^{43}+15\) bits.
The two packed inputs cost two TiB plus at most four
bytes if stored in full. At the lower reader allowance
each scalar would have under .89 microseconds on average.
Only one position in about \(2^{21}\) is wanted. This
section shortens the index range but supplies no method
for generating the ordinary bits. The affine row instead
makes every retained address part of the answer.

## Checks and consequences

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarydissect.py) gave six ranks of 56
and a constant-tag rank of one. All 765 child comparisons
agreed over 6,168 terms. Omitting negative representatives
loses 3,072 terms. All 684 inert-square checks agreed,
including repeated prime five. Scaling by seven squared
changed eight bits. All 90 miniature second sections
matched their positive odd-root queries. The two
production endpoint floors above were checked by exact
rational operations on small powers.

The [finite transport proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarytransport.md)
therefore rules out closing the one-word calculation by
any universal nontrivial affine Frobenius relation.
It also proves a mean of over 1,950,000 actual singleton
columns across the specified common-translation fibers.
The [separate middle-cut argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycuts.md)
concerns the exact answer on every input and uses
exceptional common divisors. Excluding its witnesses
costs less than \(2^{-125}\) of the two-row draws.
Neither result prices an algorithm allowed a small error.

Run the linked file with Python 3.14.6, option -B,
one low-priority Apple M4 core. The run took .64 CPU
seconds, .70 elapsed, 37,060,608 bytes peak RSS.
There were no target label computations, accelerators,
training or cloud jobs.
