# Exact prime markers on the progression two below a square

## Protocol · 2026-12-19

Use \(N=L^2-2,\ L=3\bmod6\), with
\(L=1+b2^{d-1}\), \(b\) odd for the price comparison.
Compare positive Eisenstein coordinates \(x^2+3y^2=N\),
the coordinates of norm \(a^2+6b_1^2\), the zero-carry
basis, actual centered pairs, and the unary theta sum.
Keep imprimitive points in this comparison. Then
select only coprime coordinates in the first two forms.
Test whether the resulting parity is primality itself
throughout the proposed high-valuation range. Include
composites with common coordinate factors, and prove
the rule before using it to exclude anything.

* Use every \(L=3\bmod6\) through 771, all signed
  centered roots for those labels and the first 128
  coefficients of the [unary sum](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearflow.md).
  Compare the two norm sets after the
  [change of basis](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribboncarry.md).
  Check the imaginary and real signs, common content,
  all admissible carries, shared small primes, and
  the constant list of divisors for every accepted
  mixed product. Compare to the earlier gcd inverse
  and search for errors from keeping just carry zero,
  forgetting the sign quotient or omitting the gcd.
  For the primitive rule use the exact inequality
  \(N<(2^d-1)^3\) where it holds. Also include
  the separate norm \(7^3\) as a prime-power control.
  Use trial division or bounded deterministic primality.
* Test the short proof, replay, wrong sign and direct
  trace for small \(W=2,\ldots,6,\ d=2W+4,\ldots,2W+6\),
  holding back the last two widths for a separate
  comparison. Use all valid odd \(b<2^W\). Require a
  proof if and only if prime, before and after the
  same trial screen through 31. Test actual two-root
  progressions at small primes. Compute sizes, sieve
  prices, proof prices and conditional success for
  the two schedules in the [supply calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md).
  Check the 26-bit and 22-bit tag fields, all supports
  of size zero through two on a seven-element subset
  including both boundaries, and a larger-support
  failure control. Use geometric tags in exponent order,
  with the existing field generator search if needed.
* Reject a purported annual discovery time unless the
  full weighted sum has a reproducible price including
  the cost of finding the first direction. No training
  or predictive holdout is involved. This is an exact
  arithmetic experiment and a conditional capacity
  estimate. Use one low-priority M4 core on small inputs.

## Extra positive carry control

The first comparison had no positive carry one.
Test an independently constructed point with
\(w_0=97+8\xi,\ v_0=303+25\xi\). Here \(25/8\)
was chosen to make \(h\) just short of \(-2L\).
Use \(w=-w_0-v_0,\ v=w_0\) and verify the exact
inverse. This is a targeted attainability check,
separate from the first census.

## Results

Run from the repository root with Python 3.14.6.

~~~sh
python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnear.py
python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcheck.py
~~~

The [three norm counts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnear.py) agree on all
129 labels. There were 44 primes and 132 positive
representations, of which eight had a common factor.
The unary comparison included index 128 as well as
the first 128 coefficients. The real sign in the
[zero-carry change of basis](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribboncarry.md)
is fixed by \(x=-1\bmod3\). With \(m=L-x,\ h_0=3y\)
the earlier planar generator reconstructs the basis
from \(c+h_0d=0\bmod m\). Both mixed products, the
two norms and the gcd agree in every case. The
[content argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearplane.md) runs in both
directions even for imprimitive points. Omitting the
gcd changed six bits. Counting both signs changed 50
ordinary bits. Keeping the smaller factor through
seven changed 46.

For \(D=2^{\nu_2(N+1)}\), the test
\(N<(D-1)^3\) held on 20 labels, seven prime.
All 20 primitive parities agreed with primality.
The proof in the [price calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearprice.md)
uses only this inequality, odd prime-power exponents
and the splitting conditions. At \(7^3\) the primitive
bit is one despite compositeness. This is a control on
extending the conclusion to arbitrary norms.

The original centered comparison found 2,572 signed
mixed roots, 4,948 candidate allocations and 132
accepted sources. Each accepted triple had just one
source, including all seven with shared divisor seven.
The distribution by carry was

| Carry | −5 | −3 | −2 | −1 | 0 | 1 | 2 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Accepted | 8 | 90 | 11 | 15 | 6 | 0 | 2 |

Retaining only the original centered roots of carry
zero would lose 126 points. Changing the basis is
essential. The additional prescribed basis gave
\(L=20823,\ (x,y)=(11030,10197)\),
\((a_+,b_+)=(19189,3301)\) and
\[
         (h,U,V)=(-40384,-840916030,-21227).
\]
Here \(U-Lh=2\), and the original inverse recovered
the source. Thus all seven signed carries occur on
the infinite family \(L=3\bmod6\). Occurrence inside
the prize interval is a separate question.

The [independent arithmetic](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcheck.py) checked
both trace ladders against direct exponentiation
of \(2+\sqrt3\) and the earlier single trace.
The first three widths gave two primes in 15 labels
and the last two gave 11 in 49. The matched screen
through 31 retained 9 and 29 labels, including all
13 primes. Using the wrong sign lost those 13. The
159 modulus/start pairs had exactly the predicted
150 roots. Both field generators were 2. In each
field all 29 supports of size at most two were
recovered, and the chosen triple yielded no answer.

A first bound with the rounded upper sieve density
.0666197 failed the strict lower rate check. Keeping
the finite product numerator and both explicit
tail errors gives .06661961399097156 as the upper
estimate and \(2.41197158694548\cdot10^{-7}\) for the
corresponding lower modeled rate. The corrected run
reproduced the price and trial counts, including both
reader deadlines. None of these small tests measures
predictive enrichment, production throughput or the
density assumption.

## A limitation even with the gcd built in

The [ordinary sequence](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearflow.md) has a
real-unit argument for nonautomaticity. For the
primitive parity there is a different short argument.
On any infinite progression \(L=L_0+Bn=3\bmod6\)
with \(L_0,B>0\), every accepted index has
\(L^2-2=q^e\) for one odd prime \(q\). This holds
even if further requirements restrict the support.

Any binary regular language contained in this support,
using canonical numerals, is finite. Otherwise choose
a sufficiently long accepted word \(uvw\) with a
nonempty loop \(v\), leaving the leading one in \(u\).
All \(uv^jw\) with \(j\ge1\) are accepted. On residues
modulo \(q^{e+1}\) appending \(v\) is an invertible
affine map with slope \(2^{|v|}\), hence has finite
order. Repeating by multiples of that order preserves
the original index modulo \(q^{e+1}\). The new values
of \(L^2-2\) have exact \(q\)-valuation \(e\) but
strictly exceed \(q^e\), a contradiction.

Consequently if the primitive parity has infinite
support, its series is transcendental over
\(\mathbb F_2(t)\) by Christol's theorem. This argument
does not prove infinitude, exclude a finite sampler,
or constrain the time to compute an isolated coefficient.
