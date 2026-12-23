# Can a different multiplier make the two-square bit follow by symmetry?

The [candidate bit](proth_diffusion_filter.md) counts positive odd-first
integer points of \(C_n:x^2+y^2=n\) modulo two. A possible way around
the [strict divisor sum](proth_diffusion_unfold.md) is to transport
points across multipliers before expanding the coefficient.

* No rational formula on a product of other affine candidate circles
  maps into an affine target circle as an identity in the label.
  For a formula of label degree \(e\) and point degree \(d\), at
  most \(2e+d+1\) labels can give whole-circle identities.
* At a single label, a rational map from other, coprime circles
  already encodes a factor or an integral two-square point of
  the target. For polynomial maps, denominators below the square
  root of any input preclude all cross-label dependence between
  eligible candidates.
* A quadratic family does have a known point at all 6,689 raw
  labels. Replaying the sieve and algebraic exclusions left
  **440** unresolved, together giving at most **0.008052%**
  chance of any prime under the [stated marginal model](proth_diffusion_filter.md).
  A known point alone leaves its count parity open.

These results concern maps satisfying the norm equation on whole
circles. Identities on the discrete marked points alone, or on the
generating functions for their parities, remain open.
[Replay](proth_diffusion_fareybypass.py)

## The obstruction at the linear root

Write \(W=2^{332192807}\), \(T=2^{26}\) and \(N(t)=1+W(2+3t)\).
Let \(M(t)\) be any nonconstant affine target over the rationals.
Take any number of source circles with norms \(n_i(t)\) that are
affine or nonzero constant and do not vanish at the root \(t_0\)
of \(M\). Consider rational formulas \(U=A/D,V=B/D\) with rational
polynomial numerators and common denominator in \(t,x_i,y_i\).

Reduce polynomials by replacing \(y_i^2\) by \(n_i(t)-x_i^2\).
The quotient is free over \(\mathbb Q(i)[t,x_1,\ldots,x_s]\)
with the squarefree monomials in the \(y_i\) as basis. Here \(i\)
in the coefficient field denotes the imaginary unit. At \(t=t_0\)
the resulting ring is a domain. In fact \(z_j=x_j+i y_j\) and
\(x_j-i y_j=n_j(t_0)/z_j\) identify it with a Laurent polynomial
ring. Consequently the order of divisibility of a nonzero reduced
polynomial by \(t-t_0\) is additive under products, since the two
leading coefficients multiply to a nonzero element.

Conjugation fixes \(t,x_j,y_j\). The two factors on the left of
\[
               (A+iB)(A-iB)=M(t)D^2
\]
therefore have equal orders. The right side has odd order for
any nonzero denominator on the product. This contradiction excludes
a global identity.

For finite parameters, suppose \(A,B,D\) have degree at most \(e\)
in \(t\) and total degree at most \(d\) in the point coordinates.
In the difference of the two sides, reduction introduces at most
\(d\) additional powers of \(t\). At least one coefficient in the
reduced basis is a nonzero polynomial of degree at most \(2e+d+1\).
Every specialization giving an identity on the full product must
be one of its roots. The bound can be attained. On the small
progression \(17+24t\), the point
\[
                   \left(1,\frac{40+28t}{10+t}\right)
\]
has norm \(17+24t\) exactly at \(t=0,2,10\), with
\(e=1,d=0\). Clearing denominators gives
\(-24t(t-2)(t-10)\). The three norms 17, 65 and 257 have
respectively one, two and one positive odd-first points.

For the archive take \(M=N(t)\) and any other affine labels
\(a t+b\) with integer coefficients taking valid label values
at two or more distinct integer parameters. Then \(|a|\le T-1\).
For \(N(at+b)\) to vanish at the root of \(N(t)\) would require
\[
                 1+W(2+3b)=a(1+2W).
\]
Reducing modulo \(W\) forces \(a=1\), then \(b=0\). This includes
shifts and reflections other than the identity. Similarly, taking
\(W\) as the parameter, distinct multipliers give distinct linear
roots. The same proof applies at different exponents in that model.

A single formula covering all 4,798,585 eligible targets would
require \(2e+d\ge4,798,584\). Even an exact evaluator for a
fixed set of labels needs at least 2,732,241 of them for a 50%
chance by a union bound at marginal probability \(183\cdot10^{-9}\).
Under independence the requirement rises to 3,787,690 at that
rate. For several formulas the sizes of their exceptional sets
can be added to bound coverage. Degree alone gives no runtime
lower bound for evaluating a formula.

## Recovering a point or factor at a fixed label

Use odd nonsquare target \(m\) and positive source norms
\(n_1,\ldots,n_s\) each coprime to \(m\). The
[eligible archive](proth_diffusion_cm.md) has these properties at
every distinct pair. Each \(N(t)\) is two modulo three, and a
shared prime divides \(3(t-t')\), smaller in absolute value than
the complete trial cutoff 17,183,108,573. For a smaller auxiliary
source, a common divisor greater than one already factors the target.

Let \(F=U+iV\) and let the involution \(\sigma\) conjugate
coefficients and send each \(z_j\) to \(n_j/z_j\).
Then \(F\sigma(F)=m\). In one variable \(z=z_j\), norm \(n=n_j\),
write \(F=z^\ell P(z)/Q(z)\) in reduced form over the field
of the remaining variables, with nonzero constant coefficients.
Let a bar mean the involution on this coefficient field.
Comparing orders at zero forces \(\deg P=\deg Q=r\).
For \(P^\#=z^r\bar P(n/z)\), and similarly for \(Q\), one has
\(n^\ell P P^\#=m Q Q^\#\). Coprimality gives \(Q\mid P^\#\).
Thus
\[
 F=c z^\ell P/P^\#,\qquad
 c=\frac{\overline{P(0)}}{\operatorname{lead}(Q)},\qquad
 c\bar c=m n^{r-\ell}.
\]
This eliminates one variable. Repeating gives a nonzero
\(c\in\mathbb Q(i)\) with
\(c\bar c=m\prod_j n_j^{b_j}\) for some integers \(b_j\).

Write \(c\) as a rational scalar times \(u+i v\) with coprime
integers \(u,v\). Every prime with odd valuation in \(m\) still
has odd valuation in \(u^2+v^2\). Thus
\(\gcd(m,u^2+v^2)>1\). A proper divisor settles compositeness.
If the gcd is \(m\), the Gaussian gcd of \(m\) and \(u+i v\)
has norm \(m\). Indeed no inert odd prime can divide the primitive
norm, and at each split prime all its valuation lies on one of
the two conjugate factors. The target is odd and nonsquare, so
the gcd gives a positive odd-first point after taking absolute
values and exchanging coordinates if needed.

For one source the degree as a rational function in \(z\) is
\(r+|\ell|\), of parity \(r-\ell\bmod2\). Thus odd degree
also exposes the odd nonsquare source when the two norms are
coprime. For a self map of even degree the resulting scalar norm
has odd exponent \(1+r-\ell\) on the common norm, so the same
recovery applies. This argument uses coefficients of reduced
rational functions, whose expansion may itself be expensive.

## Polynomial maps across multiple candidates

Over \(\mathbb Q(i)\) the coordinate ring of the product at
fixed positive norms is a Laurent polynomial ring in the \(z_j\).
If \(U,V\) are polynomials and \(F\sigma(F)=m\), both factors are
units. The only units are monomials times scalars, as the spread
of the powers of each variable is additive under multiplication.
Replacing negative powers with conjugates gives
\[
 F=c\prod_j w_j^{d_j},\quad w_j\in\{z_j,\bar z_j\},\quad d_j\ge0,
 \qquad c\bar c\prod_j n_j^{d_j}=m .
\]
If the common rational coefficient denominator is \(D\), then
\(c\) has odd denominator dividing \(D\). To see this, choose
\(w_j\) as the Laurent coordinate in each circle before expanding
the input polynomials. Only powers of two enter from expressing
the real and imaginary coordinates.

For pairwise coprime odd source norms, all coprime to \(m\),
this forces \(\prod_j n_j^{d_j}\mid D^2\).
If the output is one of the source circles, cancel its one
power first when present. A denominator below every
\(\sqrt{n_j}\) forces independence of every other circle and
at most first power on the output's own circle. A nonconstant
self map then acts by a unit rotation or reflection. Indeed
at any integral input with integral output the reduced denominator
of \(c\) divides the circle norm. In the archive, a denominator
merely below the square root might still share a factor. Such
a nonunit denominator gives that proper factor by gcd. If the
denominator is coprime to the norm, the rotation is a Gaussian
unit, trivial after folding signs and order.

For a cross-label integral map at an actual point write
\(w_j=g_j W_j\), \(g_j\) the coordinate gcd. Then
\[
        c=(U+iV)\frac{\prod_j\overline{W_j}^{d_j}}
                           {\prod_j(n_j/g_j)^{d_j}} .
\]
This is already reduced in its rational denominator. At any prime
of \(n_j\), all factors in the numerator other than the \(j\)-th
are units modulo the prime. The primitive Gaussian integer \(W_j\)
and its powers are nonzero modulo that prime, since the Gaussian
ring modulo an odd prime is a field or a product of two fields.
In particular a single primitive input of norm \(n\) requires
denominator exactly \(n^d\) for the scalar at degree \(d>0\).

## A quadratic family and replay

For \(h=2s^2\) the target \(1+h2^{332192807}\) has the explicit
point \((1,s2^{166096404})\). There are 6,689 such labels in
the archive since \(3\nmid s\) and \(2s^2\le3T-1\).
The replay used the [trial records](proth_eta_band34.md),
removed the [two algebraic cases](proth_eta_products.md) and
checked that all 440 unresolved special cases are in this family.
The [later archive](proth_diffusion_cm.md) retains the same
440 cases. Even if each had marginal prime probability
\(183\cdot10^{-9}\), their sum is only \(0.00008052\).

For the first 24 labels at each exponent 3, 5 and 7 the replay
enumerated the integral points directly. It tested 16,820 rational
maps including self maps, and independently checked the extracted
23,290 points and 920 factor witnesses. Direct denominator reduction
agreed for 11,252 primitive and 1,416 imprimitive two-input cases.
The one-thread low-priority replay used 0.729 internal CPU seconds,
2.84 elapsed seconds and 66,060,288 bytes peak resident memory.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareybypass.py
~~~
