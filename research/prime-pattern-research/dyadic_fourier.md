# Complete phase sums on the inverse graph

## Protocol · 2026-12-16

For the [binary step](dyadic.md) a character
\(\exp(2\pi i(ad+be)/H)\) at \(e=-d^{-1}\bmod H\)
contracts to a complete Kloosterman sum, with orientation
selected by a fixed residue class. Test the possibility
of expanding the actual low-carry weight in a small number
of such phases. Give the contractor free evaluation of
each complete sum. Compare the number required with
20,632,910 seconds at even \(10^{15}\) terms per second.

* Split \(H=WL,\ L=2^{\lfloor n/2\rfloor}\) or choose
  \(W^2\ge BH\), \(W\mid H\). On each row \(d=d_0+Wx\)
  solve for \(e\) as an affine function of \(x\bmod L\).
  Seek sparse support obstructions to an exact
  representation, including the actual TF27 mask,
  nonzero weights, unitary pairs, polynomial phases,
  and exact parity obtained by reducing a characteristic
  zero calculation modulo a prime above two.
* Use any of the 146,137 previously verified band pairs
  as a proposed singleton in a maximal row. Require a
  proof that no other retained pair occurs there. Also
  test a general statement for arbitrary deeper masks
  with at least one remaining pair. Distinguish pointwise
  approximation, squared error over the whole graph,
  uniform rounding and cancellation in one final scalar.
* For odd \(n=9,11,\ldots,17\), \(B=4,8,16\), compare
  all direct negative inverses to the affine formula at
  both splits. Test every nonempty row, both ordinary and
  unitary, with raw, trial-only and ordinary masks. Check
  the character count by exact arithmetic at an odd
  prime supporting \(L\)-th roots, and multiplicities at
  one by binary arithmetic. Compare full and half-period
  shifts, looking for counterexamples to disjointness.
  Repeat the band check at \(n=41,43,\ldots,61\) with
  \(B=16,32,64,128\) using algebraic row candidates and
  independent integer divisibility. Do not enumerate a
  large row. No target-scale sum or primality labels.

### Independent refinements before controls

At a band pair \(d_*=(Hk-1)/p,\ e_*=p\), also try
\((d_*+Wu,p+Wp^2u)\) with no wrap. Test unrestricted
additive frequencies on this progression. Allow an extra
arbitrary periodic function of the carry with common period
\(B(2^{28}+1)\) at the target, and period five in small
checks. Test Walsh characters using subsets of separated
zero bits of the high part of \(d_*\). For small band
examples use the actual bit width of \(p\) and check
all subsets when feasible. Count degenerate examples.

## One nonzero position forces a full Fourier row

Write \(r=166096403,\ L=2^r,\ W=2L,\ H=WL\).
For \(d=d_0+Wx,\ 1\le d_0<W,\ 0\le x<L\),
\[
 e=-d^{-1}\equiv-d_0^{-1}+W d_0^{-2}x\pmod H .
\]
Higher terms vanish since \(H\mid W^2\).
Every additive character of \(ad+be\bmod H\) is thus
a constant times one \(L\)-point character on this row.
The same is true of **any integer polynomial phase
modulo \(H\)** in the two coordinates by Taylor expansion,
including rational functions whose denominator is odd
throughout. Restricting \(d=1\bmod4\) is automatic in
the row. For linear phases the complete oriented sum is
half the sum over odd \(d\) with an additional character
projecting onto this class. In detail the projector on
odd \(d\) is \((1+i^{d-1})/2\), giving two complete
Kloosterman sums up to constant phases.

Choose any of the [146,137 measured band pairs](dyadic.md),
so \(B<p<2B,\ p=3\bmod4,\ d_*=(Hk-1)/p,\ e_*=p\),
\(k\) in the actual TF27 ordinary mask and \(p^2\nmid N_k\).
Write \(Lk=px_*+t,\ 0<t<p\). Then \(x_*>B\) and
\[
 d_0=(Wt-1)/p,\qquad d(x)=(W(t+px)-1)/p,\qquad
 e(x)=p+W y,\quad y=p(t+px)\bmod L .
\]
Multiplication verifies the inverse directly.
For \(0\le x\le B\), \(p(t+px)<2^{56}(1+B)<L\)
so there is no wrap and
\[
 h(x)=(d(x)e(x)+1)/H=2(t+px)^2 .
\]
Then \(Hh(x)\) is a square, excluded by the ordinary
mask. In fact \(h(x)\equiv2(Lk)^2=Hk^2\equiv k\bmod p\).
If \(h(x)\le B<p\), then \(h(x)=k\), contradicting
the ordinary status of \(k\). Thus even the raw indicator
vanishes here. For \(x>B\) any \(y\ge1\) gives \(h>B\).
The only \(y=0\) is at \(x=x_*\), where the pair is
unitary. The raw and masked functions with or without
the unitary condition are exact singletons on this row.

The transform of a singleton has every frequency
nonzero. Thus an exact expansion on the graph needs at
least **\(2^{166096403}\)** complete phases, even allowing
arbitrary complex coefficients and a different expansion
on each row. This obstruction applies to representing
the low-carry function before taking the sum. A scalar
identity could exploit cancellation without giving a
pointwise representation. The measured band supplies
known composites for testing this specific mask.

## A parity computation and arbitrary deeper masks

Suppose a combination of \(m\) phases in characteristic
zero is integral at a prime above two at every input and
reduces to the desired binary field weight. Individual
coefficients may have denominators. In a fixed row the
shift \(E\) acts on each phase by an \(L\)-th root of
unity \(\lambda\). Thus the polynomial
\(\prod(E-\lambda)\) annihilates the row. Its coefficients
are integral and reduction sends every \(\lambda\) to one.
Consequently \((E-1)^m\) must annihilate the target.
For a singleton the first \(L\) shifts form a basis,
giving the same bound \(m\ge L\). The argument requires
pointwise integrality and reduction. Extracting a bit
of only the final sum is a different problem.

There is also a bound independent of the known band.
Two points separated by \(L/2\) have their \(d\)'s and
their \(e\)'s each separated by \(H/2\), as the slope
is odd. If both products were below \(BH\), the higher
\(d\) forces the lower \(e<2B\), which puts the higher
\(e\) at the lower \(d<2B\). Those lower endpoints
would have product minus one modulo \(H/2\), impossible
since \((2B-1)^2+1<H/2\). Thus any nonzero row of any
deeper masked array is disjoint from its half-period
shift. In characteristic two \((E-1)^{L/2}=E^{L/2}-1\)
cannot annihilate it. The reduced expansion needs
strictly more than \(L/2\) terms whenever a pair remains.

For a complex bound choose instead \(L'=2^{166096390}\)
and \(W'=H/L'\), so \(W'^2=BH\). A clipped pair has
\(d<W'\) or \(e<W'\). Each situation occurs at most
once per row. On any row the squared norm of projection
onto \(m\) normalized characters is at most \(2m/L'\)
times that row's squared norm by Cauchy–Schwarz. Summing
over rows bounds the squared error from below by
\((1-2m/L')\|f\|_2^2\) for the actual weighted function
\(f\). In particular an exact expansion of any nonempty
deeper mask costs at least \(2^{166096389}\) terms.

### Weaker pointwise accuracy

Normalize the maximal singleton to one. A uniform error
\(\epsilon\) on its row costs \(m\ge L(1-L\epsilon^2)\)
by orthogonal projection. Even one omitted frequency
forces unnormalized absolute errors summing to at least
one on this row, by taking that Fourier coefficient.
Thus a rounding guarantee via total absolute error below
one half needs every frequency. A constant
pointwise error is weaker. At \(\epsilon=1/3\) normalize
the approximant to one at the spike, so the other
magnitudes are at most \(1/2\). Its \(j\)-th power has
at most \(\binom{m+j-1}j\) frequencies. Cauchy–Schwarz
and Parseval give
\[
 \binom{m+j-1}j\ge L/(1+(L-1)4^{-j}).
\]
Taking \(j=83048202\), the right side exceeds \(L/2\).
If \(m\le j-1\) the left side is at most \(2^{2j-2}=L/2\).
This gives only \(m\ge83048202\) at that accuracy.
It gives no global rounding guarantee.

## Other phase choices

At the same band pair take
\[
 d=d_*+Wu,\quad e=p+Wp^2u,\qquad
 0\le u<J=\lceil L/p^2\rceil .
\]
There is no wrap since \(x_*\le L-L/p\), and the carry
is \(k+Wpk u+2p^2u^2\). Even the raw clipped function
is a singleton. Any additive frequency with arbitrary
denominator or real angle restricts to a geometric
sequence with nonzero ratio. Fewer than \(J\) terms
would vanish at \(1,\ldots,J-1\) and hence also at
zero by the invertible Vandermonde matrix after merging
equal ratios. This costs more than \(2^{166096347}\)
terms. Even allowing a separate arbitrary factor
depending on the carry modulo the common
\(P=B(2^{28}+1)<2^{56}\), restrict to multiples of
\(P\) to obtain a bound above \(2^{166096291}\).

For Walsh characters, take one zero bit of \(x_*\)
in the first 28 bits of each disjoint 84-bit chunk.
Every 28 consecutive binary digits of \(k/p\) contain
a zero because a remainder ratio is at most \(1-1/p<
1-2^{-28}\). The \(r\)-bit expansion of \(x_*\) is
the first \(r\) digits of that fraction, padded on the
left. For \(u\) any subset of the chosen bits, adding
\(u\) to \(x_*\) is XOR. The shifted copies of
\(p^2<2^{56}\) in \(p^2u\) are disjoint and fit
within the row. Each Walsh character of both endpoints
restricts to one Walsh character of these
\(\lfloor r/84\rfloor=1977338\) bits. The singleton
therefore needs \(2^{1977338}\) Walsh terms over the
complex numbers.

More generally suppose a product of nonvanishing digit
factors restricts to \(b\prod_i r_i^{u_i}\) on this cube,
with at most \(a\ge2\) possible ratios at each coordinate
across the terms. Independently sample \(z_i\) uniformly
from the reciprocal ratios there. The functional taking
this term to \(b\prod_i(1-z_i r_i)\) maps the singleton
to its nonzero value. Each term survives with probability
at most \((1-1/a)^{1977338}\). The union bound therefore
requires at least \((a/(a-1))^{1977338}\) terms.
Zero factors could directly encode an indicator and fall
outside this argument.

## Controls and implications

Run [python3 -B dyadic_fourier.py](dyadic_fourier.py).
There were 261,888 direct inversion comparisons and
1,332 nonempty row checks. The support, Fourier count
over the field modulo 65,537 and binary shift rank passed
all uncertainty checks. Two half-period overlaps occurred
outside the size hypothesis. The first had \(n=9,\ B=16\),
\(W=32,\ d_0=17\), with support at 0 and 8. The
corresponding pairs \((17,271),(273,15)\) have carries
9 and 8. The band control tested 38 pairs, including
37 satisfying the sufficient no-wrap check, zero extra
retained positions, 186 progression probes and 70 cube
points. Ten of the small cubes had no free bit.
Independent review supplied the maximal row, approximation
and digit refinements.

Apple M4, Python 3.14.6, 0.42 seconds wall, 0.27 CPU
and 22,970,368 bytes peak RSS. No GPU or Colab runs.
Even \(10^{15}\) free contractions per second throughout
the masked allowance permits fewer than \(2^{75}\) terms.
These bounds retire the indicated explicit expansions.
An implicit sum of many phases or a formula using only
the final aggregate could still avoid the term count.
