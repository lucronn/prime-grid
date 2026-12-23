# Measuring displacement from the known endpoint

## Protocol before enumeration · December 21, 2026

The [equal-residue examples](gfn_circle_collision.md#results-on-the-exact-circle)
hide two ordinary points in the same class modulo a large wheel.
Try the pair of exact two-adic valuations of \(X-a,X+a\) instead
of fixed low bits. Take every positive even-odd solution to
\(a^2+b^2=X^2+1\), excluding the obvious endpoint. Toggle a bit
in the bin for the sorted pair. A nonempty parity histogram proves
compositeness. No gcd or factorization of the input is required
to define the feature.

* For \(N=q^2T\) with distinct primes, predict that it separates
  every case with \(q<2^{2h}\), \(h=\nu_2(X)\), and that the two
  nontrivial points have matching tags only in a precisely stated
  equal-valuation case. Test both matched controls. Compare the
  simpler parity histogram of \(\nu_2(a)\) on the same interior.
* For ordinary interior counts even and nonzero, test a sufficient
  criterion using the prime exponents at the minimum Gaussian
  valuation. Require no false rejection in the whole census
  \(X=2,4,\ldots,4096\) and exact agreement with literal enumeration
  of the predicted parity at that minimum. Verify the exceptional
  case by reconstructing Gaussian factors separately, and compare
  the two displacement formulas with and without the ordinate b.
  Count effects on surviving composites and compare the number
  of coordinates with direct divisibility through X. These are
  exhaustive small controls, with no prior factor screen.
* Seek a remaining false positive in the fourth-power family
  after direct screening through 32. Try \(q=41,73,89,97\),
  in this order, every even B from 34 to 200,000 in ascending
  order for each q with \(q^2\mid B^4+1\). Require a prime residual
  and equality of the two tags. Check reconstructed coordinates,
  gcds and the q-screen directly. No prevalence inference from
  this selected search. If a tag survives, charge a proof in any
  proposed search. No speed credit from a sieve that needs the
  circle solutions themselves.

## Extension before the first run

The prime-researcher proposed adding the corresponding displacement
of the cubic point, using \(4a^3-3Na\) and \(NX\).
For \(q^2T\) the two original tags can coincide, but the cubic
ones should always separate the tied points. Test on the
predeclared census, the two matched controls and the first
fourth-power exception. Require a tie on the original tag.

A stronger prediction covers \(q^nT\) for **every** positive
even n, with q and T distinct primes. Let \(L=\lfloor\log_2 n\rfloor\).
Try the separate parity histograms of the displacements of
every odd power below \(2^{L+1}\), including one. Seek a proof
by finding a unique class of n conjugation choices to high
dyadic precision, or two high classes with unequal multiplicities
of two in their offsets. Verify the 2-adic case split for every
even n through 128 and every residue through \(2^{L+1}-1\),
and over all real instances of this form in the census.
Test the first and cubic powers alone on the abstract patterns
for failures at higher n. This is a guaranteed rejection test
for the specified composites if the histograms are available.
No factorization is provided to the classifier.

## Controls after the first census

The census produced 85 ordinary, 46 abscissa, 15 linear
and zero joint linear/cubic misses. A formal lift accidentally
made a cubic displacement exactly zero. This cannot occur on
the actual \(q^nT\) points, since the orientation of the prime
T has multiplicity one before raising the point to an odd
power. Use lifts 3, 5, 7 and 9 times the modulus for finite
integer representatives. Also check maximum-only and sum-only
bins for the predicted separating power, as suggested by
independent review.

Challenge the perfect small-panel result with \(q^4T\).
For q in 41, 73, 89, 97, enumerate fourth roots of minus
one modulo q in ascending order and lift by the derivative
to the fourth power of q. For each root try B in that
progression with \(B=2\bmod4\), the first 512 nonnegative
cases, requiring the same screen through 32 and T a distinct
prime. Seek equality with the prime parity histogram at
both powers one and three, and rejection at power five.
Enumerate all four interior points via Gaussian multiplication,
checking both norms and gcds. Keep this engineered test
separate from the complete census.

## Mixed exponents before checking the larger formula

The prime-researcher extended the angular argument to
\(q^n T^\ell\), n even positive and \(\ell\) odd at least three.
Check a different proof using a short signed representative
of a multiple of each of the two directions. The proposed bound
takes K the first power of two above \(4n\ell\), with odd probe
powers below \(2K\). For all even n from 2 through 12, odd
\(\ell\) from 3 through 17 and every normalized direction modulo K,
require a nonzero interior parity polynomial, a projected width
strictly below K, and an odd power exposing an odd number of
high entries. Also test unequal initial valuations and the
reduction of the lower one on a finite two-dimensional rectangle.
Use even n through 10, odd \(\ell\) through 9, lower valuation
gap 1 through 5 and odd first normalized directions from 1 to 15.
Check the actual high-entry count over all conjugate pairs for
the chosen power, or odd retained count for the first power.

## What the signatures detect

For **every** even \(X>0\) and \(N=X^2+1\), use the positive
points \((a,b)\) of norm N with a even and b odd, dropping
\((X,1)\). For each odd probe power \(m=2c+1\), toggle one
bit per point in the bin
\[
 V_m(a)=\operatorname{sort}\left\{
       \nu_2(R_m(a)-N^cX),\ \nu_2(R_m(a)+N^cX)\right\},
 \qquad R_m(a)=\Re(a+bi)^m .
\]
Use \(\nu_2(0)=\infty\) if encountered. Each histogram is
separate. These are functions of a alone,
\(R_0=1,\ R_1=a,\ R_{k+1}=2aR_k-NR_{k-1}\).
No coprimality check or knowledge of the factors enters the bins.

Any nonzero bin certifies compositeness by the
[two-square formula](gfn_circle_line.md#one-circle-and-the-class-of-filters).
All primes have empty histograms. The following bounds suffice
to expose every composite with **exactly two distinct primes**.

* An odd interior count is already detected at power one.
* For \(q^n T\), \(n\ge2\) even, use the odd powers below
  \(2^{1+\lfloor\log_2 n\rfloor}\). In particular powers one
  and three suffice at \(q^2T\).
* For \(q^n T^\ell\), n even positive and \(\ell\ge3\) odd,
  use the odd powers below \(2K\), where K is the first power
  of two above \(4n\ell\). Two odd exponents always give an
  odd interior count. Two even ones would make N square.

These are simultaneous power sets. The proof may select the
successful member using factors. The computation can take
the whole set using an upper bound on the exponents. This
distinction matters for cost.

## Angular arithmetic

All primes dividing N split in the Gaussian integers. Write
\(\alpha=1-iX\) as a product of powers of Gaussian primes
\(\pi_i\) with odd real and even imaginary part, up to sign.
The conjugate of a prime in this product cannot occur since
\(\gcd(1,X)=1\). For
\(D=\prod_i\pi_i^{j_i}\), \(0\le j_i\le e_i\), the choice
\(\beta=\alpha\bar D/D\) gives one point after making the even
coordinate positive and first. Complementary choices conjugate
the result, so count one per pair. Remove \(D=1\) and its
complement. No two other choices give the same point except
by this pairing, by unique factorization.

For Gaussian numbers of odd real and even imaginary parts put
\(u(z)=1+\nu_2(\Im z)\). Real odd factors and conjugation
preserve u. From the imaginary part of a product,
\[
 u(zw)\ge\min(u(z),u(w))
\]
with equality at unequal depths. Squaring increases u by
one, and an odd positive power preserves it by the binomial
expansion. Thus \(u(z^j)=u(z)+\nu_2(j)\) for positive j.
In angular expressions below subtraction means multiplication
by the conjugate, ignoring real odd factors. It never requires
a discrete logarithm.

For \(U=x+iy\) and \(V=r+is\) of the same odd norm with x
and r odd, the valuations of \(y\pm s\) and \(yr\pm xs\)
agree as unordered pairs. The two products differ by the
odd norm. The minimum valuation of either pair is the lesser
of the valuations of y and s when unequal, and one more than
the common valuation when equal and finite. Apply this to
\(\beta^m\) and \(N^c\alpha\). Taking absolute coordinates
only changes signs. Expanding \(\beta^m\bar\alpha\) and
\(\beta^m\alpha\) gives squares up to odd real factors,
so
\[
 V_m(a)=
 \{u(\alpha^c\bar D^m),\
   u(\alpha^{c+1}\bar D^m)\}.
\]
For example at power one this is
\(\{u(D),u(\alpha/D)\}\), also the valuations of
\(a\pm Xb\). At power three the real polynomial is
\(4a^3-3Na\). The verification used both coordinate formulas.

### A minimum test on any number of factors

Let \(h=\nu_2(X)\). If the ordinary interior count is even,
then \(\tau(N)/2\) is odd. Exactly one exponent is odd,
congruent to one modulo four. Let \(m_0=\min_i u(\pi_i)\)
and I be the attaining indices. When \(m_0\le h\) that odd
exponent cannot be in I, since it would force
\(u(\alpha)=m_0<h+1\). Modulo \(2^{m_0+1}\) the even
coordinate changes by \(2^{m_0}\) iff
\(\sum_{i\in I}j_i\) is odd. Indeed each conjugation in I
changes its imaginary part by exactly that valuation, and
the other factors have odd real parts.

The number of choices with this change before pairing is
\((\prod_{i\in I}(e_i+1)-1)\prod_{i\notin I}(e_i+1)/2\),
by summing alternating signs on each even-exponent interval.
After pairing, its parity is \(\sum_{i\in I} e_i/2\bmod2\).
Thus this parity gives the observed interior bin at valuation
\(m_0\) of a, including the case \(m_0=h\) where the endpoint
has been removed and the total interior count is even.
In particular at \(q^2T\), if \(q<2^{2h}\) the imaginary
component above q is smaller than \(2^h\) and its u is at most
h. The minimum test catches the composite. On the shift-four
inventory \(h\ge16777216\), covering all such repeated primes
below \(2^{33554432}\).

## The two-prime proof with one exponent equal to one

First take \(\alpha=\pi^n\rho\) up to sign, with \(\pi,\rho\)
above distinct q and T. Keep the orientation of \(\rho\)
fixed, so the interior choices are \(D=\pi^j,\ 1\le j\le n\).
Write \(u=u(\pi), L=\lfloor\log_2 n\rfloor,\ K=2^{L+1}\).
If \(u(\rho)<u\), power one gives pairs
\(\{u+\nu_2(j),u(\rho)\}\), and \(j=K/2\) is unique at
its maximum depth.

Otherwise there is a unique \(0\le r<K\) such that
\(u(\alpha\bar\pi^r)\ge u+L+1\). Starting at modulus one,
each lift from \(2^k\) to \(2^{k+1}\) has exactly one good
choice because \(\pi^{2^k}\) has depth \(u+k\). In particular
for integers \(s\ge0,t\ge0\),
\[
 u(\alpha^s\bar\pi^t)\ge u+L+1
 \quad\Longleftrightarrow\quad sr=t\bmod K.
\]
Outside this congruence the depth is \(u+\nu_2(sr-t)\).
This follows by inserting \(\pi^{sr}\) and using the
unequal-depth product rule.

* At \(r=0\) power one gives two copies of \(u+\nu_2(j)\)
  per pair. The maximum is unique at \(K/2\).
* At \(1\le r\le n\) power one gives exactly one point
  with an entry of depth at least \(u+L+1\), at j equal to r.
* At \(n<r<K\) write \(r=m2^v\) with m odd. Then \(m\ge3\).
  For \(c=(m-1)/2\) the only points with a deep entry at
  power m are \(j=c2^v\) and \(j=(c+1)2^v\), solving
  \(mj=cr,(c+1)r\bmod K\) respectively. Both lie between
  1 and \(K/2\le n\), since \(r+2^v\le K\). Their deep
  entries are \(u(\alpha\bar\pi^r)+\nu_2(c)\) and
  \(u(\alpha\bar\pi^r)+\nu_2(c+1)\). These differ and
  are finite because \(\alpha\bar\pi^r\) has one factor
  \(\rho\) without its conjugate. The two points therefore
  land in different bins.

Even the maximum entry per pair suffices here. At \(n=2\)
the original two pairs are
\(\{u,u(\pi\rho)\}\) and \(\{u+1,u(\rho)\}\).
They agree precisely when \(u=u(\rho)=h+1\) and
\(u(\pi\rho)=u+1\). The cubic test, originally suggested
by the prime-researcher for this tie, always separates them.
The lift extends the same reasoning to arbitrary even n.

## Both prime exponents larger than one

Let \(\alpha=\pi^n\rho^\ell\), n even and \(\ell\ge3\) odd.
The prime-researcher suggested reducing a lower first depth
and testing the parity of the remaining rectangular array.
The following proof uses a signed representative of a short
multiple of the normalized direction.

If \(u(\pi)<u(\rho)\), take
\(s=\min(\nu_2(n),u(\rho)-u(\pi))\).
Keep entries of depth at least \(u(\pi)+s\). In a pair
at power one both qualify exactly when the exponent i of
\(\pi\) in D is a multiple of \(2^s\). The same restriction
is necessary for even one such entry at every odd power,
since \(u(\alpha)\ge u(\pi)+s\). Put \(n'=n/2^s\).
When \(n'\) is odd the retained interior count is
\((n'+1)(\ell+1)/2-1\), odd, so one of these bins is nonzero.
Otherwise replace \(\pi\) by \(\pi^{2^s}\) and n by \(n'\).
This makes the first depth at least the second. All
subsequent high entries exclude discarded choices automatically.

With these reduced parameters, take K the first power of two
strictly above \(4n\ell\), which never exceeds the original K.
Use the same lift with \(\rho\) as reference. At depth
\(u(\rho)+\log_2 K\), represent \(\pi\) by direction y modulo K,
\(\alpha\) by \(A=ny+\ell\), odd, and
\(D=\pi^i\rho^k\) by \(t=iy+k\). Before complementary pairing
the interior parity polynomial in
\(\mathbb F_2[z]/(z^K-1)\) is
\[
 P(z)=\left(\sum_{i=0}^n z^{iy}\right)
      \left(\sum_{k=0}^{\ell}z^k\right)+1+z^A.
\]

It cannot vanish. Among \(0,y,\ldots,2ny\bmod K\)
a pair repeats or two adjacent points around the circle have
gap at most \(K/(2n)\). Thus for some \(1\le b\le2n\)
there is \(a=by\bmod K\) with \(|a|\le K/(2n)\).
Substitute \(z^b\) for z. All exponents fit in an integer
interval of width \(n|a|+\ell b<K\), so a vanishing cyclic
sum would give the literal Laurent identity
\[
 (1+z^a+\cdots+z^{na})(1+z^b+\cdots+z^{\ell b})
       =1+z^{na+\ell b}.
\]
If a is negative, the extremes of the product are absent
on the right. At zero the first factor reduces to one and
the second has interior terms. For positive a unequal to b
the least positive exponent occurs once on the left and
never on the right. At \(a=b\), exponent \(2b\) occurs
three times on the left and never on the right.

Choose any occupied t of P, and take the odd integer
\(1\le m<2K\) satisfying \(m=A/(A-2t)\bmod 2K\).
Then \(cA=mt\bmod K\) with \(c=(m-1)/2\). An entry of
the first kind reaches the high threshold exactly at t.
Its complementary choice accounts for the other entry.
Since A is odd both entries cannot be high together.
The number of points with a high entry is therefore odd.
This proves detection, even if all the larger depths are
pooled together for that threshold.

## Experiments and limits

The [census and formal controls](gfn_circle_depth.py)
enumerated every even X through 4,096. All 392 prime labels
had an empty interior. Among 1,656 composites the ordinary
parity missed **85**, the abscissa valuation missed **46**,
the first displacement histogram missed **15**, and adding
the cubic missed **zero**. All 39 minimum-depth predictions
agreed, with 37 guaranteed rejections. Among 76 inputs of
the form \(q^2T\), the first histogram tied on 14, exactly
as predicted. All 34 below the small-q bound were detected.
There were three \(q^4T\) and one \(q^6T\) cases. Independent
enumeration through 8,192 found 140 cases of \(q^2T\),
26 first-power ties, all resolved by the cubic, and 68
small-q cases. Both matched-height controls had first tags
(9,16) and (9,17). The simpler valuation of a is eight
at both of their extra points.

The first screened fourth-power tie was
\(834^4+1=41^2\cdot287803777\). Both points have tag
(3,4), and their cubic tags are (3,6) and (3,7).
The 22,864 formal lifts all passed the predicted power test,
including maximum-only and sum-only checks. Of these, 644
escaped both powers one and three. The first occurred at
\(n=4,\ r=5\). The subsequent engineered example is
\[
 32163478^4+1=41^4\cdot378718563637898137233137.
\]
Its four interior points give the following entries, ordered
by the number of conjugations over 41.

| m | First | Second | Third | Fourth |
| ---: | --- | --- | --- | --- |
| 1 | (3,5) | (3,4) | (3,4) | (3,5) |
| 3 | (3,4) | (3,5) | (3,5) | (3,4) |
| 5 | (3,4) | (3,7) | (3,6) | (3,4) |

This falsifies the two-power extrapolation. Power five
gives two occupied bins. The [mixed check](gfn_circle_mixed.py)
passed 19,936 normalized directions and 800 unequal-depth
rectangles, including 704 first-power reductions. The
prime-researcher separately checked 6,032 normalized cases at
a smaller modulus. Only the stated larger bound is needed here.

Direct enumeration used **2,096,128** interior even coordinates
versus **462,508** early-exit odd trial divisions on the same
small numbers. For the 44-bit physical inventory the literal
interior has at least \(2^{166096402}-1\) coordinates per input.
Even one pass over those coordinates is infeasible.
The exponent cap \(E=7572564\) would permit a universal range
\(m<4E^2\) for the two-prime proof since \(4n\ell\le E^2\).
Checking a handful of powers has no guarantee for arbitrary
composites. Even checking that entire range only has the
proved scope above. The count needs a faster scalar evaluation,
and accepting a row still requires deterministic proof and
independent replay. No modeled saving is assigned against the
[annual threshold](gfn_tag_prefix.md#annual-charges).

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_circle_depth.py
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_circle_mixed.py
~~~

The first partial run, full run and mixed controls used .26,
1.48 and .06 M4 CPU seconds, .31, 1.61 and .07 wall,
peak 28,311,552 bytes. Independent cubic and mixed checks
used .13 and .03 CPU seconds, .16 and .04 wall, peak
27,197,440 bytes. No GPU, cloud or target primality tests.
