# An unmatched representation in the primitive odd sum

## Protocol · 2026-12-19

On the [automatically sieved sum](quadratic_line_radius_strip_odd_sieve.md)
take \(B=p+3v^2<2p,\ A=p^4B,\ p=13\bmod24,\ A=8\bmod16\).
Use the Eisenstein marker and ask whether an involution
singles out one primitive representation. Test separately
whether its own label is necessarily marked. Seek a whole
composite slice whose parity also vanishes.

* With \(p=37,v=1\) enumerate all positive representations
  on the entire sum. Check the involution, every crossing of
  the \(p\)-boundary, the predicted exceptional fiber and
  the zero slice, including the actual marker at the image.
* At odd heights 19 through 27 use \(X=3^{3a-1}\), wheel
  \(P=35\), \(v=49\) and every prime
  \(.96 X^{1/5}<p<.98 X^{1/5}\) with \(p=1\bmod9P\)
  and \(p=5\bmod16\). Keep the original size interval on
  the image and test membership in the square-step class.
  Reject automatic odd parity on one in-range witness
  with two coprime nonsquare factors, finding a prime
  divisor only through 65,536. Run one low-priority thread
  and toy powers only.

## A composite slice with parity zero

Here \(p\) is prime, \(v>0\) is odd and \(3v^2<p\).
Put \(H=B/8\). Since \(p^4=1\bmod16\) we have
\(B=8\bmod16\), so \(H\) is odd. Also \(H=2\bmod3\)
and \((H,p)=1\). For every positive label with \(u=Ht\),
\[
        N=A-3u^2=H(8p^4-3Ht^2).
\]
These factors are coprime, both two modulo three, hence
both nonsquares greater than one. Thus \(4\mid\tau(N)\)
and the [Euler marker](quadratic_line_radius_strip_other_forms.md)
is zero. In fact there are no Eisenstein representations,
since an inert prime occurs to odd exponent. This also
deletes the corresponding rows where \(p\nmid u\).
No factorization of \(H\) is required. If an inert prime
\(\ell\) with odd exponent \(e\) in \(H\) is known, the
larger slice \(2v_\ell(u)>e\) has the same obstruction.

## An exact pairing on representations

The label \(A-3u^2\) is 13 modulo 24 for odd \(u\).
Before taking parity, use all positive odd triples
\[
                 x^2+3u^2+12z^2=A .
\]
Fix a signed representative of the first two coordinates
by \(x>0\) and \(x=u\bmod4\). Apply
\[
   (x,u)\longmapsto\left((x-3u)/2,-(x+u)/2\right).
\]
The map squares to the identity, preserves \(x^2+3u^2\)
and takes the chosen odd congruence to itself. Negate both
coordinates together if necessary to restore \(x>0\).
Neither an axis nor a fixed pair occurs. Equality of the
absolute coordinates before and after would require
\(x=3|u|\), impossible modulo three, or \(x=|u|\),
impossible since \(x^2+3u^2=12\bmod16\).
Thus the full count is paired. On restricting to \(p\nmid u\)
only pairs crossing the divisibility boundary remain.

On the excluded side put \(|u|=py,\ M=p^2B-3y^2>0\).
The pair crosses exactly when \(p\nmid x\). This is the
primitive-at-\(p\) part of \(x^2+12z^2=p^2 M\), because
divisibility of \(x\) forces divisibility of \(z\) and
conversely. Write \(M=p^e l,\ p\nmid l\). Let \(I(m)\)
count integral ideals of norm \(m\) in the Eisenstein
integers, and \(R(m)\) count positive pairs for \(x^2+12z^2\).
For \(m=13\bmod24\) the [ideal count](quadratic_line_radius_strip_other_forms.md)
gives \(R(m)=I(m)/2\). As \(p\) splits,
\[
 \#\text{crossings at }y
       = R(p^2M)-R(M)
       =\big((e+3)-(e+1)\big)I(l)/2=I(l).
\]
This is an actual pairing as well. Fix one prime ideal
above \(p\). Each positive primitive representation gives
a conjugate pair of ideals. Select the member divisible
by the fixed prime ideal to power \(e+2\), then pair by
conjugating only its remaining ideal of norm \(l\).
Such an ideal can be fixed only if \(l\) is square, in
which case the sole fixed ideal is \((\sqrt l)\).
There is no ramified factor at three since \(3\nmid M\).

If \(l\) is square then \(e\) is odd because \(M=13\bmod24\).
Consequently \(3y^2+p f^2=p^2B\) for some positive \(f\).
Reduction forces \(p\mid y\), then \(p\mid f\). Dividing
by \(p^2\) gives
\[
           3(y/p)^2+p(f/p)^2=p+3v^2<2p .
\]
The unique possibility is \(y=pv,\ f=p\). Here \(M=p^3\)
and there is exactly **one** crossing, corresponding to
the unique positive primitive representation
\(x^2+12z^2=p^5\). The whole primitive sum therefore has
one explicitly located unmatched representation.

## The label of the unmatched representation

Write \(p=a^2+12b^2\). The primitive pair is obtained by
raising \(a+2b\sqrt{-3}\) to the fifth power and taking
absolute coordinates. Choose the sign of \(x\) so
\(x=p^2v\bmod4\). Its image is
\[
  U=|x+p^2v|/2,\qquad
  x'=|x-3p^2v|/2,\qquad N_*=A-3U^2=(x')^2+12z^2.
\]
This costs a representation of the auxiliary prime and
a constant number of multiplications. Pairing of the other
triples can connect different \(U\)'s. The parity of this
one row includes all other triples landing there.

There is even a local obstruction to placing this image
on the square step. At a wheel prime \(q\ne7\), the
conditions \(p=1\bmod q,\ N_*=1\bmod q\) imply
\(U^2=v^2\bmod q\) and therefore \(x=v\) or \(x=-3v\bmod q\).
Yet \(3(1-x^2)=(6z)^2\bmod q\) is necessary. At 13,
the permitted sieve choice \(v^2=9\bmod13\) has
\(3+9v^2=6\bmod13\) nonsquare. The two possible right
sides \(3(1-v^2)\) and \(3(1-9v^2)\) are 2 and 7,
both nonsquares. For this wheel choice the image misses
the true class for every admissible \(p\).

## Finite checks and counterexample

The [replay](quadratic_line_radius_strip_crossing.py)
checked 2,499 rows and 2,738 triples at \(p=37,v=1\),
including 2,523 triples with \(p\nmid u\). All 500 rows
with \(H\mid u\) had even parity, 486 of them primitive
in the parameter. The 141 crossing pairs occupied 41
excluded parameters. The only odd one was \(u=1369\),
with just one crossing. Its image label 39,196,813 had
one representation.

The independent size tests gave 57 qualifying auxiliary
primes on the small wheels, 27 image labels in the required
size interval, none in the square-step class. A divisor
through 65,536 proved even parity on 22 in-range labels.
At \(a=23,\ P=35,\ v=49,\ p=3017701\) the rotated point is
\[
 (x',U,z)=(5523353617002967,\ 4630914723113669,\
              3605641299592731).
\]
Its label lies strictly between \(3^{68}/2\) and \(3^{68}\)
and factors as
\[
 186515225354404856032720903263421
      =5557\cdot33564013920173628942364747753 .
\]
The factors are coprime nonsquares. This proves that
the located representation can have **zero marker parity**
even at the correct size. The toy wheel tests the logical
implication from the pairing, with no density extrapolation.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_crossing.py
~~~

The one-thread M4 replay used .39 user and .04 system CPU
seconds, .52 wall seconds and 19,447,808 bytes peak RSS.
The example rejects automatic recovery of a marked label
from the one unmatched triple. Following a chain of paired
representations would also need a way to pair inside each
visited row and a bound on the number of such visits.
There is no saving to credit toward the search and proof
budget.
