# Global symmetries of the signed Gaussian points

## Frozen experiment · 2026-12-18

Use the [Gaussian rotation](quadratic_line_radius_rotation.md)
to test a stronger global hypothesis than the earlier
[partial-return bounds](quadratic_line_radius_symmetry.md).
Allow a Euclidean isometry chosen after every point of one
batch is known, with unrestricted height. Predict that the
full signed set, with or without the primitive condition,
has exactly the eight coordinate sign symmetries whenever
it is nonempty. A single nontrivial action on positive
representatives rejects this prediction.

* Use the earlier arithmetic inputs \(k=4,5,6\),
  \(U=1,3,5,7,9,11\), all positive odd slopes with
  positive remainder. Enumerate positive odd \(x,y\)
  satisfying \(x^2+16y^2=A^2-XU^2t^2\) and restore
  all three signs. Test both the entire support and
  its subset with \(\gcd(x,y)=1\).
* Exhaust the images of one independent triple by
  exact Gram matrices, normalizing the first image by
  its signs. Require equality of the entire projected
  point set. Separately check the odd-denominator
  restriction by enumerating rational unit rows with
  denominator through 32.
* On each support with two occupied slopes plant a
  reflection exchanging two positive points at different
  slopes. Check whether it permutes the signed set and
  whether twice its third diagonal entry is integral.
  Require at least one genuine partial exchange.
  One low-priority thread, under one CPU second, no
  target powers, new primality labels, GPU or cloud.

## Primitive parity and its boundary

Let \(K=2^k,\ X=2K^2,\ A=X-1,\ U=Lu\) be the
[complete-radius parameters](quadratic_line_radius.md),
\(N=A^2-XU^2t^2\), and \(x,y,t\) positive odd. The
Gaussian equation is \(x^2+16y^2=N\).
The [sign calculation](quadratic_line_radius_lambert.md)
shows that all positive points at a given slope have
the same \(y\) parity. All primes of \(N\) are one
or seven modulo eight. In a primitive point any inert
Gaussian prime is impossible, since it would divide
both coordinates. For each split prime power, all
of its exponent must go to just one of the conjugate
Gaussian primes. Otherwise that rational prime would
again divide both coordinates. Conversely every such
allocation is primitive. After choosing the odd
coordinate first and removing signs, the two opposite
allocations count once. Thus with \(g=(A,Ut)\) the
number of primitive positive odd points is
\[
 1_{g=1\bmod4}\ 1_{\text{all primes split in }\mathbb Z[i]}
 \ 2^{\omega(N)-1}.
\]
Here \(\omega\) counts distinct prime factors. The
labels exceed one and have no proper powers by the
radius argument. At a prime \(g=1\). Hence the
primitive count modulo two is exactly the prime bit.
For a represented composite, switching the allocation
at one distinguished split prime commutes with global
conjugation and pairs all primitive points because
there are at least two distinct primes. This abstract
per-slope pairing already presupposes a distinguished
prime allocation. It gives no cheap way to access
the primitive subseries or its surviving boundary.

## A global action has only sign changes

Take **any nonempty union of complete sign orbits**,
including the primitive points, the unrestricted
points or what remains after deleting any collection
of whole orbits. Rotate to
\[
 P=(p,q,z)=(x+4y,x-4y,2KUt),\quad
 p^2+q^2+z^2=2A^2,\qquad P=(1,1,0)\pmod2.
\]
Each positive point gives eight distinct signed points.
The sign flips in \(x,y,t\) are Euclidean symmetries
in these coordinates. **They are the entire Euclidean
symmetry group**, with no restriction on height or on
how the putative symmetry was chosen.

Indeed the signed set has centroid zero, so a symmetry
has zero translation. Even one sign orbit spans
three dimensions, by taking differences that flip
one sign at a time. Therefore each symmetry \(T\) is
rational, as it maps an integral basis of the rational
vector space to integral points. The group acts
faithfully on the finite support, so each member has
finite order. Its trace is a rational algebraic integer
as a sum of roots of unity, hence an integer.

The group contains \(R_z=\mathrm{diag}(1,1,-1)\). Thus
\[
  2T_{33}=\mathrm{tr}(T)-\mathrm{tr}(R_z T)
  \ \in\ \mathbb Z.
\]
Any rational unit row in dimension at most three has
odd least denominator. An even denominator would force
all squared numerators to be zero modulo four by their
sum, contradicting reduction. Consequently \(T_{33}\)
is integral. Reduce the last row modulo two. The
third output on a signed point is even, so
\(T_{31}+T_{32}=0\bmod2\). The unit norm forces
\(T_{33}=1\bmod2\), hence \(T_{33}=\pm1\) and the
third coordinate can only change sign.

On the transverse plane change coordinates to
\((x,4y)\). The change from \((p,q)\) is rational
and a similarity, so the new two by two block is
again rational orthogonal. The \(x\)-flip is available.
The same trace difference and denominator argument
make the first diagonal entry integral. Since
\((x,4y)=(1,0)\bmod2\), its first diagonal entry
is odd and consequently \(\pm1\). Orthogonality
leaves only the two independent transverse sign flips.
Every global isometry thus acts trivially on the
positive representatives. In particular there is
no cross-slope pairing on a sign-closed interior
by deleting a sign-closed boundary.

The same conclusion applies to any affine permutation
when the vectors \((x^2,16y^2,2K^2U^2t^2)\) span
three dimensions. In coordinates \((x,4y,\sqrt2 KUt)\)
the set lies on the sphere of radius \(A\) and the
translation again vanishes. Evaluate
\(P^\mathsf{T}(T^\mathsf{T}T-I)P=0\) in these coordinates
on all sign choices of one point. Averaging against
each pair of signs kills all terms except the
corresponding cross term, which must therefore vanish.
The remaining diagonal entries vanish by the span
hypothesis. This gives an orthogonal map and the
previous result applies after the similarity.

## Checks and scope

The [exhaustion](quadratic_line_radius_gaussian_orbit.py)
uses a signed point and its \(x\) and \(y\) flips
as an independent triple. Enumerate every triple
with that Gram matrix, making its first point
positive by postcomposition with one sign change
in each required coordinate. A match of the sets
of dot products against the old and new triples
is necessary and sufficient for a global symmetry,
because the triples span the space.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B quadratic_line_radius_gaussian_orbit.py
~~~

There were 126 unrestricted and 123 primitive positive
occurrences, with 16 nonempty and two empty batches
in each case. The 32 normalized Gram triples all
gave the identity, hence exactly 256 isometries over
the 32 nonempty tests. Of 1,662 reduced unit rows
through denominator 32, only \(\pm e_3\) passed both
the parity and trace tests. In all 21 controls with
two occupied slopes the reflection normal to the
difference of two positive points exchanged them.
Every such reflection failed the global support test
and had nonintegral \(2T_{33}\). A map on individually
chosen representatives or different maps on different
pieces can evade the group argument. This is a
stronger requirement than a single partial return.

Python 3.14.6 on the M4 took .03 user and .01 system
seconds, .08 wall seconds and 15,876,096 bytes peak
RSS. No predictive data, feature training or search
speedup resulted. The [ordinary parity budget](quadratic_line_radius_moments.md)
still requires 927 independent draws and up to 13
recovery answers under the unverified mean assumption.
It allows 19,554–21,918 seconds per answer including
shared costs after reserving 75 days, 1 ms per slot,
a deterministic proof and independent replay. Using
primitive parity would remove the composite debit
only if one could actually compute that parity.
Neither the orbit theorem nor the allocation argument
provides such an evaluation. Direct tests still
project to 455,418–683,154 T4-years for half odds.
