# Individual polynomial certificates on restricted local sets

## Protocol · December 20, 2026

The [residue price](prime_norm_window_wheel_quarticbranchprice.md)
bounds a common determinant guarantee. Try to prove a
bound on each individual polynomial integral on its
own local projections. Allow the polynomial, degree
through 65,535, local subsets, disconnected real set
and overlaps all to depend on the actual prime. Permit
arbitrary finite auxiliary unit-prime sets, including
primes beyond the TF17 screen. Use the signed circle
at two. Keep the coefficient condition at primes
outside these choices, in particular at the prime
target itself. Measure the covered product of local
mass and relative real angular measure. The claim
requires a cover before inspecting actual global
integer solutions.

Use \(u=2j\) for the top harmonic degree \(j\).
Take \(u+1\) local quantiles including endpoints
and bound each interpolation denominator by the
number of its neighbors on every level. Try deleting
all floors, optimizing the resulting local envelope
at the two extreme masses, then paying for rare
branches at very large auxiliary primes by a small
extra power of inverse mass.

* Require at least \(2^{a-26}\) certificates on the
  TF17 supports and \(2^{a-48}\) even with arbitrary
  finite unit-prime choices. Check both physical ends.
  For the latter try the analytical cutoff \(2^{27}\).
  Use exact prime sums only through TF17 and elementary
  bounds thereafter. Reject either numerical constant
  if it requires a prime distribution assumption.
* Enumerate all small supports with distinct branching
  at the root. Compare the bound for every sampled
  point to direct pairwise valuations, using endpoints
  including ties on class boundaries. Force an error
  by deleting descendant levels. Test rotations of
  the leaf ordering within parents. Check the real
  interpolation constant and the two local endpoints
  by outward interval comparisons. Reuse the earlier
  sharp denominator on unrestricted local circles.
  No training, large arithmetic or target verdict.

One low-priority M4 CPU thread. Count omitted operations
before assigning any savings to a search. No GPU or cloud.

## Bound for each certificate

Let \(N\) be a genuine prime on the quartic panel,
\(X=2^a,\ r=\sqrt N\). Allow a rational polynomial
of any nonzero restricted degree \(j\le65535\)
on \(x^2+y^2=N\). Express it in the
[harmonic basis](prime_norm_window_wheel_quarticlocalarcs.md).
At two take \(x=1+8h,\ y=4w\) on the local circle.
At odd auxiliary primes take the whole local circle
before imposing any restrictions. For each polynomial
allow arbitrary positive-measure unions of residue
classes \(A_p\), unrestricted precision, and require
integral values there. At all other primes including
\(N\) require integral harmonic coefficients. For the
prime target the latter requirement at \(N\) also
follows from integrality on both whole local branches.

Measure the real angles on the upper semicircle
where the polynomial has magnitude below one, divided
by \(\pi\), times the joint local measure it covers.
This mass per polynomial is less than

* \(2^{-a+21.1940}\) using primes through TF17,
* \(2^{-a+22.4083}\) allowing any finite set of
  auxiliary primes coprime to \(N\).

Consequently a complete product cover in the second
case requires **more than \(2^{83048179}\)** distinct
polynomials even at the lowest exponent. The polynomial,
local conditions and angular set may depend on \(N\).
Any joint subset has measure at most the product of
the measures of its projections. Taking projections
also permits reuse across disconnected patches, as
long as the same polynomial is integral on each local
projection and small on the real one. Counting the
actual integer points by some other argument does
not require covering all these combinations.

### All Lagrange denominators simultaneously

Put \(u=2j\), \(\rho_p=\mu(A_p)\) and let \(m\)
be the first-level count, two at two and
\(p-\chi_{-4}(p)\) at the other primes. At each
prime order the local residue tree by children and
choose the \(u+1\) conditional quantiles at
\(i/u,\ 0\le i\le u\), including the endpoints.
Use one side consistently at a tie. Equivalently
refine the finite union into equal leaves of mass
less than \(1/u\) conditionally, take the indicated
distinct leaves, and lift each to a point.

A class at level \(k\ge0\) occupies an interval of
conditional measure at most \(1/(\rho_p m p^k)\).
It contains at most \(1+\lfloor u/(\rho_p m p^k)\rfloor\)
quantiles, even if both endpoints occur. Thus the
number of neighbors of **each** sampled point,
summed over all levels, is bounded by
\[
 K(t)=\sum_{k\ge0}\min(u,\lfloor u/(tp^k)\rfloor),
                  \qquad t=\rho_p m.
\]
The Laurent interpolation proof in the preceding
local calculation therefore allows denominator
exponent \(K(t)\) at odd unit primes and \(2u-1+K(t)\)
at two. At two the fixed part comes from the valuation
two of the signed coordinate step and recovery of the
two rational harmonic coefficients from one Gaussian
coefficient divided by two. Write \(D\) for the product
of the resulting prime powers. The leading harmonic
amplitude in the complex Laurent series is at least
\(r^j/(2D)\). The real interpolation inequality on
closure quantiles of a set of length \(\lambda\)
therefore gives
\[
 \frac{\lambda}{\pi}
 \le \frac{u}{\sqrt r}\left(\frac{2D}{u!}\right)^{1/u}
 \le \frac{e(2D)^{1/u}}{\sqrt r}.
\]
The last inequality follows by integrating \(\log x\).
It remains to bound the product of this expression
with the local mass \(\mu\le\prod_p\rho_p\).

### TF17 constants

In \(t\,p^{K(t)/u}\) absorb every level with \(t<1\)
by multiplying \(t\) by \(p\) and removing the first
\(u\) from the sum. At \(t\ge1\) discarding the floors
gives the log bound
\(\log t+p\log p/(t(p-1))\).
It has only an interior minimum. The endpoint values
agree at 1 and \(p\), and at \(p+1\) the value exceeds
that at \(p\) by
\(\log(1+1/p)-\log p/(p^2-1)>0\) for \(p\ge3\).
The signed contribution at two, including the \(2^{1/u}\)
in real interpolation, is at most eight. For
\(P=2^{17}\) the resulting constant is
\[
 C=8e
   \prod_{\substack{p\le P\\p=1\bmod4}}
          \frac{p}{p-1}p^{1/(p-1)}
   \prod_{\substack{p\le P\\p=3\bmod4}}
          p^{p/(p^2-1)}.
\]
Unused primes through \(P\) may be inserted because
these factors exceed one. With \(r>X^2/2\) the
[interval sum](prime_norm_window_wheel_quarticcovermass.py)
gives \(\log_2(C\sqrt2)<21.1940\).

### Allowing arbitrarily many larger primes

The prime-researcher agent supplied the following
large-prime refinement and checked the endpoints.
For \(p>P\) the next possible prime is at least
131101, whereas \(u\le131070\). At \(1<t\le u\)
there is just one term \(k=\lfloor u/t\rfloor\)
in \(K(t)\), with \(1\le k\le u-1\). Hence
\[
       t\,p^{K(t)/u}\le (u/k)p^{k/u}<p-1.
\]
For the strict inequality the log is convex in \(k\),
so test the two endpoints. At \(k=1\),
\(u p^{1/u}\) has only an interior minimum in \(u\).
The checks at two and 131070 hold already for
\(p=131101\), and \(\log(p-1)-(\log p)/u\)
increases thereafter. At \(k=u-1\), use
\[
 u\log\frac p{p-1}+u\log\frac u{u-1}
       \le \frac u{p-1}+\frac u{u-1}\le3<\log p.
\]
For \(t>u\) the sum vanishes. At \(t=1\) it is \(u\).
Including the absorbed levels, **only split primes with
\(\rho_p\le1/(p-1)\)** can contribute more than one to
\(\rho_p p^{K(t)/u}\), and each contributes at most
\(p/(p-1)\).

If \(\mu<1/\sqrt r\) the trivial real measure bound
already suffices. Otherwise at the productive primes
\(\sum\log(p-1)\le\log\sqrt r<(a+1)\log2\).
For \(Y=2^{27}\) the log gain from primes above
\(Y\) is thus at most
\((a+1)\log2/(Y\log Y)<.022947\).
For \(P<p\le Y\), including even the inert primes
in the upper bound gives at most
\[
 \frac{P+1}{P\log P}
 \left(\log Y+2\log2-\sum_{p\le P}\frac{\log p}p\right)
 <.818715 .
\]
Indeed \(\log(p/(p-1))\le1/(p-1)\), and
\(\sum_{p\le Y}(\log p)/p\le\log Y+2\log2\)
by the first factor of each prime in \(Y!\),
rounding \(Y/p\) down and using
\(\sum_{p\le Y}\log p\le2Y\log2\) from the middle
binomial bound. Combining the three logs by directed
interval arithmetic gives the stated 22.4083 bits.
No enumeration to \(Y\) is needed.

### Why the target prime is different

At \(p=N\) one cannot use the unit-circle difference
identity on a single branch. For example, given a
representation \(N=A^2+B^2\), consider
\((Bx-Ay)/N\). At \(N\) it is integral on the branch
reducing to the line spanned by \((A,B)\), and at
every other prime it has integral coefficients.
On the real circle its magnitude is the absolute
sine of the angular difference, below one except for
the perpendicular directions. Conjugating gives
the other branch. This example from the agent uses
the desired representation as input. It refutes an
unrestricted extension of the certificate bound
without supplying a way to find the representation.

## Controls and cost

The replay verified 36,720 individual denominators
against explicit pairwise coincidences, with both
endpoint conventions and sibling permutations at
every level. Discarding the levels below the selected
leaves broke 2,644 inequalities. All 12,251 primes
through \(P\) entered the small sums and the next
gap was checked by integer trial division. The
128-bit Arb upper estimates in bits were 21.193992
on TF17 and 22.408209 to 22.408252 including the
extra unit primes at the first and last exponents.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticcovermass.py
~~~

One M4 run used .47 CPU and .60 wall seconds,
peak 57,131,008 bytes. Separate agent checks were
unmetered. This removes the need to assume ordinary
determinant-sized certificates in the earlier
coverage argument. It gives no new target decision
or paid reduction. The [T4 and M4 model](prime_norm_window_wheel_quarticshears.md)
retains 263,653.84 years at .500090532 including
preparation, proof and replay. No GPU or cloud.
The remaining avenue is a calculation of the
aggregate that avoids covering empty combinations
of angle and local residues. Test shared cancellation
on the actual signed inputs before further arc scans.
