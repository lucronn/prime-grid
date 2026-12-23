# The upper half after pairing the reflection orbits

## Protocol · 2026-12-19

At a [wide center](quadratic_line_radius_strip_wide_center.md)
put \(A=p^{2e}(p+3v^2),\ k=p^ev\). Test whether the
[explicit crossing](quadratic_line_radius_strip_crossing_lift.md)
gives the parity after the actual cut \(X/2<N<X\).
Predict a second pairing, an exact remaining boundary
and no contribution from the removed square correction
below the edge. Derive the number of candidate tests
remaining even for the full target progression.

* Test the prime-power endpoints \(X=3^{3h-1}\) at
  \(h=5,6\). Use every prime \(p=13\bmod24\) through
  401, \(e=1,2\), odd \(v<p\) prime to three, with
  \(A=8\bmod16,\ A<X,\ p^{2e+1}<X/2\),
  \(.51\sqrt X<k<.54\sqrt X\) and the image in band.
  Compare the complete cut, the classes one modulo
  27 and 81, and the deeper ternary step to direct
  divisor parity. Also test removal of multiples of seven.
* Independently vary the size endpoint at fixed centers.
  Try the same prime range with \(e=1,2,\ k\le4500\).
  Require the distinguished image to remain in the
  projected class one modulo 27. Seek adjacent odd
  endpoints \(2N-1,2N+1\) changing a single projected
  term while all size inequalities hold. Compare both
  full boundary counts on the first example. These are
  cut tests with free endpoints. Reject an identity on
  any mismatched parity. Use one local thread, miniature
  powers only.

The two fitting initial power cases both gave odd raw
cuts. Before evaluating a further cut, enumerate the
geometry at \(h=7,\ p\le1201\), with the same \(e,v\)
and inequalities. Check all 13 centers, including the
one with image label one modulo 27. Generate the small
sums of two squares in the new band by Gaussian products,
cross-checking against the original exhaustive method on
all earlier slices.

Of those 13, only one image passed the 27 and seven
filters. For a stronger direct check at \(h=8,9\), use
\(p=757,1621,2053\) respectively at \(h=8,9,9\), chosen
from geometry with \(p=1\bmod27,\ p=5\bmod16\). Take
every \(e=1,\ v<p/2\) with the stated fit, \(A<.875X\),
image one modulo 27 and \(7\nmid U\). Check the complete
and cut 27 classes, both with and without the parameter
screen at seven. Seek an odd complete answer and even cut
despite the retained image. These miniature centers do
not require exact center valuation six at seven.

## An exact boundary

Use a prime \(p=13\bmod24\), \(0<v<p\) odd, \(e\ge1\),
\(A=p^{2e}(p+3v^2)=8\bmod16\) and \(k=p^ev\).
Let \(2X/3<A<X,\ p^{2e+1}<X/2\) with odd integer \(X\).
Write \(N=A-3u^2\) for positive odd \(u\). On positive
labels \(N=13\bmod24\), \(f(N)=\tau(N)/2\bmod2\) counts
positive odd solutions \(x^2+12z^2=N\) modulo two.
An even function \(H(u)\) of the signed parameter
can impose any subinterval or residue conditions inside
the cut
\[
             |u|<L=\sqrt{(A-X/2)/3}.
\]
There is no endpoint tie since \(X\) is odd. The parity
after excluding \(p\mid u\) is
\[
 \boxed{
 \bigoplus_{\substack{a>0\ {\rm even},\ 0<b<z\ {\rm odd}\\
              a^2+3(b^2+z^2)=A/4,\ p\nmid\gcd(a,b,z)}}
     \left(H(a-b)\oplus H(a+b)\oplus H(a-z)\oplus H(a+z)\right).}
\]

To see why the gcd occurs, subtract the rows \(u=pt\)
using [square decimation](quadratic_line_radius_strip_hecke_local.md)
at \(M=A/p^2-3t^2\):
\[
               f(p^2M)=f(M)\oplus[M=p y^2].
\]
The exceptional equation \(3t^2+p y^2=A/p^2\) forces
both variables divisible by \(p\) at every remaining
square power. At the bottom \(3w^2+p r^2=p+3v^2\)
forces \(w\le v\) and \(w=\pm v\bmod 2p\) by parity,
so \(w=v,\ r=1\). The exception is at \(u=k\) where
\(N=p^{2e+1}<X/2\). The lower count weighted by \(H(pt)\)
therefore cancels exactly the upper triples with all
three coordinates divisible by \(p\), by scaling.

Choose signs so \(x=u\bmod4\), identifying simultaneous
negation, and keep \(z>0\). Put
\[
  a=(x+3u)/4,\qquad b=(x-u)/4,\qquad x=a+3b,\quad u=a-b .
\]
The [reflection](quadratic_line_radius_strip_crossing.md)
\((x,u)\mapsto((x-3u)/2,-(x+u)/2)\) negates \(a\)
alone. Here \(a^2+3b^2=A/4-3z^2=3\bmod4\), so \(a\)
is even and \(b\) odd. Also \(3\nmid a\), since \(A=1\bmod3\).
Each orbit has a unique representative \(a,b>0\), with
weights \(H(a-b),H(a+b)\). The coordinate change is
invertible modulo \(p\). Now exchange \(b,z\). A diagonal
\(b=z\) gives \(a^2+6b^2=0\bmod p\), and
\((-6/p)=(-3/p)(2/p)=-1\). Thus every diagonal has
already been removed by the gcd condition. This proves
the four-term formula.

For the plain cut, \(b,z<\sqrt{A/12}<L\) since \(A>2X/3\).
The first two terms have XOR \([b>|a-L|]\), and the
last two have XOR \([z>|a-L|]\). Thus just
\[
                         b<|a-L|<z
\]
survives. Additional residue filters can break this
cancellation away from the geometric boundary.

## A finite price for explicit square tests

Take the [target step](quadratic_line_radius_strip_square_budget.md)
\(X=3^{209590328},\ P=P_{24},\ W=3^{34931722}P\),
\(m=8W^2\) with the specified \(C\), and the
[constructed center](quadratic_line_radius_strip_wide_center.md)
with \(e=5,\ .7803<A/X<.875,\ 2^{28000000}<p<2^{28000001}\).
Consider an explicit enumeration of \(a,b\) that tests
whether \(z^2=(A/4-a^2)/3-b^2\) is a square. Count only
the subregion
\[
 .16<w/\sqrt X<.17,\qquad .205<a/\sqrt X<.21,\qquad
 b=a-w,\quad p\nmid w,\quad A-3w^2=C\bmod m .
\]
Here \(.035<b/\sqrt X<.05,\ .218<z/\sqrt X<.241\)
for the real root, and \(.305<L/\sqrt X<.354\).
Hence \(b<|a-L|<z\). Three endpoints \(a-b,a+b,|a-z|\)
are inside the cut and \(a+z\) outside. Even requiring
that only \(w=a-b\) can pass the ternary projection,
many pairs survive every local square test at primes
through \(2^{24}\) and at \(p\).

For fixed \(w\), write \(N=A-3w^2,\ x=4a-3w\), so
\(12z^2=N-x^2\).

* Choose the even class of \(a\bmod4\) for which
  \(A/4-a^2=6\bmod8\). This makes \(b\) odd and
  \(z^2=1\bmod8\).
* At three, \(N=1\bmod27\) and \(3\nmid w\). For a unit
  \(z_0\bmod9\), take the square root
  \(\xi^2=1-12z_0^2\bmod27,\ \xi=-w\bmod3\).
  Choose \(a=(\xi+3w)/4\bmod27\). Its value modulo nine
  is independent of \(z_0\) since \(\xi^2=7\bmod9\).
  Four choices of \(z_0\) avoid \(\pm(a-w)\bmod9\).
  The resulting \(z^2=z_0^2\bmod9\) has roots at every
  power of three. Any actual \(z\) is \(\pm z_0\bmod9\).
  Then \(a+b=2a-w=0\bmod3\) and neither \(a\pm z\)
  is \(\pm w\bmod9\), since \(3\mid a+w\) and \(z\)
  is a unit. Thus only \(w\) can give \(N=1\bmod27\).
* For \(q\mid Pp\), \(N\ne0\bmod q\), using \(p\nmid w\)
  at \(p\). The conic \(x^2+12z^2=N\bmod q\) has
  \(q-(-3/q)\) solutions by the quadratic character
  sum over \(x\). Discard at most two with \(z=0\).
  Each remaining \(x\) occurs twice. At least \((q-3)/2\)
  classes of \(a\bmod q\) therefore have unit roots
  lifting at every power for every lift of \(a\).

The modulus \(108Pp<2^{52678272}\) fits many times in the
\(a\)-interval of length \(>2^{166096397}\). Since
\(\omega(P)=1077869\), the admissible fraction exceeds
\[
 \frac{2^{-1077870}}{108}\prod_{q\mid Pp}(1-3/q)
       >2^{-1077902}.
\]
Indeed \(1-3/q\ge(1-1/q)^5\) for \(q\ge5\), and the
inverse Euler product is below 31 by the step bounds.
Losing a factor two for incomplete periods leaves
over \(2^{165018494}\) choices of \(a\) per \(w\).
There are \(2^{1077870}\) odd sign classes for \(w\)
modulo \(2d,\ d=W^2/3<2^{160087465}\). The interval has
length \(>2^{166096398}\), giving more than \(2^{6008930}\)
positions per class even after removing \(p\mid w\),
since \((p,2d)=1\).

Thus more than **\(2^{172105294}\) candidate pairs**
survive these local and geometric screens. At one streamed
bit per pair and 320 GB/s, a 365-day year handles less than
\(2^{67}\) bits. Literal enumeration costs over
\(2^{172105227}\) such years before charging setup, any
arithmetic, proof or independent replay. This bound counts
possible square tests. It places no lower bound on the
number of integral triples or the cost of a grouped identity.
Even enumerating just the distinct \(a\) slices from one
\(w\) would require over \(2^{165018427}\) years under
the same model.

## Checks on miniature intervals

The [replay](quadratic_line_radius_strip_crossing_cut.py)
compares the four-endpoint formula with direct divisor
parity. Mask weights \(1,2,4,8,16\) indicate respectively
the plain cut, \(N=1\bmod27\), that class with \(7\nmid u\),
\(N=1\bmod81\), and \(N=1\bmod3^{h+1}\) (729 for the free
endpoints). Every mask excludes \(p\mid u\).

At \(h=5\) the direct masks were 9 and 17, versus image
membership 1 in both. No \(h=6\) center fit. Keeping
\(p=61,e=1,v=29,U=839\) fixed, the adjacent free
endpoints \(11663353,11663355\) gave masks 2 and 13,
with image mask 7 at each endpoint. The single changed
term has \(u=1123,N=5831677\). The image can stay in
the projected interval while the projected parity changes.

At \(h=7\) the 13 centers all had an in-band image, but
seven raw cuts were even. For example \(p=181,e=1,v=167\)
gave \(U=14249,A=2746944328\) and mask 14. Of 48,495
unordered triples over 59,804 slices, 291 scaled out.
There were 19,332 geometric crossings and 15,925 with
weight four, including 9,308 outside the geometric
boundary. Generating the pairs by Gaussian products from
the small factorizations of \((A/4-a^2)/6\) took .434
CPU seconds including the boundary evaluation. Direct
divisor parity over the same centers, including the
whole-row check, took .323 CPU seconds. All 85 mask bits
across the 17 cuts agreed. The Gaussian construction
matched exhaustive square tests on all 855 earlier slices.
The local tests also matched all 18 units at three and
6,024 unit classes at primes 5 through 251.

The five additional direct checks at \(h=8,9\) give a
projected counterexample with an actual power endpoint:
\[
 \begin{aligned}
 X&=3^{23}=94143178827,\quad p=757,\quad e=1,\quad v=215,\\
 A&=79901368168,\quad U=91745,\quad N_*=54649933093 .
 \end{aligned}
\]
Here \(p=1\bmod27,\ p=5\bmod16,\ v<p/2\). The image
has \(7\nmid U,\ N_*=1\bmod27\) and lies in band.
On all positive labels with \(N=1\bmod27,\ (u,7p)=1\)
the answer is odd. Cutting to \(N>X/2\) gives even.
This rejects the implication from the image and complete
bit alone. The example uses a reduced wheel and lacks the
exact seventh-prime valuation of the production center.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_crossing_cut.py
~~~

The initial run, geometry census, extended replay and
additional projection checks used 2.59 M4 CPU seconds,
10.08 wall seconds and at most 29,179,904 bytes RSS.
No production powers, training, inference, cloud or GPU
work. These are deterministic identity tests. They supply
no calibrated enrichment or improvement on the
[direct square-step cost](quadratic_line_radius_strip_square_budget.md)
of 664,219–747,038 modeled T4-years including independent
terminal proof. A cheaper relation must sum the surviving
boundary without visiting all slices, or produce a center
with the correction in band and control both projected sums.
