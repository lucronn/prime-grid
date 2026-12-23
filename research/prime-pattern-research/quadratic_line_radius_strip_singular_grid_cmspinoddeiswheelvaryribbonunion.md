# A common angular test for a union of split orientations

## Question and scope · 2026-12-19

Can the [angular reader](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonjoint.md)
use many rotations of a single positive point while obtaining
the radius reduction available for a known rotation? Grant the
rotation data and their split-prime descriptions for free.
Allow the choice of the multiplier, orientations, real intervals
and test polynomial to depend on the full label. Require one
common integer-valued harmonic certificate for each batch.
Allow divisibility from all admitted local branches and all
cancellations between different powers on each branch.

There are two distinct bounds below. In the determinant
comparison the gain in angular coverage is **less than two**
against the same local coefficient treatment at the original
radius. For an individual polynomial, the length of its *entire*
small-value set also has a bound. That argument includes
exceptionally short polynomials and an arbitrary number of
disjoint real intervals. Both results concern coverage of
directions. A predictor that knows where the actual points
lie could select a small set of directions regardless of its
length. The bounds do not assign a uniform angle distribution
to the points at a given label.

## Orientations and the part that can be batched

Let \(N=7\bmod24,\ R=\sqrt N,\ \xi^2=-6\), embedded by
\(\xi=\mathrm i\sqrt6\). Use a positive integer
\(s=\prod p^{e_p}\) supported on split primes \(p\ge5\)
coprime to \(N\). A rotation is multiplication by
\(\alpha/s\) for \(\alpha\in\mathbb Z[\xi]\) of norm \(s^2\).
We identify simultaneous opposite signs, so angles have
period \(\pi\). At a split prime choose one of the two
embeddings into \(\mathbb Z_p\). The valuations of \(\alpha\)
in the two embeddings are \(j_p,2e_p-j_p\). The tuple of
these integers determines \(\alpha\) up to sign. Indeed its
ideal is determined by unique prime ideal factorization,
and the only units of \(\mathbb Z[\xi]\) are \(1,-1\).
Removing duplicates cannot reduce the set of accessible
directions. If multiplicities enter a parity calculation
they must be retained modulo two.

For any nonempty selected collection \(\mathcal R\), write
\[
   j_p^-=\min_{\mathcal R}j_p,\quad
   j_p^+=\max_{\mathcal R}j_p,\quad r_p=j_p^+-j_p^- .
\]
Thus \(\#\mathcal R\le\prod_p(r_p+1)\), including for
sets that are not Cartesian products. Use the effective
orientation at the **positive output**. If folding the
output conjugates a product, include the reflected tuple
\((2e_p-j_p)_p\) in the admitted set when taking the ranges.
The angle of a positive input and its conjugate can both
be used. For a target set
\(I\) in the positive quadrant and a fixed rotation of angle
\(\phi\), the positive input angles that can reach \(I\)
are contained in the folding of \(I-\phi\bmod\pi\) by
\(\theta\sim-\theta\). This folding is piecewise isometric,
so the measure is at most \(|I|\). Summing over the rotations
gives an upper even when some preimages overlap.

There is an exact batch for a finite harmonic expansion.
Given a generator \(\gamma_p\) of the square of a chosen
prime ideal above \(p\), put \(\zeta_p=\gamma_p/p\).
Such a generator exists here: the reduced positive primitive
forms of discriminant \(-24\) are \((1,0,6),(2,0,3)\),
so the ideal class group has order two. One can also take
the generators as supplied inputs. The local rotation for
valuation \(j_p\) is \(\zeta_p^{j_p-e_p}\).
For a product of local lists \(J_p\), the even harmonic
of order \(2k\) is
\[
 \sum_{\alpha\in\mathcal R}(\alpha/s)^{2k}
        =\prod_{p\mid s}\left(\sum_{j\in J_p}
                                 \zeta_p^{2k(j-e_p)}\right).
                                                               \tag{1}
\]
For consecutive integer lists, binary powering of a ratio
and its partial geometric sum needs \(O(\log(2+e_p))\)
field operations per factor. The coordinates are rational
in the basis \(1,\xi\), so no numerical angle is needed.
Any use of (1) must charge the bit lengths, generators,
and the corresponding input harmonics of the unknown points.

For a sharp interval of width \(0<\delta<\pi\), even a
finite union of distinct projective rotations has an
uncancelled endpoint in its translated indicator sum on
the circle. This holds for the integer count and for
parity with a nonempty list of odd multiplicities.
If every endpoint cancelled, translation by \(\delta\)
would permute the finite set of starts. It would have
finite order, and a ratio of two distinct rotations in
\(\mathbb Q(\xi)\) would be a root of unity other than
\(\pm1\), impossible in this field. Thus an exact finite
trigonometric polynomial of the continuous base angle
cannot implement this interval test. This argument is
about a fixed oriented interval and all base angles,
before specializing to a finite set of input points.

## Exact determinant penalty of a union

Use a real harmonic combination of degree at most \(d\ge1\)
in the coordinates \(a,b\) of a point on the **scaled**
circle \(a^2+6b^2=s^2N\). Let
\[
   (a+\xi b)^k=F_k+\xi G_k,\qquad
   P=c_0+\sum_{k=1}^d(f_k F_k+g_k G_k),\qquad
   m=2d+1,\quad S=d(d+1)/2.
\]
Coefficients may be rational with denominators supported
on the split primes of \(s\). This includes normalizing an
integer test by any common product of local divisibilities.
The local requirement is integrality of \(P\) on all
points of each admitted valuation branch in \(\mathbb Z_p\).
At every finite prime away from \(s\) take integral harmonic
coefficients. Conditions at other primes can equally be
carried on both sides of the determinant comparison.

Fix \(p^e\parallel s\). In the chosen split embedding
write the two components as
\[
         T_+=p^j u,\qquad T_-=p^{2e-j}N_* u^{-1},
             \qquad N_*=s^2N/p^{2e},\quad u\in\mathbb Z_p^\times.
\]
All units are possible locally, since \(2,\xi\) are units
and \(N_*\) is a unit. The coefficient change from the
harmonic pair to \(T_+^k,T_-^k\) has unit determinant
at \(p\). The further change to the Laurent basis
\(u^k,\ -d\le k\le d\), has determinant valuation
\(2eS\) on every branch.

Let \(\Lambda\subset\mathbb Q_p^m\) be the lattice of
Laurent coefficients giving integral values on **all**
units. This is a full lattice: it contains \(\mathbb Z_p^m\)
and evaluation at \(m\) distinct units bounds denominators
by an invertible Vandermonde matrix. In the coordinates
for \(j_p^-\) the requirement at \(j_p^+\) imposes
\[
             \Lambda\cap D_{r_p}^{-1}\Lambda,\qquad
             D_r=\operatorname{diag}(p^{rk})_{-d\le k\le d}.
\]
Let \(E_-\) be the subspace of negative powers and
\(\Lambda_-=\Lambda\cap E_-\). There is an injection
\[
 \frac{\Lambda_-}{\Lambda_-\cap D_{r_p}^{-1}\Lambda_-}
       \longrightarrow
 \frac{\Lambda}{\Lambda\cap D_{r_p}^{-1}\Lambda}.
\]
On \(E_-\) the map \(D_{r_p}^{-1}\) multiplies Haar
volume by \(p^{-r_p S}\). The intersection in the first
denominator has at most that fraction of the numerator's
volume, even if the two lattices are not nested. Thus
the index cost of the common test is at least
\[
                              p^{r_p S}.                      \tag{2}
\]
More branches can only raise it. This uses the full
integer-valued lattice, without assuming coefficientwise
divisibility or the absence of cancellation.

For a single branch the volume in harmonic coefficients
is \(p^{2eS}\operatorname{vol}(\Lambda)\). At the original
radius \(R\) the unscaled norm is a unit at \(p\), so the
volume is just \(\operatorname{vol}(\Lambda)\). The ratio
of global real coefficient determinants is the reciprocal
of the local volume ratios, by clearing denominators and
ordinary CRT. Thus the cost at the real place from changing
the radius, \(s^{2S}\), cancels for one known orientation.
For the union, at least \(\prod_p p^{r_p S}\) remains.
Imposing coefficientwise local conditions instead gives
equality in (2): each \(T_+^k\) uses the smallest \(j\)
and each \(T_-^k\) the largest, independently.

The angular determinant scales with interval width to
the power \(dm\) in the local parameter of the
[angular proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonjoint.md).
Thus at the same determinant threshold the remaining
width factor is at most
\[
           \prod_p p^{-r_p(d+1)/(2(2d+1))}
                      \le\prod_p p^{-r_p/4}.
\]
One may use a parameter centered at the start of each
arc by rotating the harmonic pairs, a determinant-one
operation. In parameter-width units, multiplying by the
maximum number of rotations gives
\[
         \prod_p (r_p+1)p^{-r_p/4}
            \le \frac3{\sqrt5}\frac2{7^{1/4}}
                               \frac2{11^{1/4}}<2 .           \tag{3}
\]
For \(p\ge17\), \(r+1\le2^r\) suffices. The only
smaller split primes are \(5,7,11\), by quadratic
reciprocity. Their maxima occur at \(r=2,1,1\),
respectively, by ratios of consecutive terms. For
actual angular lengths at the very short widths of
interest, \(2\arctan(\sqrt6\,t)\) differs from
\(2\sqrt6\,t\) by relative \(O(t^2)\).

For example a square multiplier with many split factors,
but a **known** orientation at every factor, admits
the unscaled radius. Its rotation is then fixed.
Allowing two neighboring orientations at a prime leaves
an extra effective radius factor at least \(\sqrt p\)
and gives at most two translated copies at that prime.
Formula (3) accounts for both effects.

## Arbitrary short polynomials and disconnected real sets

The preceding determinant comparison does not exclude an
exceptionally short vector. Here take any nonconstant
certificate \(P\) of actual degree \(d\) as above, even
one chosen after knowing the entire label. Let \(I\)
be the set of **all** angles in the closed positive quadrant
at which \(|P| \le 1\). This contains every real patch
certified by the strict inequality \(|P|<1\) after
normalization. At integral values the strict inequality
forces zero. No assumption on the connectedness of
\(I\) is needed.

For \(p\mid s\) put
\[
            L_p=\sum_{j\ge1}
                  \left\lfloor\frac{2d}{(p-1)p^{j-1}}\right\rfloor.
\]
Every Laurent coefficient of an element of \(\Lambda\)
has valuation at least \(-L_p\). Indeed multiply by
\(u^d\) and interpolate the resulting polynomial at
the first \(2d+1\) positive integers coprime to \(p\).
Their residues modulo \(p^j\) cycle through all
\(\varphi(p^j)\) units in order. Each Lagrange
denominator has at most \(\lfloor 2d/\varphi(p^j)\rfloor\)
other nodes congruent to its node at that power.
Summing over powers gives the asserted valuation.

Write \(\alpha_d=(f_d+g_d/\xi)/2\), so
\(24\alpha_d\overline{\alpha_d}=6f_d^2+g_d^2>0\).
At \(p\), the leading positive Laurent coefficient at
\(j_p^-\) and the leading negative one at \(j_p^+\)
give
\[
 \nu_p(24\alpha_d\overline{\alpha_d})
                     \ge -d(2e_p-r_p)-2L_p .
\]
At other primes the displayed rational norm times 24 is
integral. Comparing numerator and denominator of this
positive rational number gives the following lower on
the leading coefficient of the angular polynomial:
\[
             |\alpha_d|(sR)^d\ge
               \frac{R^d}{\sqrt{24}}
                        \prod_{p\mid s}p^{r_p d/2-L_p}.       \tag{4}
\]

On the circle let \(z=\exp(\mathrm i\theta)\). Multiplying
\(P\) by \(z^d\) gives a degree-\(2d\) complex polynomial
with leading coefficient of magnitude (4) or larger.
If \(I\) has positive length \(w\), take \(2d+1\) angular
quantiles of its length, including its first and last
points. Since the set is closed and length is bounded by
angular distance, the separation between quantiles \(i,j\)
is at least \(|i-j|w/(2d)\). Chord length is at least
\(2/\pi\) times this distance. Lagrange interpolation of
the leading coefficient at those points bounds it by
\[
          \left(\frac{\pi d}w\right)^{2d}
                       \frac{2^{2d}}{(2d)!}
                 \le\left(\frac{\pi\mathrm e}w\right)^{2d}.
\]
Combining with (4) and summing the possible preimages
under all the rotations, the total accessible positive
angle length is at most
\[
 \boxed{\displaystyle
    \pi\mathrm e\,24^{1/(4d)} R^{-1/2}
          \prod_{p\mid s}(r_p+1)p^{-r_p/4+L_p/(2d)} .}       \tag{5}
\]
Thus the estimate controls even the strategy of using one
polynomial to certify several translated angular intervals
at once. A zero-measure set also satisfies (5).

Two useful explicit envelopes follow.

* In the coefficientwise model take every \(L_p=0\) in
  (4) and (5). In the integer-valued model
  \(L_p/(2d)\le p/(p-1)^2\). For \(r_p\ge1,\ p\ge29\)
  the corresponding factor in (5) is at most
  \((2p^{-5/24})^{r_p}<1\). Indeed
  \(p/(p-1)^2\le1/24\) and \(29^5>2^{24}\).
  The smaller split primes are \(5,7,11\), and their
  three extra factors together are at most
  \(385^{1/3}<8\). Thus if every prime has more than
  one admitted orientation, (5) is below
  \(320 R^{-1/2}\), uniformly in \(s\) and \(d\).
* In general \(L_p\le\nu_p(\lfloor5d/2\rfloor!)\)
  since \(2dp/(p-1)\le5d/2\). By (3), the bound
  in (5) is below
  \(40(5d/2)^{5/4}R^{-1/2}\). Any factors from
  fixed orientations here concern integer-valued
  interpolation and are available on the base norm
  as well. This envelope allows them all.

At the affine scale \(N>2^{332981260}\), hence
\(R^{-1/2}<2^{-83245315}\). Even granting \(2^{74}\)
common tests, each of degree at most \(2^{74}\), the
last envelope covers less than \(2^{-83245140}\)
radians in total. This counts only the real regions on
which smallness itself gives the certificate. Other
sources of exact vanishing or a label-dependent way of
locating the actual directions need separate estimates.
There is no priced way here to compute the first unknown
direction or to select a promising translated interval.
This paper argument used no arithmetic runs or training.
