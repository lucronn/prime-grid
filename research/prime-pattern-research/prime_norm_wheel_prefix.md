# A uniform count over full-wheel anchor intervals

## Scope and estimates

Use the [full wheel and anchor law](prime_norm_budget.md) with
the [two-band guards](prime_scalar_bands.md). Fix a legal slope
\(s\) and a slot \(0\le i<\ell=2^{21}-1\). Put
\[
 \begin{gathered}
 k=166096420,\quad X=2^{2k},\quad K=2^{k+400},\quad
 2^{k-457}\le m<2^{k-456},\\
 G=m/96=Th,\quad T=2^p,\quad p=111070067,\quad h=W/3 .
 \end{gathered}
\]
Here \(h\) is odd, squarefree and coprime to three.
The raw labels are \(N(a)=A_0+is+ma\), \(0\le a<K\).
Each is \(31\bmod96\) and a unit at every prime of \(m\).
Write \(r_+(N)\) for the integer number of positive pairs
\(4x^2+3y^2=N\), with every multiplicity. For any consecutive
interval \(I=[a_0,a_0+D)\subseteq[0,K)\) of integer indices,
\[
 \begin{aligned}
 \mu&=\frac{\pi}{2\sqrt3}\prod_{q\mid h,\ q\ {\rm prime}}
                       (1-\chi_{-3}(q)/q),\\
 \left|\sum_{a\in I}r_+(N(a))-\mu D\right|
     &<G\,2^{-27767000}.                                    \tag{1}
 \end{aligned}
\]
This includes the full \(G\)-index block, every prefix and the
final partial block. For \(D\le G\) we also obtain
\[
 \left|\sum_{\substack{a\in I\\a\ {\rm passes}}}r_+(N(a))
                 -\mu\eta_s D\right|<G\,2^{-7599990},\qquad
 \eta_s=\prod_{q\ {\rm guard}}(1-r_q/q),                       \tag{2}
\]
where \(r_q\in\{1,2\}\) counts the distinct forbidden raw
index classes at \(q\) for this slope. Neither estimate uses
a hypothesis on the distribution of primes. Below we also
give an absolute error for intersections of two translated
annuli with specified coordinate lifts at the guard primes.

## The signed base conic

Choose signs so that \(x=1\bmod4,\ y=3\bmod16\), with
\(3\nmid x\). For \(31\bmod96\) this chooses exactly one
signed point for each positive pair. Indeed the congruences
modulo eight and three force \(x,y\) odd and \(3\nmid x\).
Thus \(4x^2=4\bmod96\), and \(y^2=9\bmod32\) gives
\(y=\pm3\bmod16\). The two axes contribute no points.
Introduce the physical coordinates
\[
 u=\frac{x}{12G},\qquad v=\frac{y}{16G},\qquad
 Q(u,v)=6u^2+8v^2=\frac{4x^2+3y^2}{mG}.
\]
The interval \(I\) gives the half-open annulus
\[
       \Omega_I=\{(u,v):N(a_0)/(mG)\le Q(u,v)
                               <N(a_0)/(mG)+D/G\}.            \tag{3}
\]
Together with \(4x^2+3y^2=N(0)\bmod m\) this region selects
precisely the required raw points. Its area is
\(\pi D/(4\sqrt3 G)\). The same formula for an empty interval
uses area zero.

First impose only the odd base and the sign conventions. The
choices \(\theta=(\xi\bmod12h,\eta\bmod16h)\) satisfy
\[
 \xi=1\bmod4,\quad 3\nmid\xi,\quad \eta=3\bmod16,\quad
              4\xi^2+3\eta^2=N(0)\bmod h .
\]
There are two choices of \(\xi\bmod3\). For each prime
\(q\mid h\) there are \(q-\chi_{-3}(q)\) points, by the
[binary norm count](prime_cache_edges.md) at a unit target.
This includes the cases \(\xi=0\) or \(\eta=0\bmod q\).
Thus the number of base choices is
\[
   R_0/T=2\prod_{q\mid h,\ q\ {\rm prime}}(q-\chi_{-3}(q)),
   \qquad R_0=2G\frac{2\sqrt3}{\pi}\mu<3G .                  \tag{4}
\]
Here \(\mu<1.174727\) from the [signed product bound](prime_norm_budget.md).
The remaining dyadic condition will give exactly \(T\) pairs
per \(\theta\) in every unit square of the integer grid.

### Adding prescribed guard lifts

For a squarefree divisor \(z\mid h\), consider any pair of
coordinate residues modulo \(z^2\) compatible with \(\theta\)
modulo \(z\). There are \(z^2\) such pairs before further
restrictions. Since \((12h,z^2)=(16h,z^2)=z\), one pair
fixes unique representatives \(0\le\xi'<12hz,\ 0\le\eta'<16hz\)
subject to the original classes and the new residues.
Use \(z=1\) for the unrestricted base. All points in this
class have
\[
                 x=\xi'+12hz n,\qquad y=\eta'+16hz t .
\]
Let \(e(x)=(x^2-1)/24,\ f(y)=(y^2-9)/32\) and
\(\rho=(N(0)-31)/96\). The integer \(e(\xi')+f(\eta')-\rho\)
is divisible by \(h\). The full congruence modulo \(m\)
becomes
\[
 \xi'n+6hz n^2+\eta't+8hz t^2=c\bmod T,\quad
 c=-z^{-1}\frac{e(\xi')+f(\eta')-\rho}{h}\bmod T .           \tag{5}
\]
Each of the two quadratic maps in (5) permutes every dyadic
quotient since a difference of values is the parameter
difference times an odd number. Consequently for each
\(n\bmod T\) there is one \(t\bmod T\), and conversely.
In any grid square of side \(z\) in the physical \(u,v\)
coordinates there are exactly \(T\) such points. After
rescaling this square to \([0,1)^2\), they are
\[
      ((n+\xi'/(12hz))/T,\ (t+\eta'/(16hz))/T),
                           \qquad 0\le n,t<T .
\]
All grid squares use the same permutation. These formulas
preserve the original scaling of the real annuli as \(z\)
varies.

## Discrepancy of the dyadic permutation

Write \(K_0=2^{\lfloor p/2\rfloor}\), \(L=T/K_0\) so
\(K_0\mid L\). Split \(n=n_0+Lj,\ t=t_0+Lr\) with
\(0\le n_0,t_0<L\). For each \(n_0\), (5) fixes \(t_0\)
modulo \(L\) and then gives one affine line
\[
       x_0 j+y_0 r=c_0\bmod K_0,\qquad
       x_0=\xi'+12hz n_0,\quad y_0=\eta'+16hz t_0 .          \tag{6}
\]
The constant \(c_0\) is the exact residual of (5) divided
by \(L\). Both coefficients are odd. Quadratic terms in
the increments vanish since \(T\mid L^2\). In addition
\[
                     4x_0^2+3y_0^2=N(0)\bmod K_0,           \tag{7}
\]
as the low congruence already holds modulo \(L\) in (5).

Let \(F(a,b)\) be the mean of
\(\exp(2\pi\mathrm i(an+bt)/T)\) over the \(T\) points.
If exactly one frequency vanishes modulo \(T\), then \(F=0\)
by the permutation property. For two nonzero frequencies
use \(g=(a,b,K_0)\). The mean over the line (6) vanishes
unless \(a y_0-b x_0=0\bmod K_0\). If \(g<K_0\), divide
this relation by \(g\). For a surviving line, both reduced
coefficients must be odd. With
\(c_1=(b/g)(a/g)^{-1}\bmod K_0/g\), equation (7) forces
\[
                     (4+3c_1^2)x_0^2=N(0)\bmod K_0/g .
\]
The multiplier and target are odd, so there are at most four
possible roots, including at the smallest moduli. The step of
\(x_0\) in \(n_0\) has two-adic valuation two. Since \(K_0/g\)
divides \(L\), the fraction of possible \(n_0\)'s is at most
\(16g/K_0\). For \(g=K_0\) use the trivial bound. In all cases
\[
                          |F(a,b)|\le 16g/K_0 .              \tag{8}
\]
This is uniform in the odd base choices, the lifts and the
constant term of the permutation.

Use centered integer frequencies of magnitude at most \(T/2\).
For an interval in either normalized coordinate its sampled
indicator has normalized Fourier coefficients at nonzero
frequency \(a\) of magnitude at most \(1/(2|a|)\), by the
geometric sum. Its mean differs from its length by at most
\(1/T\), including either convention at each endpoint.
In the rectangle expansion the two axial sums vanish.
The remaining sum is bounded using
\[
 \sum_{1\le a,b\le T/2}\frac{(a,b,K_0)}{ab}
 \le \sum_{j\ge0}2^j
       \left(\sum_{\substack{1\le a\le T/2\\2^j\mid a}}\frac1a\right)^2
 \le 2(1+\log T)^2 .
\]
The four choices of signs cancel the factor four from the
two interval bounds. Thus for every axis-parallel rectangle,
the fraction of points differs from its normalized area by
at most
\[
 \delta=\frac2T+\frac{32(1+\log T)^2}{K_0}
                  < 2^{-55534973}.                          \tag{9}
\]
Here \(\log\) is natural, \(1+\log T<2^{27}\), and
\(K_0=2^{55535033}\). The same estimate holds for degenerate
intervals consisting of a single included endpoint.

## Two translated annuli and a coordinate predicate

Let \(\Omega\) be one region (3), or the intersection of two
such annuli translated in the physical plane. For example,
to test a point and its translate by \((j,t)\) in the same
annulus, take \(\Omega=\Omega_I\cap(\Omega_I-(j,t))\).
The corresponding signed coordinate increments are
\(12Gj,16Gt\). The following estimate holds for shifts of
magnitude below \(2^{465}\) in either coordinate, and the
boundary count is independent of the centers.

For each \(\theta\), give the compatible residue pairs \(c'\)
modulo \(z^2\) weights \(w_{\theta,c'}\) of absolute value
at most one. These may be zero and can depend on the fixed
shifts. Let \(S(\Omega,w)\) be the sum of these weights over
all base points in \(\Omega\) satisfying (5). Then
\[
 \boxed{\displaystyle
 \left|S(\Omega,w)-\frac{T\,{\rm area}(\Omega)}{z^2}
                         \sum_{\theta,c'}w_{\theta,c'}\right|
 < T\,2^{-27767010}\sum_{\theta,c'}|w_{\theta,c'}| }         \tag{10}
\]
when some weight is nonzero, with exact zero otherwise.
In particular the absolute error is below \(G\,2^{-27765000}\)
for \(z\le2^{1000}\), by (4). A prescribed pair in a single
base choice costs at most \(T\,2^{-27767010}\) in absolute
error. One can also impose conditions on the translated
coordinates modulo \(z^2\) using the same weights.

### Proof of the boundary error

Every squared radius parameter in (3) is at most \(X/(mG)\)
by the [label endpoint](prime_row_shared.md) including the
extra step \(m\). Both semiaxes are at most
\(\sqrt{X/(6mG)}=4\cdot 2^k/m\le2^{459}\).
Each of the at most four ellipses splits into four monotone
quadrant arcs. On the side-\(z\) grid, each arc meets at most
\(2(2^{459}+1)\) grid lines, counting vertical and horizontal
lines separately. With endpoints included, mark at most
\(2^{460}+4\) points along the arc. Between consecutive
points it lies in one grid square and each mark belongs to
at most four closures. Hence each arc touches fewer than
\(2^{463}\) squares and fewer than \(2^{467}\) squares
meet any boundary. Zero radii are covered by the same bound.
All other tiles contribute their exact area fraction.

Rescale a boundary tile to the unit square. The open interior
of each ellipse has a vertical section between two graphs,
obtained by taking the center ordinate plus or minus the
square root of the positive part of a concave quadratic.
Where the two values agree, the open section is empty.
Each graph, clipped to \([0,1]\) for measuring variation,
has total variation at most two since it has at most two
monotone pieces.

Use \(Z=2^{27767486}\) vertical strips of equal width. On
each strip bracket every open section by its threshold
extrema over that strip, intersecting the resulting intervals
with the tile. Take the outer ellipses with upper brackets
and the inner holes with lower brackets for the upper set,
and reverse them for the lower set. These choices preserve
the half-open radial convention in (3). Endpoint inclusion
can be handled before clipping the thresholds to the tile.
Each bracket in a strip is an interval with at most two
intervals removed, so it uses at most three rectangles.
The area gap is bounded by the sum of variations of the
at most eight graphs times \(1/Z\), hence at most \(16/Z\).
The normalized count error is therefore at most
\[
                      3Z\delta+16/Z<2^{-27767481}.
\]
Multiplying by \(T\) and the boundary tile count proves
(10) for one pair of coordinate residues. Summing the
absolute errors with their weights gives the stated result.
The strips serve only to prove the error bound.

## Applying the estimate to raw and guarded prefixes

Use \(z=1\) with all weights equal to one. Multiplying
\({\rm area}(\Omega_I)\) by \(R_0\) gives \(\mu D\),
and (10) proves (1). The derivation retains the ordinary
radial endpoints, including a last block with \(D<G\).

For guard conditioning, one intersection of forbidden index
classes at distinct primes of product \(z\) fixes
\(a=c_2\bmod z\). Within the base conic this is precisely
\[
              4x^2+3y^2=N(0)+m c_2\bmod z^2 .
\]
Indeed \(m\) contains each guard prime once. For each
\(q\mid z\) this requires one linear equation modulo \(q\)
on the two coordinate lifts, with coefficients \(8x,6y\)
modulo \(q\). The unit base value at \(q\ge5\) ensures
at least one coefficient is a unit. There are exactly
\(q\) allowed lifts, even at a zero coordinate modulo \(q\).
CRT gives exactly \(z\) compatible pairs for each \(\theta\).
The intersection therefore contributes
\[
              \frac{\mu D}{z}\ \pm\ Gz\,2^{-27767000}.       \tag{11}
\]
This application uses the general (10), which has no upper
restriction on \(z\mid h\).

Merge coincident failures at a prime and omit incompatible
intersections. The guard census gives \(q<2^{27}\) at every
guard and \(\sum_q r_q/q<.22\). Apply Bonferroni to the
nonnegative counts through orders \(j_*-1,j_*\) with
\(j_*=400000\). Either partial sum has at most
\((1+2\ell)^{j_*}<2^{22j_*}\) terms, each using
\(z<2^{27j_*}\). The combined error from (11) is below
\(G\,2^{-8167000}\). The corresponding truncated densities
bracket \(\eta_s\) within
\[
       .22^{j_*}/j_*!<2^{-7600000},
\]
using \(j_*!\ge(j_*/{\rm e})^{j_*}>2^{17j_*}\).
For \(D\le G\), \(\mu<1.174727\) gives (2).
The intersection sums are used in the proof. The estimate
itself needs only the two finite products and \(D\).

## What this gives for descent

For the physical constants,
\(\mu\ge(\pi/(2\sqrt3))\,3\varphi(m)/m>1/16\) by the
[wheel census](prime_shared_inverse.md), and
\(\eta_s\ge1-\sum r_q/q>3/4\). Consequently every raw
interval of length at least \(G\,2^{-27766995}\) has
positive count at each slot. For passing anchors the same
conclusion holds for every length between
\(G\,2^{-7599984}\) and \(G\). These estimates are uniform
over the start, the slot and the legal slope. To sum over
all slots one can multiply the main term and error by \(\ell\).

The main terms can be enclosed using rational local products
and a directed approximation to \(\pi/(2\sqrt3)\), with any
rounding error added separately. Their use does not require
listing the base conic. The raw error budget in (1) is still
of order \(2^{138328957}\) in absolute units. It cannot
certify a count at a single requested lift or recover a
parity. An interval search relying solely on zero counts
will keep both children throughout the long initial range
above. Exact selection of a prescribed lift, including its
guard and slot information, remains open.
