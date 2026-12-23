# How often a wheel row has an integer contribution

## Result · 2026-12-19

For one uniform start of the [386-start wheel](quadratic_line_radius_strip_singular_grid_cmspinoddeiswholewheel.md),
the probability of a nonempty integer row is
\[
                          \boxed{\Pr(S>0)>2^{-14}.}           \tag{1}
\]
The estimate is unconditional. It counts a row containing
any actual integer contribution, including composites and
even multiplicities. It gives no lower bound on odd total
parity or on discovery. It applies to each draw under the
stated law before any stopping decision.

Use \(K=166490646,\ d=111490646,\ D=2^d,\ q=65536\),
the original 3,352-prime wheel \(M\) of bit length 47,693,
\(T'=M2^{K-47693},\ R'=T'/q,\ r=175/1024\).
The pairs \((x_0,y)\) are uniform with \(rT'\le y<T'\),
\(y\) even, \(3\nmid y,\ 0<x_0<R',\ x_0=1\bmod4\),
\(x_0^2=1+2y^2-D\bmod 2D\) and
\((2y^2-x_0^2,M)=1\). Write \(m_i\) for the integer
multiplicity at \(x=x_0+iR'\), \(N=\sum_i m_i\) and
\(S=\sum_i[m_i>0]\). The [integer mean](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelgraph.md)
is \(72319<\mathbb E N<72322\).

Use the uniform law on **all** oriented generators
\(\gamma\in\mathcal O_E\), \(E=\mathbb Q(\sqrt2,\omega)\),
\(\omega^2+\omega+1=0\), representing these points.
Equivalently take each integer contribution twelve times
by the [orientation formula](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md).
Here
\[
 \gamma\bar\gamma=(1+\sqrt2)(x+y\sqrt2),\qquad
 H(\gamma)=2y^2-x^2 ,
\]
with bar relative conjugation over \(F=\mathbb Q(\sqrt2)\).
The real shell, the conditions on \(y\), the orientation
of \(x\), \(H=D-1\bmod 2D\) and \((H,M)=1\) give this
whole generator set. Reduction of \(x\bmod R'\) determines
the unique start. In particular, every represented slot
has \(|x|<\sqrt2 y,\ 3\nmid x\), and \(H\) is prime to
\(6M\). Write \(m=m_i\) at the generator's slot.
The size bias of this law gives the exact identity
\[
 \Pr(S>0)=\mathbb E N\ \mathbb E_\gamma(1/(mS))
 \ \ge\ \frac{\mathbb E N}{\mathbb E_\gamma S}
                  2^{-\mathbb E_\gamma\log_2m}.              \tag{2}
\]
Indeed summing \(1/(mS)\) over the contributions of a
nonempty row gives one. Apply Jensen to the logarithm
of the product and then to \(\log S\).

## First bound using the wheel Euler factors

Let \(\delta\) be the fraction of units of \(\mathcal O_F/M\)
and \(\mathcal D_M\) that of \(\mathcal O_E/M\).
For \(L\) the product of the local conic counts,
the [wheel density](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsign.md)
gives \(\mathcal D_M=\delta L/M^2\) and
\(\mu=q\pi^2(1+r)L/(9M^2)\) with
\(|\mathbb E N-\mu|<2^{-102100}\mu\).
Thus \(72318<\mu<72323\) and the
[wheel product](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheel.md)
\(.182<\delta<.183\) gives \(.155<\mathcal D_M<.158\).
Write \(\delta(\sigma),\mathcal D_M(\sigma)\) for the
same Euler products replacing each inverse ideal norm
by its power \(\sigma\). Their logarithmic derivatives
on \(\sigma\ge1\) are bounded by
\((\log M)/2,\log M\), respectively. In degree \(j\) the
sum of log norms over the primes above the squarefree
wheel is \(j\log M\), and each denominator is at least
four. All unbased logs here are natural.

For \(1\le\sigma\le1+2\cdot10^{-6}\) use
\[
 .623<L_8<.624,\quad .604<L_{-3}<.605,\quad
 1.282<L_{-24}<1.283,\qquad L_a=L(\sigma,\chi_a).
\]
At one these values are respectively
\(\log(1+\sqrt2)/\sqrt2,\ \pi/(3\sqrt3),\ \pi/\sqrt6\).
The first follows by integrating \((1-t^2)/(1+t^4)\)
from zero to one. The other two follow by pairing
opposite residues in the partial fraction formula for
cotangent. For \(-24\) the four positive residues below
12 are \(1,5,7,11\). For the derivative, the summatory
character is bounded by 24 and \((\log t)t^{-\sigma}\)
has total variation at most \(2/e\) on \([1,\infty)\).
Partial summation gives a change below \(36\cdot10^{-6}\).

Take \(Z=2^{52000000}\). The [joint ideal density](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsign.md)
in (2) there, with every tuple retained, divided by its
case of norm one, gives for \(n=\mathrm N\mathfrak a\le Z\)
and \((\mathfrak a,6M)=1\)
\[
 \left|n\Pr_\gamma(\mathfrak a\mid(\gamma))-1\right|
                                      <2^{-102098}.          \tag{3}
\]
At \(\sigma=1+1/\log Z\) we have
\(\mathcal D_M(\sigma)<.16\). Thus for
\(p_*=\mathrm N\mathfrak P,\ t=\log_Z p_*\),
\[
 \sum_{\mathfrak P\nmid 6M}\frac{\exp(-t)}{p_*}
 \le \log\zeta_E^{(6M)}(\sigma)
 <\log\!\big(.751\cdot.889\cdot.16\cdot(1+\log Z)
                 \cdot.624\cdot.605\cdot1.283\big)<14.5 .
\]
This uses \(\zeta_E=\zeta L_8L_{-3}L_{-24}\) with one
prime of norm four above two and one of norm nine above
three. The wheel includes every rational prime from five
through 1,024. Repeated powers have reference sum
\[
 \sum_{\mathfrak P\nmid6M}\sum_{k\ge2}p_*^{-k}
 \le4\sum_{j>1024}\frac1{j(j-1)}<.004 .
\]

For clarity, apply the [logarithmic multiplicity bound](quadratic_line_radius_strip_singular_grid_cmspinoddeisgridmass.md)
with this smaller \(Z\). The relative ideal count at a
represented slot is \(2m\), giving
\(\log_2m\le-1+\sum_{\mathfrak P}\log_2(1+e_{\mathfrak P})\)
for \(e_{\mathfrak P}=v_{\mathfrak P}((\gamma))\).
Charge \(e_{\mathfrak P}t\) per prime, totaling
\(\log_Z H<(2K+1)/52000000<6.404\).
For \(t\ge1\) this covers the term. For \(1/2\le t<1\)
and positive exponent the remainder is bounded by
\(\max(1-t,\log_2 3-2t)\le\exp(-t)\), since the
increments after exponent two are smaller than \(1/2\).
For \(t<1/2\) charge \(\exp(-t)\) for presence and
one for each further power. Apply (3) to these events.
For a prime below \(\sqrt Z\) the last power through \(Z\)
has norm at least \(Z^{2/3}\). By a union bound over at
most \(4\sqrt Z\) primes, even multiplying by \(2K+1\)
for all possible missed powers leaves error below
\(2^{-8000000}\). Therefore
\[
 \mathbb E_\gamma\log_2m
 \le-1+6.404+(1+2^{-102098})(14.5+.004)+2^{-8000000}
 <20.                                                       \tag{4}
\]
The pointwise slot ceiling is
\(S\le(4\sqrt2/3)q\,y/T'+2<1.886q\). Indeed the open
interval has length \(2\sqrt2 q\,y/T'\) in index units
and one class modulo three is forbidden. This and (2)
already give \(\Pr(S>0)>2^{-21}\).

## Sieving companions of a represented point

For a fixed nonzero integer \(h\) with \(|h|<3q\), let
\(A_h\) be the probability under the generator law of
\[
          |x+hR'|<\sqrt2 y,\qquad 3\nmid x+hR'.               \tag{5}
\]
Every other occupied position has such a gap. We show
that the probability it is occupied is at most
\(A_h/112+2^{-239000}\). There is no estimate for
prime pairs in this argument.

Use rational primes \(p>65536,\ p\nmid h\), split in
\(F\) and inert at both components in \(E/F\). These
are the classes \(17,23\bmod24\). In each component
of \(\mathcal O_F/p^2\) the shifted relative norm is
\[
               \gamma\bar\gamma+(1+\sqrt2)hR'.
\]
If this has valuation exactly one, the shifted position
has no representation: a relative norm at an unramified
inert prime has even valuation. The specified unshifted
value modulo \(p\) is nonzero. In that component the
norm map on \(\mathbb F_{p^2}\) gives \(p+1\) preimages
of this value out of \(p^2\). Among its lifts the next
norm digit is uniform by the nonzero trace derivative.
Thus the forbidden fraction per component is
\(v_p=(p+1)(1-1/p)/p^2=1/p-1/p^3\). The two components
are independent in the complete residue count. The
fraction forbidden in at least one is
\[
             g(p)=1-(1-v_p)^2,\qquad
             \frac{g(p)}{1-g(p)}\ge 2/p,\quad g(p)<2/p.
\]
Extend \(g\) multiplicatively to squarefree products of
these primes.

### Joint count on the physical shell

Put \(Y=2^{3000000}\). For every such squarefree
\(a\le Y^2\), let \(B_h(a)\) be the probability of (5)
and of the forbidden event at every prime of \(a\).
Then
\[
                  |B_h(a)-A_hg(a)|<2^{-240000}g(a).         \tag{6}
\]
Here the auxiliary congruences are on generators modulo
\(a^2\). The following checks the level with this square
included. Use the [whole-shell cube calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeisgridmass.md)
at ideal norm one, with \(B_0=2^{55745324}\),
\(P_0=D/B_0,\ R_0=2^{14000000}\). Tile in integral
generator coordinates by cubes of side \(m_0B_0R_0\)
with \(m_0=3Ma^2<2^{12047695}\). Fix any allowed class
modulo \(m_0\) and sum all dyadic low classes. In the
earlier proof this replaces the multiplier \(3j\) by
\(m_0j\) in the Fourier estimate. Multiplication by
the odd \(m_0\) permutes the odd numerators at every
reduced conductor. The trace matrix still gives at
most 32 preimages and the same interval bounds, with
the \(3B_0^3/4\) admissible low dyadic classes per odd
class. Hence the relative error per full cube is below
\[
 \frac{128}{3}\frac{B_0}{R_0^4}
    \sum_{\substack{Q\mid P_0\\Q>R_0}}(3+\log Q)^4
 <2^{-254540}.
\]
The estimate holds per odd class so it also holds for
their union. At three include both conditions on \(x\)
and \(x+hR'\). At the wheel the same allowed classes
work at both slots since \(M\mid R'\). The additional
odd proportion is exactly \(g(a)\) by CRT.

The diameter in \(\sqrt{y/T'}\) is bounded by
\(e_0=16m_0B_0R_0/\sqrt{T'}<2^{-1452200}\).
Near the shell the two normalized outputs change by
at most \(16e_0\) by the [embedding formulas](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelsign.md).
The projected volume is constant in \(dx\,dy\) on
\(|x|<\sqrt2 y\). The two height boundaries and the
two translated straight edges in (5) therefore cost
less than \(2^{12}e_0\) of the whole shell, uniformly
in \(h\). For example each translated edge needs a
strip of half-width at most \(40e_0\) in normalized
horizontal coordinate and height at most two. The
whole normalized cone slice has area
\(\sqrt2(1-r^2)>1\). Bound cut cubes by the full
permitted local population, retaining the factor
\(g(a)\). Comparing with \(a=1\) and dividing by the
full generator count gives (6), with ample slack.

### Lower bound for the sieve denominator

The [Selberg square](quadratic_line_radius_strip_singular_grid_cmbulk.md)
at level \(Y\) uses squarefree weights of absolute value
at most one. Its main upper is \(A_h/G\), where
\[
 G=\sum_{a\le Y}\prod_{p\mid a}\frac{g(p)}{1-g(p)}
   \ \ge\ \sum_{a\le Y}\frac{2^{\omega(a)}}a .
\]
Both sums use only squarefree products of the chosen
primes, including one. Each lcm in the square has at
most \(3^{\omega(a)}\) assignments, so the total error
from (6) is below
\(2^{-240000}(1+2\log Y)^6<2^{-239000}\) by the
six-factor harmonic bound.

Write \(P(u)=\prod_p(1+2p^{-1-u})\) over these primes.
For \(0<u\le2\cdot10^{-6}\), put \(\sigma=1+u\).
At all primes away from \(6M\) the ratio
\(\zeta_F(\sigma)/\sqrt{\zeta_E(\sigma)}\)
has local factor one except at the selected splitting
type, where it is \((1+p^{-\sigma})/(1-p^{-\sigma})\).
Indeed a prime inert in \(F\) has degree two and
splits in the relative extension, and a split relative
place contributes one to the ratio. Removing the
primes over \(6M\) leaves
\[
 C(\sigma)\sqrt{\frac{\zeta(\sigma)L_8}{L_{-3}L_{-24}}},
 \quad
 C(\sigma)=
 \frac{(1-2^{-\sigma})(1-9^{-\sigma})\delta(\sigma)}
 {\sqrt{(1-4^{-\sigma})(1-9^{-\sigma})\mathcal D_M(\sigma)}}.
\]
The earlier derivative bounds give
\(.182<\delta(\sigma)<.19,\ .155<\mathcal D_M(\sigma)<.17\),
hence \(.23<C(\sigma)<.27\).
At most one prime above 65,536 divides \(h\), costing
a factor greater than .99996 on removal. Replacing
\((1+t)/(1-t)\) by \(1+2t\) costs a factor
\(1-2t^2/(1+t)\). Their product exceeds
\(1-2\sum_{j>65536}j^{-2}>.99996\).
Using the displayed \(L\)-bounds and
\(1/u\le\zeta(1+u)\le1+1/u\) gives
\[
                .204/\sqrt u<P(u)<.247/\sqrt u .
\]
Finally take \(u=4/\log Y<2\cdot10^{-6}\).
Since \([a\le Y]\ge a^{-u}-Y^{-u/2}a^{-u/2}\),
\[
 G\ge P(u)-e^{-2}P(u/2)
   >720\big(.204-.136\cdot1.415\cdot.247\big)>112.
\]
This proves the asserted companion upper.

Summing (5) over nonzero gaps uses the same pointwise
slot ceiling as before. No independence of slots is
required. Thus
\[
  \mathbb E_\gamma S
  \le 1+1.886q/112+6q\,2^{-239000}<1105.
\]
Substituting this and (4) in (2), together with
\(72319>64\cdot1105\), proves (1).

For the [matched-radius profile](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelradiusjoint.md),
subtract at most \(2^{-54999460}\) for repetitions to
obtain a nonzero binary profile on one draw. This uses
the full integer row before combining the radii into
one parity. The bounds here are paper estimates. They
do not evaluate that parity or price a search algorithm.
