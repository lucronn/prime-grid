# Actual nonzero ordinary terms on the signed progression

## Paper test · 2026-12-19

The [square-class bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryfold.md) leaves open how
many surviving ordinary coefficients are one. For a center
\(n=LN\) ask for **prime** residuals \(n-24J^2s^2\).
Every such residual has ordinary bit one. Require a bound
on exceptional centers small enough for transfer to the
very sparse dyadic progression of the [physical pool](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md).
A density estimate over all positive integers can lose too
much on that progression. Avoid any independence assumption
on primality of neighboring addresses.

Write
\[
 \begin{gathered}
 K=166490646,\quad d=111490646,\quad T=2^K,\quad X=T^2,\quad
 D=2^d,\quad H=2^{24}X,\quad Y=2^{K-85},\\
 P=2^{d+2000000},\qquad R=2^{d+1000000},\qquad
 z=2^{1000000}.
 \end{gathered}
\]
Here \(D\) is the common dyadic modulus. The letters \(P,R\)
in this note are auxiliary arc cutoffs. Let \(J\) be any
fixed power of two from one through 1,024 and \(B=24J^2\).
Fix any one residue modulo \(D\).

**Conditional bound.** Assume Dirichlet GRH. Among integers
\[
        X/2^{133}<n<H,\qquad n=7\bmod24
\]
in the fixed residue, fewer than \(2^{2K-d-500000}\) fail
to have more than \(2^{K-220}\) distinct primes of the form
\[
             n-Bs^2,\qquad 0<s<Y,\quad s\ {\rm odd}.          \tag{1}
\]
Every residual here exceeds \((1-2^{-12})n\), since
\(BY^2<2^{-145}X\). The estimates are deliberately loose
to keep all margins explicit. They are for a fixed modulus
and size, with no unspecified asymptotic threshold.

For \(L=1\bmod24,\ L<2^{23}\) the centers from retained
norms have \(n=-L\bmod D\). For fixed \(L\) each exceptional
center costs at most one integer norm, before counting its
multiplicity in the real norm sampler. The upper is uniform
in the residue and \(J\), so the union over all these scales
and all eleven \(J\)'s costs a factor below \(2^{27}\).
The projection (1) used in this estimate is only part of
the [Laurent sum](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarylaurent.md). Reading the parity
of a very large odd or even population is a separate problem.

## The additive coefficient and minor arcs

Let \(e(x)=\exp(2\pi i x)\). On the unit circle put
\[
  S(\alpha)=\sum_{p\le H}\log p\, e(p\alpha),\qquad
  W(\alpha)=\sum_{\substack{0<s<Y\\s\ {\rm odd}}} e(Bs^2\alpha).
\]
The coefficient of \(e(n\alpha)\) in \(SW\) is the sum of
\(\log p\) for (1). Use actual primes. At reduced \(a/q\),
\(1\le q\le P\), take the major interval
\[
           |\beta|=|\alpha-a/q|\le P/(qX).
\]
These are disjoint since \(2P^2<X\). Include \(0/1\) and
wrap its interval at zero. On the complement Dirichlet
approximation with integer bound \(X/P\) gives \(P<q\le X/P\)
and \(|\alpha-a/q|\le P/(qX)\le1/q^2\).

On this complement \(|W|^2\le 2^{44} X/P\). Indeed, writing
\(s=2r+1\) and differencing once, with \(M=Y/2\), gives
\[
 |W|^2\le M+2\sum_{h=1}^{M-1}
         \min\big(M,1/(2\|8Bh\alpha\|)\big),
\]
where zero distance uses \(M\). Enlarge to all positive
indices through \(8BM<T\). In each block of length
\(\lfloor q/2\rfloor\) the points are separated on the
circle by at least \(1/(2q)\), by comparison to \(a/q\).
Summing the nearest distances on either side of zero
costs at most \(4M+4q(1+\log q)\) per block. There are
at most \(1+3T/q\) blocks. This proves the bound with
room since \(T\le X/P,\ T^2/q\le X/P,\ q\le X/P\).

By Parseval, \(\int |S|^2\le H\log^2 H<2^{82} X\).
Thus the sum of squared minor-arc coefficient errors over
all integers is at most \(2^{126}X^2/P\). Fewer than
\(2^{430}X/P\) coefficients can have absolute error
at least \(2^{-150}T\).

## Major intervals and the GRH input

Define
\[
 \begin{aligned}
 V(\beta)&=\int_0^H e(\beta x)\,dx,\qquad
 I(\beta)=\tfrac12\int_0^Y e(B\beta t^2)\,dt,\qquad v=X|\beta|,\\
 G(a,q)&=\frac1q\sum_{r\bmod q} e\big(aB(2r+1)^2/q\big).
 \end{aligned}
\]
Use the bounds
\[
 |V|\le2^{25}X/(1+v),\qquad |I|\le4T/\sqrt{1+v},\qquad
 |G|\le\sqrt{8B/q}.
\]
For \(I\), split at \(1/\sqrt{B|\beta|}\) and integrate by
parts beyond that point when it lies inside the interval.
For \(G\), square the complete sum in absolute value and
difference. The inner linear sum vanishes unless \(q\mid8Bh\);
there are at most \(8B\) such residues of \(h\). Counting a
periodic sequence of the odd \(s\)'s against its mean costs
at most \(2q\) at each endpoint. Partial summation therefore
gives
\[
 W(a/q+\beta)=G(a,q) I(\beta)+O_{\rm abs}(2^8 q(1+v)),
                                                                  \tag{2}
\]
where \(O_{\rm abs}(u)\) means absolute value at most \(u\).
In particular, since \(q(1+v)\le 2P\) and
\(\log_2(P^{3/2}/T)=3745323\),
\[
                 |W|\le 2^{4000000}\frac T{\sqrt{q(1+v)}}.   \tag{3}
\]

For each residue \(r\bmod q\) the log-weighted prime count
through any \(y\le H\) differs from
\([ (r,q)=1]\,y/\varphi(q)\) by less than \(2^{90}T\).
Indeed apply the [explicit cyclotomic GRH estimate](quadratic_line_radius_strip_grh.md)
using [equation (39)](https://arxiv.org/pdf/2301.13457v2#page=24).
For \(2\le y\le H,\ q\le P\), its unweighted error is
bounded by
\[
 \sqrt y\left[\frac{\log y}{8\pi}+\frac1{4\pi}
  +\frac6{\log y}+\left(\frac1{2\pi}+\frac3{\log y}\right)
                         \log q\right]<2^{36}\sqrt H.
\]
The cyclotomic degree is \(\varphi(q)\) and the log
discriminant divided by that degree is at most \(\log q\).
The estimate includes the trivial field. Partial summation
against \(\log y\) costs at most \(2\log H\) and a bounded
endpoint at two. For a nonunit residue the possible prime
divides \(q\), so even their total log weight is at most
\(\log q\). This proves the claim, also for \(y<2\).
One more partial summation against \(e(\beta y)\) costs
at most \(1+2\pi H|\beta|\le2^{27}(1+v)\).

Take the finite Fourier transform over residues \(r\bmod q\).
The transform of their unit indicator at a reduced numerator
is \(\mu(q)\). Orthogonality over **all** numerators, then
restriction to reduced ones, gives
\[
 \sum_{(a,q)=1}
  \left|S(a/q+\beta)-\frac{\mu(q)}{\varphi(q)}V(\beta)\right|^2
       \le 2^{260} X q^2 (1+v)^2.                            \tag{4}
\]
The sum is over a single residue system. This use of a
second moment avoids summing the worst errors over all
residues in each individual additive twist.

Only keep the main term of \(S\) when \(q\le R\). For
\(R<q\le P\), \(q^{3/2}>T\) and
\[
 q/\varphi(q)\le\zeta(2)\sum_{b\mid q}1/b
                  \le 2(1+\log q)<2^{30}.
\]
Hence \(|V|/\varphi(q)\le 2^{55}T\sqrt q\) there. Dropping
this main term in (4) is valid on increasing \(2^{260}\)
to \(2^{264}\). On each major interval set
\[
 E(\alpha)= S(\alpha) W(\alpha)-
 [q\le R]\frac{\mu(q)}{\varphi(q)} G(a,q)V(\beta)I(\beta).
\]
Using (3) on the prime error and (2) on the remaining
product with the main term yields
\[
          \sum_{(a,q)=1}|E(a/q+\beta)|^2
               \le 2^{8000500} X^2 q(1+v).                  \tag{5}
\]
In the second product the \(1+v\) cancels against the
decay of \(V\), leaving at most \(2^{63}X\) per numerator.

## Projection onto the dyadic progression

Split the arcs by \(Q\le q<2Q\) for dyadic \(Q\) and
\(j=\nu_2(q)\), retaining \(q\le P\). Denote their union
in such a block by \(\mathcal B\). Integrate (5) using
\(|\beta|\le P/(qX)\) and \(P/q\ge1\), then sum over the
at most \(2Q/2^j\) denominators. This gives
\[
          \int_{\mathcal B}|E|^2
                \le 2^{8000520} XP^2/2^j.                   \tag{6}
\]
For any trigonometric polynomial \(Z\) supported at integers
in one fixed residue modulo \(D\), \(|Z|^2\) has period \(1/D\).
For \(j\le d\) project the arc centers by multiplication by
\(D\) modulo one. Their reduced denominators become \(q/2^j\).
A projected center has multiplicity at most \(2^j\), since
the odd denominator fixes \(q\) and the reduced numerator
fixes its odd residue. Distinct centers are separated by at
least \(2^{2j}/(4Q^2)\). Each projected radius is at most
\(DP/(QX)<1/2\). Thus the number of intervals over any point
is at most \(2^j(1+8DPQ/(2^{2j}X))\). Changing variables to
the projected circle gives
\[
 \int_{\mathcal B}|Z|^2
       \le\left(\frac{2^j}{D}+\frac{8PQ}{2^j X}\right)
                   \int_0^1 |Z|^2 .                         \tag{7}
\]
For \(j>d\) use simply the full integral. Combining (6)
and (7) with Cauchy's inequality bounds the squared norm
of the coefficient functional on this progression by
\[
             2^{8000524} XP^2 (1/D+P^2/X)
\]
per block. This also covers \(j>d\), by the \(2^{-j}\)
in (6). The saving for the odd part of each denominator
is important at the specified \(D\). The projected
intervals need not be disjoint.

There are fewer than \(2^{55}\) blocks. Sum their functional
norms before squaring. By duality, the sum of squared major
error coefficients on the fixed progression is bounded by
\(2^{8001000} XP^2(1/D+P^2/X)\). Thus the number with
absolute error at least \(2^{-150}T\) is at most
\[
             2^{8001300}(P^2/D+P^4/X)<2^{129000000}.         \tag{8}
\]

## Singular integral and local coefficients

For \(q\le R\) extend the main integral in \(\beta\) to the
whole real line. The cost before the arithmetic factor is
at most
\[
 \int_{|\beta|>P/(qX)} |V I|\,d\beta
          \le 2^{30}T\sqrt{q/P}\le2^{30-500000}T .
\]
By Fourier inversion the complete integral against
\(e(-n\beta)\) equals \(Y/2\), since \(0<n-Bt^2<H\) for
all \(0\le t\le Y\). Inversion is at a point of continuity
of the convolution and the displayed decay is integrable.
For each denominator the integral is the same for every
numerator, so sum the arithmetic factor first. It is
\[
 C_q(n)=\frac{\mu(q)}{\varphi(q)}
    \sum_{(a,q)=1}G(a,q)e(-na/q).
\]
Equivalently the sum is the average over \(r\bmod q\) of
the Ramanujan sum at \(B(2r+1)^2-n\). This proves
multiplicativity by CRT, and for primes gives
\[
 C_p(n)=
 \begin{cases}
 1/(p-1),&p=2,3,\\
 -\left(\dfrac{Bn}{p}\right)/(p-1),&p>3 .
 \end{cases}
\]
Here the symbol is zero at \(p\mid n\). At two and three
use \(p\mid B,\ p\nmid n\). Thus \(|C_q(n)|\le1/\varphi(q)\)
and \(C_q(n)=0\) for nonsquarefree \(q\). Summing the
extension errors costs below \(2^{-150}T\), since
\(\sum_{q\le R}1/\varphi(q)<2^{60}\). It remains to lower
bound \(\sum_{q\le R}C_q(n)\).

## A short-prime product and the remaining moduli

By the [elementary reciprocal-prime bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough.md),
\[
 \sum_{p\le z}\frac1{p-1}
 \le\log(1+\log z)+3<17 ,
\]
where the additional one bounds \(\sum_{p}1/(p(p-1))\).
Consequently \(\prod_{p\le z}(1+C_p(n))>2^{-33}\), using
\(-\log(1-t)\le4t/3\) for \(0\le t\le1/4\) at primes above
three. A squarefree product of primes \(\le z\) that exceeds
\(R\) must have at least 112 factors. The total absolute
mass of these missing products is bounded by
\(\sum_{k\ge112}17^k/k!<2^{-120}\), using
\(112!\ge(112/e)^{112}\) and the geometric tail.

For the remaining terms \(q\le R\) having some prime
factor above \(z\), write \(q=br,\ b\mid6,\ (r,6)=1\).
Collect the at most four possible \(b\)'s by multiplicativity.
Their combined coefficient multiplying \(C_r(n)\) has
absolute value at most three and is independent of \(n\)
on the stated progression. For squarefree \(r\), the
frequency expansion of \(C_r(n)\) over reduced \(a/r\)
has total squared coefficient norm
\[
          \frac1{\varphi(r)^2}\sum_{(a,r)=1}|G(a,r)|^2
                         =\frac1{r\varphi(r)} .
\]
Indeed differencing the complete Gauss sum as above leaves
just the zero difference when \((8B,r)=1\). At fixed \(n\)
modulo \(D\) and \(n=7\bmod24\), either the population is
empty or \(n=n_0+3Dk\). Multiplication by \(3D\) preserves
all these reduced denominators and distinctness of the
frequencies. The number of consecutive \(k\)'s through
\(H\) is at most \(2^{25}X/D\).

On a dyadic range \(U\le r<2U\), \(z\le U\le R\), those
frequencies have spacing at least \(1/(4U^2)\) and their
total squared coefficient norm is below \(2^{36}/U\).
The sum of squares on a length-\(M\) interval of \(k\)
is bounded by \(M+2^{36}U^2\) times the coefficient norm
squared. To see this, expand the square. The off-diagonal
geometric sums have absolute values at most
\(1/(2\|\alpha-\alpha'\|)\). Summing the sorted distances
on both sides in each row costs at most
\(4U^2(1+\log(4U^2))<2^{36}U^2\). Apply
\(2|xy|\le |x|^2+|y|^2\) on the off-diagonal terms.
Combining the fewer than \(2^{28}\) dyadic ranges,
even bounding the squared norm by the square of the
number of ranges times the worst bound, shows that
fewer than
\[
                     2^{300}(X/(Dz)+R)                      \tag{9}
\]
of the specified \(n\) can have absolute remainder at
least \(2^{-60}\). Elsewhere \(\sum_{q\le R} C_q(n)>2^{-34}\).

## Conclusion and limitations

Outside the union of (8), (9) and the minor-arc exceptions,
the prime log weight is greater than
\[
                2^{-34}Y/2-3\cdot2^{-150}T>2^{-121}T.
\]
Each prime costs at most \(\log H<2^{29}\) in this sum and
the odd positive \(s\)'s give distinct primes. This is
stronger than the asserted \(2^{K-220}\) count. The sum of
the three exceptional bounds is less than \(2^{2K-d-500000}\).
The proof uses Dirichlet GRH only in (4). All comparisons
are finite, and the multiplicity of the real quadratic
inputs must be charged when transferring these exceptions.

In the small-scale regime of the [square-class proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryfold.md),
its count of possible rational-square competitors is
less than \(2^{165000091}\) per selected norm. The same
estimate applies to the prime subset in (1) since these
indices lie in the earlier range, and every prime is
squarefree. Thus on a nonexceptional center at a maximal
scale for the chosen \(J\), more than \(2^{K-221}\)
**singleton square classes with actual ordinary bit one**
survive. This bounds explicit enumeration even after
discarding all zero ordinary coefficients for free.
It is not a lower bound on computing the XOR of their
values by a shared implicit operation.

The recommended finite controls are direct Ramanujan
averages against the local factors, projected arc
multiplicities and spacings at small dyadic moduli, and
a direct count of prime plus odd-square representations
versus the Fourier coefficient. The bounds on the large
inputs are mathematical implications of the stated
hypothesis. No new production labels, arithmetic jobs
or timings were used in this proof.
