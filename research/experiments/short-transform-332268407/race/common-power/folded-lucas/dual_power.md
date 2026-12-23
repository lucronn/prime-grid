# Reading two values from an unfinished square-root calculation

For a prime in the [Riesel block](proof.md), start with \(z=t^2\bmod p\)
and compute \(z^k\), then \(m-2\) squarings, where \(p=k2^m-1\).
The product of two cosine signs on the completed root passes the
[shifted-pair test](shift_test.md) with the required 95% success.
Consider using two earlier values to predict a sign. The available
values are \(z\) and
\[
  z^{k2^{m-2-\ell}}=t^{D_\ell},\qquad
  D_\ell=(p+1)/2^{\ell+1},\quad 1\le\ell\le m-2=332192806.
\]

A query tests whether \(a x+b y+c\bmod p\) is in a circular interval,
where \(x,y\) are available values. Coefficients and intervals can depend
on \(p\) and on all previous answers. A deterministic tree returns one
sign. The following limits apply **on every prime in the block**.

| Values read along each decision path | Maximum queries | Upper bound on shifted success |
| --- | ---: | ---: |
| Original square and one unfinished power | 780,000 | \(1/2+2^{-656065}\) |
| Any two available values | 1,400 | \(1/2+2^{-5827}\) |

The two values can vary across paths. The result concerns interval
decisions on affine combinations. More general arithmetic and paths
reading three or more distinct values remain open.

In [small exact tests](dual_power.json), the best of all three-bit
lookup tables and stage choices reached **50.07% to 51.81%** across
six primes for the original square plus one stop, and **50.05% to
52.01%** for two distinct stops. The complete calculation scored
95.309% to 95.312% with the same wider shifts.

## Turning phase bounds into success probabilities

Use \(e_p(x)=\exp(2\pi i x/p)\). For \(x=t^r,y=t^s\) and \(u\ne0\)
the required uniform bound is on
\[
  \left|p^{-1}\sum_{t\in\mathbb F_p} e_p(ut+A t^r+B t^s)\right|
  \le 2^{-b}.
\]
The proofs below give \(b=23728057\) and \(b=44938\), respectively.
One interval or its complement has a Fourier expansion with total
absolute weight at most \(2+\ln p<2^{29}\) by the geometric sum bound.
Substitute the affine expression in each expansion. Multiplying along
one path adds the phase coefficients, so the same two powers suffice
throughout that term. Summing at most \(2^v\) leaves of depth at most
\(v\) bounds each nonzero normalized Fourier coefficient of the returned
sign \(g(t)\) by \(2^{30v-b}\).

For a uniform shift from the central \(L=(p+1)/2^{20}\) residues, the
sum of the absolute nonconstant Fourier weights of the shift law is
at most \((p/L)(1+\ln p)<2^{49}\). The zero-frequency term in
\(\mathbb E_{t,h}g(t)g(t+h)\) is nonnegative. Bounding the other terms
by their magnitudes gives a pass rate at most \(1/2+2^{49+60v-2b}\),
even dropping a factor of \(1/2\) in the error.

## Original square plus one power

Write \(D=D_\ell,\ d=2^\ell\) so \(dD=(p+1)/2\). Here \(r=2,s=D\).
For \(D=2\) the phase is at most quadratic, with nonzero linear term.
Otherwise \(D\ge4\).

**Inverse parameter.** For \(d\le p^{3/7}\), substituting
\(t=\pm w^{2d}\) with uniform \(w\) and independent uniform sign gives
uniform \(t\), since \(2d\) has gcd 2 with \(p-1\) and \(-1\) is a
nonsquare. Then \(t^D=w^2\), including at zero. The phase polynomial
\[
                 \pm u w^{2d}+A w^{4d}+B w^2
\]
is nonconstant, of degree at most \(4d<p\) at benchmark size. The
classical Weil bound for complete additive polynomial sums gives
normalized magnitude at most \(4d/\sqrt p\le4p^{-1/14}\).

**Direct parameter.** For \(d>p^{3/7}\), let \(S(u,A,B)\) denote the
unnormalized phase sum. Orthogonality gives
\[
  \sum_{u,A,B}|S|^6=p^3 E,
\]
where \(E\) counts pairs of ordered triples with equal sums of first,
second and \(D\)-th powers. The first two sums fix the elementary
symmetric functions \(a=\sigma_1,\ b'=\sigma_2\). Put \(c=\sigma_3\),
\(j=\lfloor D/3\rfloor\). The \(D\)-th power sum has degree at most
\(j\) in \(c\), with coefficient of \(c^j\) equal to
\[
 \begin{cases}
 3 & D=3j,\\
 D a & D=3j+1,\\
 D((j+1)a^2/2-b') & D=3j+2.
 \end{cases}
\]
Indeed it is the coefficient of \(X^D\) in
\(-D\log(1-aX+b'X^2-cX^3)\). For the \(c^j\) term extract
\(D X^{3j}(1-aX+b'X^2)^{-j}/j\). All denominators are invertible
because \(D<p\).

For all but at most \(p\) pairs \((a,b')\), a fixed third sum allows
at most \(j\) choices of \(c\), each giving at most six orderings of
the cubic's roots. For each exceptional pair there are at most \(2p\)
triples in total, since fixing one coordinate fixes the sum and product
of the remaining two. Hence \(E\le(6j+4)p^3\). Dilating \(t\) by
nonzero constants gives \(p-1\) distinct equal-magnitude sums when
\(u\ne0\), proving
\[
 |S/p|^6\le (6j+4)/(p-1)\le 3D/(p-1)\le2/d.
\]
Both branches therefore give \(4p^{-1/14}\) or better. With
\(p\ge 2^{332192838}\) this gives the first value of \(b\).

## Any two stages

Take distinct \(2\le r<s\) from the list of available exponents.
A path using just one value may add an unused one. We prove a weaker
bound uniform in both depths, including when the two exponents lie
near one and two thirds of the chain.

Let \(H=\{(t,t^r,t^s):t\ne0\}\), a multiplicative subgroup under
coordinatewise products, and let \(\mu\) be its uniform probability
measure. For probabilities the Fourier convention here is
\(\widehat\mu(\xi)=\sum_x\mu(x)e_p(\xi\cdot x)\). Write
\(\delta=|\widehat\mu(u,A,B)|\), with \(u\ne0\). We show
\[
                         p\le 2^{2456}\delta^{-7392}
                         \qquad(\delta>0).
\]

### Pair projections spread out in eight additions

Any two coordinate exponents \(a<b'\) among \(1,r,s\) have integral
ratio \(e=b'/a\ge2\), with \(ef=(p+1)/2\) for an integer \(f\ge2\).
The pair is \((x,x^e)\) for \(x\) uniform on the nonzero squares if
\(a>1\), or on all nonzero elements if \(a=1\). For the inverse
direction put \(y=x^e\). When \(a>1\), \(y\) is uniform on the
nonzero squares and \(x=y^f\). When \(a=1\), \(y\) is again uniform
on the nonzero squares and \(x=\pm y^f\) with independent sign.
These claims follow because the exponents divide \((p+1)/2\), coprime
to the order \((p-1)/2\) of the squares, and \(r,s\) are even.

Choose the direction of degree \(l=\min(e,f)\le\sqrt p\).
For uniform \(x\) on a domain of size \(n\ge(p-1)/2\), the graph
\((x,\pm x^l)\) with fixed sign has at most \(ln^2\) ordered equal-sum
quadruples. For a given first pair with sum \(a_0\), the other pair
\((z,a_0-z)\) satisfies a polynomial equation of degree at most \(l\).
For even \(l\) the leading coefficient is 2. Odd \(l\) occurs only on
the squares, where \(a_0\ne0\) and the coefficient of \(z^{l-1}\) is
\(la_0\ne0\).

For a pair projection \(\lambda\) of \(\mu\), orthogonality and
convexity for a possible mixture of two signs now give
\[
 \sum_\xi|\widehat\lambda(\xi)|^4
 \le 4p^2 l/(p-1)^2 \le 6\sqrt p .
\]
Every nonzero frequency has at least \((p-1)/2\) distinct dilates of
the same magnitude under \(H\), by looking at one nonzero coordinate.
Thus \(\max_{\xi\ne0}|\widehat\lambda(\xi)|^4\le14/\sqrt p\) and
\(\sum_\xi|\widehat\lambda(\xi)|^8\le 1+14\cdot6=85\).

Put \(\nu=\mu^{*8}\), the law of a sum of eight independent points.
By Fourier inversion, every two-coordinate projection of \(\nu\)
and hence \(\nu\) itself has maximum atom at most \(1/N\), where
\(N=p^2/128\). Each single-coordinate atom has mass at most \(p/N\).

### A large Fourier coefficient forces a small difference set

Use \(\gamma=\delta^{32}/512\). For independent \(X,Y\) of law
\(\nu\), let \(D_0\) be the law of \(X-Y\). Its largest atom is at
most \(1/N\). Parseval and the \(p-1\) distinct dilates of the original
frequency give
\[
 \sum_z D_0(z)^2=p^{-3}\sum_\xi|\widehat\mu(\xi)|^{32}
 \ge \delta^{32}/(2p^2)=2\gamma/N.
\]
Let \(T=\{z:D_0(z)\ge\gamma/N\}\). Then \(|T|\le N/\gamma\)
and \(\Pr(X-Y\in T)\ge\gamma\).

Join points \(x,y\) when \(x-y\in T\), a symmetric relation. Call a
pair bad if the \(\nu\)-mass of common neighbors is below
\(\gamma^2/32\). Choose a random vertex of law \(\nu\) with neighborhood
\(U\) of mass \(b_0\). Then \(\mathbb E b_0^2\ge\gamma^2\). The expected
mass of bad ordered pairs in \(U^2\) is at most \(\gamma^2/32\), by
averaging over the two endpoints first. Maximizing \(b_0^2\) minus
16 times this bad mass yields a neighborhood with \(b_0\ge\gamma/2\)
and bad mass at most \(b_0^2/16\).

Keep the vertices of \(U\) having at most \(b_0/4\) bad-neighbor mass
inside \(U\). The resulting set \(P\) has \(\nu(P)\ge\gamma/4\).
For any two vertices in \(P\), there is mass at least \(b_0/2\) of
middle vertices good with both. Choosing each of the two intermediate
neighbors gives total mass at least
\((\gamma/4)(\gamma^2/32)^2=\gamma^5/2^{12}\) of length-four paths.
Each path has three internal vertices, hence mass at most \(N^{-3}\).
For fixed endpoints the ordered four differences determine the path.
Different endpoint differences require disjoint lists of differences.
Counting the lists in \(T^4\) gives
\[
 |P|\ge \gamma N/4,\qquad
 |P-P|\le 2^{12}\gamma^{-9}N\le K|P|,\qquad K=2^{14}\gamma^{-10}.
\]

### Dilation and cancellation of two coordinates

The law \(\nu\) is invariant under multiplication by \(H\).
Averaging \(\nu(P\cap hP)\) over \(h\in H\) gives at least
\(\nu(P)^2\), by averaging squared densities on each orbit.
Consequently a fraction at least \(\rho=\gamma^2/32\) of \(h\) have
\(\nu(P\cap hP)\ge\rho\). Call this subset \(G\). For \(h\in G\),
Ruzsa's triangle inequality with intermediate set \(P\cap hP\) gives
\[
 |P-hP|\le |P-P|^2/(\rho N)\le L_0 |P|,
 \qquad L_0=2^{31}\gamma^{-21}.
\]

For \(i=2,3\), project \(G+G\) onto coordinates \(1,i\). The projection
has size at least
\[
  \frac{|G|^4}{4\sqrt p\,(p-1)^2}\ge\rho^4 p^{3/2}/8
\]
by Cauchy and the pair fourth-moment count above. If
\(p\le 64\rho^{-8}\), the claimed bound on \(p\) already holds.
Otherwise the displayed size exceeds \(p\), so two projected sums
agree in coordinate \(i\) and differ in coordinate 1. Subtraction gives
\(\theta_i=h_1+h_2-h_3-h_4\), each \(h_j\in G\), zero in coordinate
\(i\) and nonzero in coordinate 1.

For each such \(\theta_i\), let \(B_0=P\cup\bigcup_{j=1}^4 h_jP\).
Then \(|B_0-P|\le5L_0|P|\), so
\[
 |P-\theta_i P|\le |3B_0-2B_0|
 \le Q|P|,\qquad Q=(5L_0)^5\le 2^{170}\gamma^{-105}.
\]
Here multiples of a set in a sumset denote repeated additions.
For completeness, the sumset inequality follows by taking a nonempty
\(V\subseteq -P\) minimizing \(R=|V+B_0|/|V|\le5L_0\).
For any finite \(W\), \(|V+B_0+W|\le R|V+W|\). Indeed when adding a
translate \(V+w\), if \(V'+w\) is its overlap with previous translates,
at most \(|V+B_0|-|V'+B_0|\le R(|V|-|V'|)\) new points occur after
adding \(B_0\). Iteration gives \(|V+jB_0|\le R^j|V|\).
Use Ruzsa's triangle inequality with intermediate set \(-V\).
This inequality, \(|X-Z||Y|\le|X-Y||Y-Z|\), follows by choosing a
representative \(x-z\) for each difference and recording the pair
\((x-y,y-z)\) for each \(y\in Y\).

Set \(\theta=\theta_2\theta_3\). Only its first coordinate is nonzero.
If \(\theta_2\) already has this property use \(\theta=\theta_2\).
Otherwise \(|\theta_2P|\ge\gamma N/4\ge |P|/K\) by projection to
coordinates \(1,3\). Another triangle inequality through \(\theta_2P\)
and \(|\theta_2P-\theta_2\theta_3P|\le|P-\theta_3P|\) give
\(|P-\theta P|\le Q^2K|P|\) in both cases. Varying the first coordinate
of the subtracted term independently of the other two coordinates
now forces
\[
 \frac{\gamma^2 N^2}{16p}\le|\pi_1 P||\pi_{23}P|
 \le|P-\theta P|\le Q^2K\,2^{12}\gamma^{-9}N .
\]
Thus \(p\le2^{377}\gamma^{-231}=2^{2456}\delta^{-7392}\).
At benchmark size this gives \(\delta\le2^{-44939}\).
Including \(t=0\) adds at most \(1/p\), proving the second phase bound.

## Replay

The [code](dual_power.py) checks 6,869 Newton coefficients, five
ordered triple collision counts and three full sixth moments by exact
integer arithmetic. It also checks 43 pair energies, ten eighth moments
and 1,019 points under inverse parametrization.

For each pair \(x,y\) on the six small primes in the shifted test, the
three bits indicate negative cosine at \(x,y,x+y\) on the circle modulo
\(p\). The code counts all ordered pairs of three-bit values over the
central \((p+1)/32\) shifts. It tries all 128 binary tables up to global
negation for each of 44 original-plus-stop choices and 146 two-stop
choices. It verifies the entire count matrix by direct enumeration on
the first prime and each winning table by an independent prefix sum.
The recorded low-priority CPU run took 5.33 seconds.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B dual_power.py
