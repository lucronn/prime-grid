# A second moment for the curved wheel lift

## Population and result

Use the [mixed wheel](prime_norm_wheel_mixed.md) and the
[full-block shell and tiles](prime_norm_wheel_sampler.md).
Fix the slope, one interior slot, the start of a complete
block of \(G\) raw indices, and the first label \(N\) there.
Write
\[
 \begin{gathered}
 Q(x,y)=4x^2+3y^2,\quad w=111070072,\quad m=2^wW,\quad
 z=W/3<2^{55025891},\quad G=m/96=2^{w-5}z,\\
 C=m/2^{640},\quad F=2^qW,\quad L=2^r z,\quad
 d=w+r-q-3,\quad D=2^d,\\
 n=w-q-640,\quad J=2^n=C/F,\quad K=J/4,\quad
                  \mu_0=JK/(Dz).
 \end{gathered}
\]
Here \(K\) denotes the shorter offset length. Use one grid
tile of side \(C\), with both lower endpoints multiples
of \(C\). Count the whole tile, including when using it to
upper-bound a clipped boundary tile.

Choose a uniform coarse pair \(P=(x_0,y_0)\bmod F\) with
\(Q(P)=N\bmod2F\), and independently choose \(c\bmod L\)
uniformly. Let \(B(P,c)\) count the integer points in the
tile satisfying
\[
        (x,y)=P\bmod F,\qquad Q(x,y)=N+mc\bmod mL.           \tag{1}
\]
The following sufficient conditions use \(\ell\) high bits of
each coordinate in the proof.
\[
 \begin{gathered}
 \ell=8192,\quad 0\le r\le w-5,\quad d\le w-\ell,\quad
 q-1\ge\ell,\quad d-n=r+637\ge\ell,\\
                   n-\log_2 z\ge30000,\qquad \mu_0\ge2^{1000}.
 \end{gathered}                                             \tag{2}
\]
Then at every fixed tile
\[
 \boxed{\displaystyle
      \mathbb E_{P,c}\left(B(P,c)/\mu_0-1\right)^2<2^{-999}.} \tag{3}
\]
Under the uniform passing prescription, the root mean square
relative error is below \(2^{-499}\). The prescription includes
the full odd part and hence both guard tests. This is an
average over the specified \(c\)'s. A particular supplied
prescription may have a very different mass.

For \(q=41690024,\ r=14000000\), the residual dyadic exponent
is \(83380045\), and \(\mu_0>2^{352878}\). The quadratic
coefficient \(F/2\) squares to zero modulo \(Dz\). The
argument below counts displacements directly and needs no
such condition. In particular \(q=28030000,\ r=28000000\)
also satisfies (2), with \(d=111040069\) and
\(\mu_0>2^{12902}\).

## Counting one point and two points

Let \(\mathcal C\) be the set of pairs modulo \(m\) with
\(Q=N\bmod m\), and write
\(\mathcal G=\prod_{p\mid z,\ p\ {\rm prime}}(1-\chi_{-3}(p)/p)\).
Both coordinates are odd since \(N=7\bmod8\). There are
\(2^{w+1}\) dyadic pairs, given by four second-coordinate
roots for each odd first coordinate. The odd counts are six
at three and \(p-\chi_{-3}(p)\) at the other primes, since
every interior label is a unit at each wheel prime. Thus
\[
 |\mathcal C|=4m\mathcal G,\qquad
       \#\{P\}=2F\mathcal G .
\]
The second count uses the same conic modulo \(2^{q+1}\)
projected onto coordinate residues modulo \(2^q\), as in the
[coarse sampler](prime_norm_wheel_sampler.md). In (2) we have
\(2F\mid m\). Every point in the tile satisfying the base
congruence selects exactly one \(P\) and one \(c\bmod L\).
As \(C\mid m\), the tile projects injectively into one period
of the two coordinate residues modulo \(m\). Put
\[
  f_0=C^2/m^2=2^{-1280},\qquad
        (\#\{P\})\,L\,\mu_0=|\mathcal C| f_0.                \tag{4}
\]

Distinct points of the same \(P,c\) differ by
\((Fu,4Fv)\). To see the extra factor four, first use
\((Fu,Fv')\) and reduce the norm difference divided by
\(2F\) modulo four. The term \(3yv'\) must vanish and
\(y\) is odd. Now the exact difference divided by \(8F\)
shows that the two points have the same prescription if
and only if
\[
        ux+3vy=-\frac F2(u^2+12v^2)\pmod {Dz}.              \tag{5}
\]
In particular the quadratic contribution is retained. The
modulus \(Dz=mL/(8F)\) divides \(m\) by (2). Therefore both
the base congruence and (5) are tests on \(\mathcal C\).
For the two points to lie in the tile require
\(|u|<J,\ |v|<K\), and the first point must lie in the
overlap rectangle \(\mathcal R_{u,v}\) of the tile and its
translate by \((-Fu,-4Fv)\). Its area in units of \(m^2\) is
\[
 f_0\,w_{u,v},\qquad
        w_{u,v}=(1-|u|/J)(1-|v|/K).
\]
Summing these constrained first-point counts over the nonzero
signed displacements counts ordered distinct pairs once each.

### Exact local incidence in a full period

At the odd part put
\[
 \rho_z(u,v)=
 \Pr_{(x,y)\bmod z,\ Q=N\bmod z}(ux+3vy=0\bmod z)
\]
using the uniform conic measure. The right side of (5) is
zero there. For each fixed conic point,
\((x,3y,z)=1\), so the linear map of \((u,v)\) is onto.
Consequently the sum of \(\rho_z\) over a complete square
of residues modulo \(z\) is \(z\). The argument allows \(x\)
and \(3y\) to be zero at different odd primes. The separate
factor at three in \(W\) puts no condition on (5).

At the dyadic part a nonzero displacement needs both
coordinates nonzero with the same valuation \(j\). Indeed,
divide (5) by their common power of two. Its right side is
even, at least one reduced coefficient is odd, and \(d>n\)
precludes ambiguity from a nonzero coordinate vanishing
modulo \(D\). Write
\[
                  u=2^j u',\quad v=2^j v',\quad
                  u',v'\ {\rm odd},\quad 0\le j<n-2 .
\]
After division one has
\(x=\alpha y+\beta\bmod 2^{d-j}\) with \(\alpha\) odd and
\(\beta\) even. The probability of this condition on the
dyadic conic is exactly \(2^{j+1}/D\). In fact set
\[
 x=\alpha y+\beta_t\bmod 2^w,\qquad
 \beta_t=\beta+2^{d-j}t,\qquad 0\le t<2^{w-d+j}.
\]
For each \(t\), completing the square in the norm equation gives
\[
  ((4\alpha^2+3)y+4\alpha\beta_t)^2
       =(4\alpha^2+3)N-12\beta_t^2\bmod2^w.
\]
The right side is one modulo eight. There are exactly four
roots and the coefficient of \(y\) is odd. Dividing the
resulting count by \(2^{w+1}\) proves the probability.
By CRT the total fraction in \(\mathcal C\) satisfying (5) is
\[
                     p_{u,v}=\frac{2^{j+1}}D\,\rho_z(u,v).   \tag{6}
\]

## High coordinate bits and rectangles

Let \(S=2^\ell\). In any nonempty class modulo \(m/S\)
containing a point \((x,y)\in\mathcal C\), the high lifts
are obtained by adding \((m/S)(a,b)\) with \(a,b\bmod S\)
and
\[
             b=\lambda a\bmod S/2,\qquad
             \lambda=-4x/(3y)\bmod S/2 .                    \tag{7}
\]
Indeed \(m\mid (m/S)^2\), and the linear part of the norm
increment imposes \(8xa+6yb=0\bmod S\). There are \(2S\)
lifts. Choosing the initial point as origin only translates
the high grid. Equation (5) is constant on this grid since
\(Dz\mid m/S\). In a class satisfying (5), equations (2)
give \(q-1+j\ge\ell,\ d-j\ge\ell\). Reducing (5) after
division by \(2^j\) yields
\[
                   \lambda=4v'/u'\bmod S/2 .               \tag{8}
\]
This is a relation about the high-bit slope in a counted
pair. The distribution of \((u',v')\) will be handled by
an explicit sum, without assuming independent displacements.

For a rectangle in the unit square of coordinates modulo
\(m\), its fraction on (7) differs from its area by at most
\(\epsilon(\lambda)\), where a suitable nonnegative envelope is
\[
 \epsilon(\lambda)=\frac2S+
   \sum_{\substack{b\ne0,\ b\ {\rm even}\\a+\lambda b=0\bmod S}}
           H(a)H(b),\qquad
 H(0)=1,\quad H(a)=\frac1{2|a|}\quad(a\ne0).
\]
Here \(a,b\) run over centered frequency representatives modulo
\(S\). Indeed averaging a character over (7) gives zero unless
\(b\) is even and \(a+\lambda b=0\bmod S\). A shifted interval
indicator on the grid has normalized Fourier coefficients
bounded by \(H\) by the geometric sum. Its constant term differs
from the interval length by at most \(1/S\). For \(b=0\) only
the constant mode contributes. These estimates allow every
translation of the grid and every placement of the rectangle
inside a period.

For \(\tau\) uniform odd modulo \(S\) and \(b\ne0\), the event
\(a+4\tau b=0\bmod S\) has probability at most
\(8\cdot2^{v_2(b)}/S\), by division by the two-part of \(4b\).
Since
\[
 \sum_a H(a)\le 2+\log S<2^{13},\qquad
 \sum_{b\ne0}2^{v_2(b)}H(b)
      \le\ell(1+\log S)<2^{26},
\]
we have
\[
                      \mathbb E_\tau\epsilon(4\tau)<2^{-8140}. \tag{9}
\]
The second harmonic estimate groups by \(v_2(b)\).
On the unrestricted conic \(x/y\) is uniform odd modulo
\(2^w\), since each odd ratio allows four roots of
\(y^2=N/(4(x/y)^2+3)\). Therefore (9) also applies to
(7) without imposing (5). The tile has fraction
\(f_0\pm2^{-8140}\) on the unrestricted conic. By (4),
\[
                 |\mathbb E B/\mu_0-1|<2^{-6860}.           \tag{10}
\]

## Summing the pair errors

For \(0\le j<\ell\) count allowed displacements modulo
\(P_j=2^j S z\), using the odd residues of \(u',v'\)
modulo \(S\) and all their residues modulo \(z\).
The CRT parametrization is bijective on these classes.
Multiplication by \(2^j\) is invertible at the odd primes.
The sum of \(\rho_z\) over these choices is
\((S/2)^2 z\). The sum of
\(\rho_z\epsilon(4v'/u')\) over the same choices is at
most \((S/2)^2 z\,2^{-8140}\) by (9), since the dyadic
ratio is uniform on this complete grid.

For any class modulo \(P_j\) the total triangular weight
\((1-|u|/J)_+\) is at most \(J/P_j+1\). This follows by
expressing the weight as the difference histogram of two
length-\(J\) intervals divided by \(J\). The unweighted
number with \(|u|<J\) is at most \(2J/P_j+1\). The same
bounds hold with \(K\) for the other variable. Set
\(\delta=2^{-13614}\), so \(P_j/K\le\delta\) by (2).
Combining these bounds with (6) gives, at each \(j<\ell\),
\[
 \begin{aligned}
 \sum p_{u,v}w_{u,v}
       &\le \mu_0\,2^{-j-1}(1+\delta)^2,\\
 \sum p_{u,v}\epsilon(4v'/u')
       &\le 4\mu_0\,2^{-j-1}(1+\delta)^2\,2^{-8140}.
 \end{aligned}                                             \tag{11}
\]
Sums here run only over the indicated nonzero displacements
of valuation \(j\). For each displacement the fraction of
\(\mathcal C\) in its overlap and satisfying (5) is at most
\(p_{u,v}(f_0 w_{u,v}+\epsilon(4v'/u'))\).
The factor four charges the unweighted error even in a
very narrow overlap.

For \(j\ge\ell\) drop the overlap restriction entirely.
Fix an odd conic point, put \(g=(3y,z)\), and use
\(g\mid u'\) with \(u'\ne0\). There are at most
\(2J/(2^j g)\) choices for this coordinate. For each one
the other is prescribed modulo \(z/g\), leaving at most
\(2Kg/(2^jz)+1\) possibilities. Thus the sum of
\(\rho_z(u,v)\) at this \(j\) is at most
\(4JK/(4^jz)+2J/2^j\). Applying (6) and summing gives
\[
 \frac1{f_0\mu_0}\sum_{j\ge\ell}\sum p_{u,v}
 \le 2^{1280}\left(16\cdot2^{-\ell}+4nz/K\right)
 <2^{-6907},                                                \tag{12}
\]
using \(n<2^{27}\) and \(z/K\le 4\cdot2^{-30000}\).

Let \(\phi_{u,v}\) denote the fraction in \(\mathcal C\)
meeting both the overlap and (5). Counting ordered pairs
once by prescription and once by displacement gives
\[
 (\#\{P\})L\,\mathbb E[B(B-1)]
       =|\mathcal C|\sum_{(u,v)\ne(0,0)}\phi_{u,v},\qquad
 \frac{\mathbb E[B(B-1)]}{\mu_0^2}
       =\frac1{f_0\mu_0}\sum_{(u,v)\ne(0,0)}\phi_{u,v}
\]
by (4). Consequently (11) and (12) yield
\[
 \frac{\mathbb E[B(B-1)]}{\mu_0^2}
 \le (1+\delta)^2(1+4\cdot2^{-8140}/f_0)+2^{-6907}
 <1+2^{-6855}.
\]
Including the diagonal and (10) now gives
\[
 \mathbb E(B/\mu_0-1)^2
       \le 1/\mu_0+2^{-6855}+2\cdot2^{-6860}<2^{-999},
\]
as claimed.

## Conditioning and the admissible range

Every \(c\bmod L\) has exactly \(G/L=2^{w-5-r}\)
representatives in a full block. Each guard prime divides
\(z\), so the passing prescriptions are a fixed subset of
these classes. Their fraction is at least
\(1-\sum_{p\ {\rm guard}}2/p>.78\) under the
[two-band census](prime_scalar_bands.md). The nonnegative
second moment in (3) increases by at most \(1/.78\) on
conditioning, giving a bound below \(2^{-998}\).

The same estimate holds after averaging over any fixed
distribution of tiles independent of \(P,c\), including
the uniform full-tile proposal. By Markov, except for a
fraction below \(2^{-498}\) of passing prescriptions, the
mean squared relative error over those tiles and coarse
points is below \(2^{-500}\). Thus for such a prescription
the mean absolute relative discrepancy is below \(2^{-250}\).
This conclusion controls the average over that tile family.
Applying it to two fixed families, for example full tiles and
their enclosing boundary tiles, requires a union bound for
the exceptional prescriptions.

In particular take uniform full tiles and uniform boundary
tiles separately, omitting the second family if it is empty.
Except for a fraction below \(2^{-497}\) of passing
prescriptions, both families have relative mean absolute
discrepancy at most \(2^{-250}\) over the family and the
coarse draw. By (4), the reference count per tile for that
prescription is \((\#\{P\})\mu_0=4\mathcal G C^2/(mL)\).
The [tile boundary proof](prime_norm_wheel_sampler.md) bounds
the area of all boundary tiles by \(2^{-168}\) times the
shell area \(\pi mG/(8\sqrt3)\) in the positive quadrant.
Use the whole count of every boundary tile as an upper
bound and zero as a lower bound. Thus for those prescriptions
the total point count in the shell is
\[
 (1\pm 2^{-166})\frac{\pi\mathcal G}{2\sqrt3}\frac{G}{L}.
\]
This normalization is for a full block. The estimates do
not require independence of accepted choices at one slope.
A final partial index block has a different law and needs
its own conditioning or the [full-block extension](prime_norm_wheel_mixed.md).

Using \(Z=55025891\) as an upper exponent for \(z\),
\[
           \log_2\mu_0=w-q-r-1279-\log_2 z .
\]
Thus \(q+r\le56041902\) suffices for the volume condition.
With \(d\le w-\ell\) we need \(q\ge r+8189\). The largest
\(r\) satisfying these conservative bounds and (2) is
\(28016856\), attained at \(q=28025045\). If one also
requires \(3q\ge w+r-1\) so the quadratic coefficient
squares to zero modulo \(Dz\), the corresponding largest
\(r\) is \(14263908\), attained at \(q=41777993\).
These are endpoints of the displayed sufficient estimates.
They do not assert optimality over other decompositions.

The argument neither locates a solution of (1) in a
nonempty box nor supplies a uniform sampler inside a box.
It bounds the mass variation for uniformly chosen coarse
points and prescriptions. A discovery or selection claim
would also need the cost of the curved search, the remaining
address bits and the prime and proof calculations.
