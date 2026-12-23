# Modular inversion and numerical recovery of the divisor sums

Two natural ways to evaluate the [divisor-sum comparison](proth_eta_sigma.md)
run into different obstacles. For \(W=2^{332192807}\) the direct modular
inversion at height \(2^{-28}\le y\le1\) has at least
**\(2^{332192771}\) distinct terms larger than \(\sqrt W/80\)** in
absolute value, even after collecting equal frequencies. A tail bound
that adds the magnitudes of omitted terms must account for each of them.

At much smaller heights a short dual expansion can give accurate values
near a cusp. Recovering a particular coefficient from those values alone
is ill-conditioned. Below \(y=W^{-1/2}\) even arbitrary sample angles
allow a change to just one comparison in the search window, hidden by
the unknown tail, within the coefficient bounds specified below.
These results leave open exact cancellation, a different transformation,
and recovery that exploits arithmetic relations between coefficients.
[Finite checks](proth_eta_cusps.py)

## Which coefficients modular inversion would have to recover

Use \(m=332192807=2r+1,\ W=2^m,\ J=3\cdot2^{26}\) and
\(n_h=1+Wh\). The labels are \(h=2+3t<J\). On the
[surviving list](proth_eta_band.md) every proper factor pair
\(a,b>1\) satisfies \(a,b<W/4\), since both exceed \(2^{30}\).
Thus the difference \(\sigma_1(n_h)-n_h-1\) is the sum of \(a\)
on the inverse graph \(b=a^{-1}\bmod W,\ 1<a,b<W\) at quotient
\((ab-1)/W=h\).

Let \(e(v)=\exp(2\pi i v)\), \(\tau=x+iy,\ |x|\le1/2,\ y>0\)
and \(z=e(\tau)\). Put
\[
 S(z)=\sum_{h\ge0}\sigma_1(n_h)z^h,\quad
 E_2(\tau)=1-24\sum_{n\ge1}\sigma_1(n)e(n\tau).
\]
Projecting onto exponents 1 modulo \(W\) gives
\[
 F(\tau)=\frac1W\sum_{j\bmod W}e(-j/W)E_2((\tau+j)/W)
        =-24e(\tau/W) S(z).
\]

## A direct modular transformation

Write \(K_c(n)=\sum_{u\bmod c}^{*}e((u+n\bar u)/c)\), with
\(\bar u\) the inverse and \(K_1(n)=1\). Then
\[
 F(\tau)=\frac{3W}{4\tau^2}
  -\frac{24}{W\tau^2}
    \sum_{d\mid W}d^2\sum_{n\ge1}\sigma_1(n)K_{W/d}(n)
                      e\left(-\frac{nd^2}{W\tau}\right). \tag{1}
\]

Indeed \(E_2=(12/\pi i)\eta'/\eta\). Logarithmic differentiation of
the eta transformation gives, for
\(\gamma=(\begin{smallmatrix}u&v\\c&t\end{smallmatrix})\in{\rm SL}_2(\mathbf Z)\)
with \(c>0\),
\[
 E_2(\gamma w)=(cw+t)^2 E_2(w)+6c(cw+t)/(\pi i).
\]
See the [eta product](https://dlmf.nist.gov/27.14.E12) and
[transformation](https://dlmf.nist.gov/27.14.E14).

For \(d=\gcd(j,W),\ c=W/d,\ u=j/d\) choose \(v,t\) giving
determinant 1. Then \(w=-t/c-d^2/(W\tau)\) has
\(\gamma w=(\tau+j)/W,\ cw+t=-d/\tau\). The extra term
\(-6W/(\pi i\tau)\) is independent of \(j\) and cancels. The constant
terms contribute \(W^2-(W/2)^2\) before division by \(W\tau^2\),
since the sum of primitive \(c\)-th roots vanishes at \(c=4,8,\ldots\).
Changing \(u\) to \(-u\) gives the signs in \(K_c\). All series in
(1) converge absolutely at each fixed \(\tau\).

## How many individual frequencies are large?

For odd \(m=2r+1\ge9\), odd \(n\) and \(u^2=n\bmod W\),
\[
 K_W(n)=2^{r+2}\cos\left(2\pi(2u/W+u/8)\right). \tag{2}
\]
When \(n\ne1\bmod8\) the sum vanishes for odd \(n\). To check this,
write the summation variable as \(a+2^{r+1}j\). Summing the linear
phase in \(j\bmod 2^r\) gives \(2^r\) for \(a^2=n\bmod2^r\)
and zero otherwise. Odd squares are exactly 1 modulo 8 in the sense
that every such residue lifts to a square modulo any power of two.
Indeed from modulus \(2^k\), \(k\ge3\), adding \(2^{k-1}\) to an
odd root toggles the next square bit. The roots modulo \(2^r\)
are \(\pm u,\ \pm u+2^{r-1}\), by factoring the difference of
squares. Hence modulo \(2^{r+1}\) use \(a=s u+2^{r-1}k\) with
\(s=\pm1,\ 0\le k<4\). The phase numerator is
\[
 a+n/a=2su+2^{2r-2}k^2/a\bmod W .
\]
Since \(1/a=su\bmod8\), the sum over \(k\) contributes
\(\sum_{k=0}^3 e(suk^2/8)=2e(su/8)\), proving (2).

Put \(s=|\tau|^2/y,\ Y=\min(s,2)\). Assume \(0<y\le1,\ WY\ge1536\).
In \([WY/16,WY/8]\) there are at least \(WY/128-1\) integers
\(n=1\bmod8\). Each gives a distinct frequency \(nd^2=n\) with
only \(d=1\) possible. In (2) the cosine argument divided by \(2\pi\)
is \(v/(W/2)\) with \(v=(1+W/16)u\bmod W/2\), a permutation of odd
residues. Distinct selected \(n\) give distinct \(v\) upon choosing
one root each, since \(u\bmod W/2\) determines \(u^2\bmod W\) and
the interval lies in \((0,W)\).

For \(\epsilon=Y/128\), the set where
\(|\cos(2\pi t)|<\epsilon\) lies in two arcs of total length at most
\(\epsilon\), by \(|\sin(2\pi t)|\ge4|t|\) for \(|t|\le1/4\).
Thus at most \(WY/512+2\) odd grid points are lost. At least
\(WY/256\) frequencies remain. Using \(\sigma_1(n)\ge n\),
\(Y\le s\) and \(Y^2\ge|\tau|^2\), each term in (1) has magnitude
at least
\[
 \frac{24}{W|\tau|^2}\frac{WY}{16}
       \,2\sqrt{2W}\frac{Y}{128}e^{-\pi/4}
 \ \ge\ \frac{3\sqrt2}{128}e^{-\pi/4}\sqrt W
 \ >\ \sqrt W/80.
\]
Here \(Y\ge y\). Throughout \(W^{-1/2}\le y\le1\) this gives more
than \(2^{166096395}\) large frequencies. At \(y\ge2^{-28}\) in
this strip it gives at least \(2^{332192771}\).

## Sampling closer to the unit circle

Fix a label \(h_*\) and take
\[
 D=2^{r-32}=2^{166096371},\qquad A=2^{r+16}.
\]
Suppose a recovery method uses \(M\) samples with \(0<y<W^{-1/2}\)
at arbitrary angles, allowing absolute errors \(2^{-B}\), \(B\ge0\)
integral. If
\[
                  2M(B+m)<D, \tag{3}
\]
the samples alone cannot reliably decide even the comparison at \(h_*\)
for the following class of input series. Their coefficients are integers
in the divisor-sum envelope \(n_h+1\le c_h\le n_h(1+\log n_h)\)
for \(h>0\), with \(c_0=1\). At altered positions they are even, and
any excess above \(n_h+1\) is at least \(2\sqrt{n_h}\), as for
nonsquare composites. The examples are artificial coefficient sequences.
They need only satisfy these constraints. They agree at every other
index below \(J\), where one may prescribe the true coefficients.

To construct them, for a sample \(z_i\) put \(w_i=z_i^J\).
Then \(|w_i|^{-D}<e\) since \(2\pi JD/\sqrt W<1\). Group the
\(2^D\) polynomials of degree below \(D\) with coefficients 0 or 1
by rounding down the real and imaginary parts of their values at every
\(w_i\) on a grid of step \(2^{-B-r-25}\). Each coordinate lies
in \([-D,D]\), so has fewer than \(2^{B+m}\) bins. By (3) two
polynomials match. Subtract, divide out the initial power of the
variable and adjust the sign to get \(P(0)=1\) with coefficients
in \(\{0,\pm1\}\). The division costs at most a factor \(e\).
In particular the perturbation
\[
       \Delta S(z)=A z^{h_*}P(z^J)
\]
has \(|\Delta S(z_i)|\le A e\sqrt2\,2^{-B-r-25}<2^{-B}/24\).
The same error allowance thus works for samples of \(F\).

Start with \(c_{h_*}=n_{h_*}+1\), and at positions
\(h=h_*+Ji,\ i\ge1\), use \(c_h=n_h+1+4A(i+1)\).
All these \(n_h\) are 17 modulo 24. Since \(n_h\le WJ(i+1)\)
and \(2\sqrt{WJ}<A\), both series satisfy the stated gap and
parity conditions. The upper bound follows from \(1+5A(i+1)<n_h\).
Adding \(\Delta S\) changes the comparison by a power of two at
\(h_*\), detectable modulo every odd prime. A bounded-error oracle can
return the first series' values for both series. For adaptive sampling
use the transcript on the first series to specify the points.

## Uniformly small on entire arcs

There is also a single perturbation invisible to much higher precision
simultaneously on every arc
\[
 |z-\zeta|\le W^{-1/2},\quad |z|\le1,\quad
 \zeta^c=1,\quad 1\le c\le L=2^{\lfloor m/10\rfloor}=2^{33219280}.
\]
For each subset of \(\{0,\ldots,D-1\}\) record the sums of \(k^j\)
over its members in each residue modulo each \(c\le L\), for
\(0\le j<L\) (use 1 at \(j=0\)). There are at most \(L^3\) sums,
each taking at most \(2D^L\) possible values.
Since \(L^4\log_2(2D)<D\), two subsets agree. The difference of
their polynomials has all derivatives of orders below \(L\) zero
at every such \(\zeta\), by writing falling factorials as polynomials
in \(k\). Removing the initial monomial and adjusting the sign preserves
these zeros and gives \(P\) as above.

At \(w=z^J\) the distance to \(\zeta^J\) is at most \(J/\sqrt W\).
Each Taylor coefficient of order \(j\) there is bounded by \(D^{j+1}\)
in absolute value by the binomial theorem. Thus
\[
 |P(w)|\le 2D(DJ/\sqrt W)^L\le 2D\,16^{-L}.
\]
Even after multiplying by \(24A\) this is less than \(2^{-L}\).
The entire arcs therefore admit the same ambiguity under the stated
coefficient bounds.

## Replay

Run `python3 -B proth_eta_cusps.py` with standard Python. The replay compares
the two series in (1) at nine small inputs, checks (2) against the
defining sums for all odd \(n<128\) at \(m=9,11,13\), and counts
the large terms at five points for \(m=13\). It also exhibits an
exact grid collision at \((30+40i)/51\) and checks a toy polynomial
with multiple zeros at both square roots of unity.
