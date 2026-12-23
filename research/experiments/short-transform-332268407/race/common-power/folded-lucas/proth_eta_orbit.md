# Algebraic degree of the ordinary seed-one series modulo 29

For the [ordinary Lambert probe](proth_eta_lambert.md) with \(B=1\),
the series of consecutive labels has degree at least
\(21\cdot 2^{996578416}\) over \(\overline{\mathbf F}_{29}(q,j(q))\).
The degree is exact over a slightly larger, fixed base below.
This excludes representing the whole series in a bounded extension
of that base, even with arbitrary Frobenius roots. The argument gives
no time bound for extracting isolated coefficients or the finite
\(2^{26}\)-label prefix. The random seed and squarefree mask in the
search require separate analysis. [Finite checks](proth_eta_orbit.py)

## From the divisor sum to a modular form

Let \(m\ge7\) be odd, \(W=2^m,\ r=1+2W,\ k=\overline{\mathbf F}_{29}\).
Here \(L_1(n)\) sums \((-1/d)\) over **all** divisors \(d\) with
\((3/d)=1\). Put
\[
 G(q)=\sum_{u\ge0}L_1(r+3Wu)q^u,\qquad
 \theta(q)=\sum_{x\in\mathbf Z} q^{x^2}.
\]
Each \(n=r+3Wu\) is 17 modulo 24. Thus \((-12/n)=-1\), so
the terms in \(\sum_{d\mid n}(-12/d)\) cancel under \(d\mapsto n/d\).
Jacobi's two-square formula gives
\[
 [q^n]\theta^2=4\sum_{d\mid n}(-4/d)=8L_1(n).
\]
Write \(q=e^{2\pi i\tau}\) before reduction. Project \(\theta^2\)
onto exponents 2 modulo 3 to obtain \(F\), and then onto exponents
1 modulo \(W\) to obtain \(H\). With \(\zeta\) a primitive \(W\)-th
root of unity,
\[
 H(\tau)=\frac1W\sum_{j\bmod W}\zeta^{-j}F(\tau+j/W)
        =8q^rG(q^{3W}),\qquad
 \widehat H(\tau)=H(\tau/(3W))=8q^{r/(3W)}G(q).
\]
In particular \(H\) is nonzero by Dirichlet's theorem on primes in
arithmetic progressions.

Let \(E\) be the weight-28 Hasse invariant, with expansion 1.
For a congruence subgroup \(\Gamma\) below write \(K_\Gamma\) for
its modular function field over \(k\), and put
\[
 \Gamma_*=\left\{\begin{pmatrix}a&b\\c&d\end{pmatrix}
   \in{\rm SL}_2(\mathbf Z):6\mid c,\ 3\mid b\right\},
 \qquad K_*=K_{\Gamma_*}.
\]
The three exact extension degrees are
\[
 \begin{aligned}
 [K_{\Gamma_0(36)}(H^{28}/E):K_{\Gamma_0(36)}]&=W^3/64,\\
 [K_*(\widehat H^{28}/E):K_*]&=W^3/128,\\
 [K_*(q,G):K_*(q)]&=21W^3/32.
 \end{aligned} \tag{1}
\]
The last degree gives the stated lower bound since \(k(j(q))\subseteq K_*\).
At \(m=332192807\) the powers of two in (1) have exponents
996578415, 996578414 and 996578416, respectively.

## Modular action and reduction

Use the determinant-one weight-one slash action, \(t_x\) for translation
by \(x\), and \(\chi=\chi_{-4}\). The standard theta transformation
gives \(\theta^2\) character \(\chi(d)\) on \(\Gamma_0(4)\).
For \(\gamma\in\Gamma_0(36)\) and \(h\in\mathbf Z\),
\(t_{h/3}\gamma t_{-h/3}\) belongs to \(\Gamma_0(4)\) with the same
lower right entry modulo 4, since \(a=d\bmod3\). The three translates
in the projection defining \(F\) therefore give
\(F|\gamma=\chi(d)F\).

All the translates defining \(H\) have trivial character on principal
level \(L=36W^2\), by conjugating by \(t_{j/W}\). For \(\widehat H\),
principal level \(3WL\) suffices by conjugating by the dilation.
The rational substitutions preserve holomorphy at the cusps. We use
the standard prime-to-characteristic full-level modular-curve and
Tate-curve results of Deligne–Rapoport and Katz–Mazur. At a prime above
29, on a fixed Weil-pairing component, the compactified curve has smooth
geometrically connected reduction. The expansions at infinity are
integral there, with roots of unity of order prime to 29. The
expansion principle gives integral forms and injective expansions
after reduction. In particular the slash identities descend to \(k\).
The group acts through the finite level quotient and \(E\) is invariant.
Thus a modular function's degree over the fixed field is its orbit
size. Stabilizing \(H^{28}/E\) is equivalent to taking \(H\) to a
scalar multiple by a 28th root of unity, and likewise for
\(\widehat H\). This follows by taking the ratio of weight-one forms.

## The two local stabilizers

Start with \(\gamma=(\begin{smallmatrix}a&b\\c&d\end{smallmatrix})
\in\Gamma_0(18W)\). Set \(t=c/W,\ C=t/d,\ A=d^{-2}\) modulo \(W\).
Here \(t\) is divisible by 18, and all modular denominators are odd.
The identity
\[
 t_{j/W}\gamma=\gamma_jt_{j'/W},\qquad
 j'=\frac{jd}{a+tj}\pmod W
\]
has \(\gamma_j\in\Gamma_0(36)\) with bottom row \((c,d-tj')\).
Indeed its upper right entry is \(b+(jd-(a+tj)j')/W\).
Reindex by the inverse permutation \(j=A j'/(1-Cj')\). Then
\[
 H|\gamma=\frac{\chi(d)}W\sum_{j\bmod W} f_{A,C}(j)F(\tau+j/W),
 \quad f_{A,C}(j)=\chi(1-Cj)\zeta^{-A j/(1-Cj)}.
 \tag{2}
\]

Take \(h=W/8\). The character in (2) is unchanged under \(j\mapsto j+h\),
and the change of the unsigned rational exponent is
\[
 \frac{Ah}{(1-Cj)(1-C(j+h))}=h\pmod W
\]
because \(h\) is divisible by 8 and every odd square is 1 modulo 8.
Consequently \(f(j+h)=\zeta^{-h}f(j)\). Its Fourier sums
\(\sum_j f(j)\zeta^{nj}\) vanish outside \(n=1\bmod8\).
Every residue in that support modulo \(W\) contains a prime also
2 modulo 3 by the Chinese remainder theorem and Dirichlet's theorem.
Its coefficient in \(F\) is 8, a unit in \(k\). Thus the coefficients
of the translated sum determine all the Fourier sums, and hence the
array by Fourier inversion. Proportional translated sums force equal
arrays after normalizing \(f(0)=1\).

Since \(\chi(1-Cj)=\zeta^{WCj/4}\), proportionality to \(H\) requires
and suffices that
\[
 A j=(1+WC/4)j(1-Cj)\pmod W \qquad\text{for all }j.
\]
The equations at 1 and 2 imply \(2C=0\) and then \(A=1-C\).
Both resulting pairs work because \(j(j-1)\) is even. Their scalar
is \(\chi(d)\), killed by the 28th power.

The \(W/8\) odd squares \(A\) and \(W/2\) even values \(C\) occur
uniformly. Modulo \(W^2\) choose \(a\) odd, \(c\) any multiple of \(2W\),
and \(b\) arbitrary, then solve \(d=(1+bc)/a\). This gives \(A=a^2\)
and \(C=a(c/W)\bmod W\). The condition modulo 9 is independent by CRT
and surjectivity of reduction of \({\rm SL}_2(\mathbf Z)\). The orbit
inside this subgroup therefore has size \(W^2/32\).

In fact the entire stabilizer in \(\Gamma_0(36)\) lies here. The local
criterion implies \(v_2(c)\ge 2m-1\) for every stabilizer element in
\(\Gamma_0(18W)\). If a stabilizer element has \(s=v_2(c)<m\),
conjugate the stabilizing translation \(t_\ell\) by that element,
where \(\ell=2^{\max(0,m+1-2s)}\). Its new lower left entry
\(-\ell c^2\) has valuation between \(m+1\) and \(2m-2\), contradicting
the criterion. For \(s=m\), squaring the element gives lower left
entry \(c(a+d)\) of valuation \(m+1\), since \(ad=1\bmod4\).
This also contradicts the criterion. The index
\([\Gamma_0(36):\Gamma_0(18W)]=W/2\) proves (1)'s first equality.

## Scaling to consecutive labels

For \(\eta=(\begin{smallmatrix}a&b\\c&d\end{smallmatrix})\in\Gamma_*\),
the slash action on \(\widehat H\) is the action on \(H\) at
\(\tau/(3W)\) by the rational matrix
\((\begin{smallmatrix}a&b/(3W)\\3Wc&d\end{smallmatrix})\).
Now \(t=3c,\ C=t/d,\ A=d^{-2},\ \beta=b/3\). The same reindexing uses
\[
 j'=\frac{\beta+dj}{a+tj},\qquad
 j=\frac{a j'-\beta}{d-tj'}
   =-\frac{\beta}{d}+\frac{A j'}{1-Cj'}\pmod W.
\]
The integral matrix left after reindexing has lower left entry
\(3Wc\) divisible by 36 and lower right entry \(d-tj'\). Formula (2)
acquires the scalar \(\zeta^{\beta/d}\). The same two pairs stabilize
the line, and the 28th power requires additionally \(W/4\mid\beta\).
Modulo \(W\) choose \(d\) odd, \(c\) even and \(b\) arbitrary, then
\(a=(1+bc)/d\). The conditions modulo 3 are independent. This gives
uniform \((A,C,\beta)\) and the second degree in (1).

Write \(R=\widehat H^{28}/E,\ U=R^{3W/4}\). Raising to \(3W/4\)
kills every residual scalar of the line stabilizer. Conversely,
stabilizing \(U\) forces proportionality of \(\widehat H\), by
taking the ratio of forms. Hence \([K_*(U):K_*]=W^2/32\).

## Recovering the degree of the series

First \(q\) is transcendental over the modular field. Otherwise
\(j(q)\) would be algebraic over \(k(q)\) since the modular field
is finite over \(k(j)\). Then \(\theta\) would be algebraic over
\(k(q)\) as well, since \(\theta^{56}/E\) is modular with expansion
\(\theta^{56}\). The powers \(\theta^{29^i}\) would satisfy a
nontrivial finite \(k[q]\)-linear relation.

Take a term \(q^a\theta^{29^i}\) with minimal \(i\) after collecting
terms. At a large exponent \(29^i n^2+a\), \(29\nmid n\), no higher
power with the same shift can contribute. For every other shift \(b\),
arrange that \(29^i n^2+a-b\) has valuation one at a fresh odd prime
\(\ell\nmid29(a-b)\). Indeed for \(D=a-b\) take \(M\) a large multiple
of 29, 2, \(D\) and the previously used primes. Any prime divisor of
\(1+29^i D M^2\) is eligible, with simple root \(n=DM\bmod\ell\).
Choose a lift modulo \(\ell^2\) avoiding the unique root there.
CRT combines these conditions with \(29\nmid n\). The remaining
coefficient is twice the chosen nonzero scalar, a contradiction.
Adjoining \(q\) thus preserves the degree of \(U\).

In the expansion field,
\[
 G^{21W}=8^{-21W}q^{-7r} U. \tag{3}
\]
In particular \(K_*(q,G)\) contains \(K_*(U)(q)\). Let \(e\) be the
degree of \(G\) over the latter. All roots of (3) are constant multiples
of \(G\), so the constant term of its minimal polynomial shows that
\(G^e\) lies in this field. Take the rational-function valuation in
the **independent** variable \(q\), keeping modular functions constant.
Equation (3) gives \(3W\mid e\) because \(\gcd(r,3W)=1\).

For the remaining factor take a point on the full-level curve where
\(E\) has a simple zero. Such a point can be seen on the Legendre
family \(y^2=x(x-1)(x-\lambda)\). Its Hasse invariant in a regular
differential trivialization is, up to a unit, the coefficient of
\(x^{28}\) in \((x(x-1)(x-\lambda))^{14}\), namely
\(P(\lambda)=\sum_{i=0}^{14}\binom{14}{i}^2\lambda^i\).
It is nonzero at 0 and 1. Its coefficient recurrence gives
\[
 \lambda(1-\lambda)P''+(1-2\lambda)P'-196P=0
 \quad\text{in characteristic }29.
\]
A repeated root of multiplicity \(2\le h\le14\) would give a nonzero
term of order \(h-2\) from \(P''\) alone. The roots are simple.
Full level can be chosen étale locally here because its order is
prime to 29. A simple zero on this cover gives a simple zero of the
modular form there.

Extend that valuation to rational functions of \(q\) by the Gauss
valuation, with \(q\) a unit of transcendental residue. If \(\widehat H\)
has order \(v\) in a local trivialization, then
\(\operatorname{ord}(U)=(3W/4)(28v-1)\), prime to 7.
Applying this valuation to (3) and \(G^e\) forces \(7\mid e\).
Consequently \(e=21W\), and multiplication by \(W^2/32\) proves (1).
These degrees in the last step are prime to 29, so adjoining purely
inseparable roots to the base preserves the degree.

## Replay

Run `python3 -B proth_eta_orbit.py` with standard Python. The checks compare
direct two-square counts with divisor sums for odd \(m=7,9\), enumerate
the slash permutations and phase arrays at \(m=6,7,8\), and check the
Hasse polynomial by a polynomial gcd. The permutation calculations
work for either parity of \(m\). At \(m=6\) the replay also checks
every distinct Fourier array in characteristic 29 using
\(z^{16}=12,\ 12^2=-1\). Here \(z\) has order 64 and 29 has order
16 modulo 64. The three projective orbit sizes are 128, 512 and 2048.
