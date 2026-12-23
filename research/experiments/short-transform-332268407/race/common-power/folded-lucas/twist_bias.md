# Short prime twists in the CRT game

Choose a uniform prime \(s\) in \(2^{b-1}<s<2^b\) with \(s\nmid n\).
Independent uniform odd integers in the interval, accepted on primality
and coprimality, give this law. For each \(n<2^{332192839}\) in the
[Riesel list](paired_band.md), assume GRH for the Riemann zeta function
and the primitive quadratic Dirichlet \(L\)-functions of conductors
dividing \(n\). Then every nonprincipal quadratic character \(\eta\)
of the units modulo \(n\) has the following simultaneous bounds.

| Twist bits \(b\) | Upper bound on \(\lvert\mathbb E_s\eta(s)\rvert\) |
|---:|---:|
| 80 | \(2^{-7}\) |
| 96 | \(2^{-15}\) |
| 128 | \(2^{-30}\) |
| 256 | \(2^{-94}\) |

For 128-bit primes, this limits the blinded predictor's correlation
on composites with two or more odd-multiplicity prime factors to
**at most \(1/2+2^{-31}\)**. A separate obstacle is unconditional.
The composite **\(175=5^2\cdot7\)** attains the prime correlation
of one for every twist distribution on its units.

## Explicit prime count

Put \(X=2^b\), \(I=(X/2,X]\), \(J=\int_I du/\log u\). The primitive
character inducing \(\eta\) has fundamental discriminant \(D\) with
\(1<|D|\le n\). Write \(K=\mathbb Q(\sqrt D)\). The assumed GRH
applies to \(\zeta_K=\zeta L(\cdot,\chi_D)\). If \(P_F\) counts prime
ideals of \(F\) of norm in \(I\), Grenié and Molteni give
\[
 |P_F-J|\le\sqrt X(a\log|\Delta_F|+c[F:\mathbb Q]\log X+d),
\]
where, dropping negative terms and using \(\pi>3\), one may take
\[
 a=1/6+5.8/(0.69b),\quad c=1/24+3/(0.69b),\quad
 d=0.3+13.3/(0.69b).
\]
[Grenié and Molteni, Corollary 1.4, p. 3](https://arxiv.org/pdf/1312.4463#page=3)

A split rational prime contributes two prime ideals of norm \(s\),
a ramified prime contributes one, and an inert prime contributes a
single ideal of norm \(s^2\). Hence \(P_K-P_{\mathbb Q}\) equals
\(\sum_{s\in I,\ s\ {\rm prime}}\chi_D(s)\) plus the number of inert
prime squares in \(I\), at most \(\sqrt X\).
Discarding primes dividing \(n\) removes at most \(B=332192839\)
terms. With \(U=0.70b\) and \(J\ge X/(2U)\), the desired bound is
\[
 \frac{\sqrt X(0.70Ba+3cU+2d+1)+B}
 {X/(2U)-\sqrt X(cU+d)-B}.
\]
At 256 bits it is below \(4.887\cdot10^{-29}\).

## The blinded game

Let \(\chi\) be the Jacobi character modulo \(n\equiv7\bmod8\).
Write \(S=\{q:v_q(n)\text{ odd}\}\) for its support, \(r=|S|\), and
\(\chi_q\) for the Legendre symbol at \(q\). Use independent uniform
units \(t,u\) and an independent prime \(s\) sampled as above. Give
a predictor \(F\) with values in \([-1,1]\) the labels
\[
 d=\chi(s)s,\qquad X=u(t^2+d),\qquad Z=ut
\]
modulo \(n\), allowing \(d\) as a signed integer too. Its score is
\(\mathbb E[F(d,X,Z)\chi(t)]\).

For fixed \(s\), replace \((t,u)\) by \((d/t,ut^2/d)\) on just one
component modulo \(q^{v_q(n)}\), \(q\in S\), leaving all other components
alone. This involution preserves the law and all three labels. It
multiplies \(\chi(t)\) by \(\chi_q(d)\). Thus a single negative local
sign forces zero correlation conditional on \(s\). If all signs are
positive, an informed predictor knowing \(S\) can attain one. Modulo
each \(q\in S\) the roots of \(T^2-(X/Z)T+d\) are \(t,d/t\), with the
same local sign even when coincident. Multiply the recovered signs.

Consequently the optimal correlation equals
\[
 2^{-r}\mathbb E_s\prod_{q\in S}(1+\chi_q(d)).
\]
The empty and full products in this expansion equal one because
\(\chi(-1)=-1\) and \(\chi(d)=1\). For a nonempty proper subset \(J\)
write \(\chi_J=\prod_{q\in J}\chi_q\). Its term is \(\chi_J(s)\) if
\(\chi_J(-1)=1\), and \(\chi_{S\setminus J}(s)\) otherwise. Both
characters are nonprincipal. With the corresponding tabulated bias
\(\delta\), the optimal correlation therefore lies within
\((1-2^{1-r})\delta\) of \(2^{1-r}\). At \(r=1\), this gives exactly
one for both primes and primes times squares.

## Alternate game with two unordered pairs

Let \(n\equiv7\bmod8\), \(\chi\) its Jacobi character, \(t,u,v,w\)
independent uniform units, and \(\sigma\) an independent fair sign.
Use a fixed bounded predictor \(F\) with values in \([-1,1]\). Write
\[
 Z(t,u)=F(t+u,(t-u)^2),\quad G(t)=\mathbb E_u Z(t,u),\qquad
 t'=\sigma s w^2t .
\]
All labels are reduced modulo \(n\). The predictor sees just its two
labels and the modulus. Randomized versions may use independent coins
per call or condition on a fixed choice of shared coins.

Expand \(G\) in characters of the unit group, with
\(\widehat G(\psi)=\mathbb E_t G(t)\overline{\psi(t)}\).
Orthogonality in \(t\) pairs conjugate frequencies. Averaging over
\(w\) retains \(\psi^2=1\) and the sign average retains
\(\psi(-1)=\chi(-1)=-1\). Thus
\[
 \mathbb E[Z(t,u)Z(t',v)\chi(\sigma s)]
 =\sum_{\psi^2=1,\ \psi(-1)=-1}
 |\widehat G(\psi)|^2\mathbb E_s(\psi\chi)(s).
\]
The difference from \(|\widehat G(\chi)|^2\) is bounded by the
tabulated bias, since Parseval gives total squared mass at most one.

A quadratic character supported on \(r\) maximal prime-power components
is a product of \(r\) local Legendre symbols. Independently swapping
\(t,u\) on each such component preserves both labels and the joint
distribution. Inside the coefficient this replaces \(\psi(t)\) by
\(\prod_{q\in{\rm supp}(\psi)}(\chi_q(t)+\chi_q(u))/2\).
Its expected absolute value is \(2^{-r}\). For \(\chi\) the support
consists exactly of the primes of odd multiplicity, so the game score
is at most \(4^{-r}\) plus the bias.

The above product itself is an attainable predictor for someone who
knows the support. Reducing the labels modulo each such \(q\) recovers
the unordered pair via either square root of the second label and the
known sum. Then \(G(t)=2^{-r}\chi(t)\) and the score is exactly
\(4^{-r}\). If \(n\) is a prime or a prime times a square, \(r=1\).
Separating the latter composites requires additional information.

The [replay](twist_bias.py) checks the numerical inequalities with
rational arithmetic. On \(7,15,63,175,255\), it optimizes independently
over each possible blinded label by counting signs for all pairs of
units and all seven 6-bit primes. It also compares direct and spectral
scores in the alternate game for two ternary predictors per modulus.

    rtk proxy nice -n 19 python3 -B twist_bias.py
