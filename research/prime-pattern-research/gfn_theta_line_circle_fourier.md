# Complete sums for Gaussian norms on one progression

## Scope and test protocol · December 21, 2026

For the [four 112-million-bit designs](gfn_theta_line_rays.md#physical-choices-and-supply)
write \(H=Fw,\ w=w_0+6i,\ k=1+3j\) with \(1\le k\le16259998\).
The norm \(N=x^2+y^2\) in a fixed slot must equal \(1+Fwk\).
This note studies the common congruence
\[
 N\equiv u=1+Fw_0k\pmod D,\qquad D=6Fk=RP,\quad R=2^e,\quad P\text{ odd}.
\]
At three \(Fw_0\equiv k\equiv1\), so \(u\equiv2\).
At every other prime of D the target is one. In particular u is
a unit, \(e=112000001+\nu_2(k)\), and \(u\equiv1\bmod4\).
The odd primes of D are precisely those through \(2^{26}\).

The initial read-only checks compared direct norm sums with independent
odd and binary formulas at every frequency of the small moduli listed
below. For a further transfer check, use all frequency pairs on
\(D=24,40,72\) at \(u=1,5\) whenever u is a unit. Compare the full
CRT factorization, its bound and the zero coefficient with direct
enumeration. Require absolute discrepancy below \(10^{-7}\) in the
complex identities and exact integer agreement on the mass. Include
fully discarded odd prime powers, partially reduced powers and the
exceptional last binary layer. No physical operands, candidate labels,
fitting, GPU or cloud.

## Statement

Write \(e_n(z)=\exp(2\pi i z/n)\) and
\[
 T_D(a,b)=\sum_{\substack{x,y\bmod D\\x^2+y^2\equiv u\bmod D}}
              e_D(ax+by),\qquad
 K_m(A,B)=\sum_{z\bmod m}^{*} e_m(Az+Bz^{-1}).
\]
Use \(K_1=1\). Let \(\chi_4(n)=(-1)^{(n-1)/2}\) for odd n.
For \(d=(a,b,D)=sp\) with s a power of two and p odd, set
\(a'=a/d,\ b'=b/d,\ m=P/p\). Here p can be composite.
Then
\[
 \boxed{\displaystyle
 |T_D(a,b)|\le 2^{11}d\sqrt{R/s}\,
       |K_m(1,\eta(a'^2+b'^2))|,\quad
 \eta=u\left(\frac{s}{2R}\right)^2\bmod m.}                 \tag{1}
\]
The twist is a unit fixed for a given d, interpreted trivially when
\(m=1\). The mass is
\[
 \boxed{\displaystyle
 T_D(0,0)=2D\prod_{\ell\mid P,\ \ell\ {\rm prime}}
                  \left(1-\frac{\chi_4(\ell)}{\ell}\right).} \tag{2}
\]
The factorization below holds for any odd unit target and the mass
formula uses \(u\equiv1\bmod4,\ e\ge3\). The numerical constant in
(1) uses the wheel bound on \(P/\varphi(P)\).

## Odd part

CRT gives exactly
\[
 T_D(a,b)=T_R(\bar P a,\bar P b)\ T_P(\bar R a,\bar R b),
\]
where each inverse is taken in the opposite modulus, and all local
targets are the reductions of u.

For odd m and a primitive frequency \((A,B,m)=1\), introduce an
additive multiplier t for the norm congruence. In
\[
 T_m(A,B)=\frac1m\sum_{t\bmod m}e_m(-ut)
    \sum_{x\bmod m}e_m(tx^2+Ax)\sum_{y\bmod m}e_m(ty^2+By),
\]
each nonunit t has a prime divisor \(\ell\mid m\) at which one
frequency is a unit. Translating that coordinate by \(m/\ell\)
annuls its sum. For the remaining t, complete both squares and use
\[
            \left(\sum_{x\bmod m}e_m(tx^2)\right)^2=\chi_4(m)m.
\]
Indeed at a prime \(\ell\) the squared magnitude is \(\ell\)
by the invertible change to \(x+y,x-y\). Complex conjugation
multiplies the sum by the Legendre symbol of \(-1\), by counting
the preimages of each square. At exponent at least two, summing
over the last digit reduces the Gauss sum by two powers of the
prime with factor \(\ell\). CRT gives the displayed identity,
since unit twists disappear on squaring. Changing variables to
\(-ut\) now gives
\[
              T_m(A,B)=\chi_4(m)K_m(1,u(A^2+B^2)/4).
\]

At an odd prime the zero coefficient is
\(\ell-\chi_4(\ell)\) by the same multiplier calculation, including
the zero multiplier. The target is a unit, so at least one of the
two coordinates has nonzero derivative at every solution. Each
solution lifts in precisely \(\ell\) ways per further digit.
At a prime power \(\ell^\alpha\Vert P\) reduced by
\(\ell^\nu\Vert p,\ 0\le\nu<\alpha\), this contributes the common
factor \(\ell^\nu\). When \(\nu=\alpha\) the whole local mass is
\(\ell^\alpha(1-\chi_4(\ell)/\ell)\). Reducing the additive character
by p therefore gives
\[
 T_P(\bar R a,\bar R b)=
 p\prod_{\substack{\ell\mid P,\ \ell\nmid m\\ \ell\ {\rm prime}}}
       \left(1-\frac{\chi_4(\ell)}{\ell}\right)
 \chi_4(m)\,K_m(1,\eta(a'^2+b'^2)).
                                                               \tag{3}
\]
The product is at most \(P/\varphi(P)<17\) by the
[finite odd-wheel bound](cf_sieve.md#a-finite-sieve-calculation-without-constructing-the-primorial).

## Binary part

Write \(A=\bar P a,\ B=\bar P b,\ s=(A,B,R)=2^v\). Use the
multiplier expansion directly at R. For the nonzero multiplier
\(t=2^j z,\ z\) odd, put \(f=e-j\). Summing over lifts of each
coordinate first forces \(2^j\mid A,B\). Each quadratic sum then
reduces modulo \(2^f\), with a factor \(2^j\).

For \(f\ge2\), translating by half the reduced modulus forces
\(2^{j+1}\mid A,B\), so \(j<v\). Set
\(A_j=A/2^{j+1},\ B_j=B/2^{j+1}\). Completing the squares uses
\[
       G_f(z)^2=2^{f+1}i^z,\qquad
       G_f(z)=\sum_{x\bmod 2^f}e_{2^f}(zx^2).
\]
For \(f=2,3\) the sums are \(2(1+i^z)\) and \(4e_8(z)\).
For \(f\ge4\), translation by \(2^{f-2}\) cancels the odd x,
and even x give \(2G_{f-2}(z)\). Including the multiplier
normalization, the full j layer is
\[
        2^{j+1} K_{2^f}(2^{f-2}-u,-A_j^2-B_j^2).
                                                               \tag{4}
\]
For \(f\ge3\) the first argument is odd. The binary Kloosterman
bound \(8\sqrt{2^f}\) follows by fixing z modulo
\(2^{\lceil f/2\rceil}\) and summing the remaining digits.
For arguments \(C,E\) the inverse expansion forces
\(Cz^2=E\bmod2^{\lfloor f/2\rfloor}\). There are at most four
unit roots at this precision and hence a bound of
\(4\cdot2^{\lceil f/2\rceil}\). At \(f=2\) the trivial bound
of two suffices.

For \(f=1\) the contribution is \(-R\) exactly when
\(A\equiv B\equiv R/2\bmod R\), and zero otherwise. The zero
multiplier contributes R only if both frequencies vanish modulo R.
The two exceptions are disjoint and either costs at most
\(\sqrt{2Rs}\). Thus
\[
 |T_R(A,B)|\le\sqrt{2Rs}+16\sqrt R\sum_{0\le j<v}2^{j/2}
                   <64\sqrt{Rs}.
\]
Combining with (3) proves (1) since \(p\sqrt{Rs}=d\sqrt{R/s}\)
and \(64\cdot17<2^{11}\).

For (2), when \(e\ge3,\ u\equiv1\bmod4\), one coordinate must be
odd and one even. For either orientation, the even coordinate is
in exactly one of the classes zero and two modulo four, according
to \(u\bmod8\). Every such choice leaves a square equal to one
modulo eight, with exactly four odd roots modulo R. This follows
from the four roots at eight and pairing roots at each precision
\(2^h,\ h\ge3\) by the increment \(2^{h-1}\), which toggles the
next square bit. Each orientation contributes R. Multiply by the
odd mass in (3) to obtain (2).

## Reproduction

The [checker](gfn_theta_line_circle_fourier.py) first enumerates
all norm solutions and then sums the additive character directly.
Independent formulas (3) and (4) agreed at all 10,770 frequencies
for odd moduli \(3,5,9,15,21,25,27,35,45\) and \(u=1,2\), and
all 21,840 frequencies at \(2^e,\ 1\le e\le6,\ u=1,3,5,7\).
These include empty norm sets at binary precisions where
\(u\equiv3\bmod4\).

The additional 13,120 mixed frequency checks passed both the
factorization and (1). Direct counts matched (2) exactly.

| D | Targets | Mass at each target |
| ---: | --- | ---: |
| 24 | 1, 5 | 64 |
| 40 | 1 | 64 |
| 72 | 1, 5 | 192 |

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_line_circle_fourier.py
~~~

The initial local checks took .11 CPU / .13 elapsed M4 seconds,
peak 16,891,904 bytes. Replaying them with the mixed cases took
.23 CPU / .25 elapsed seconds, peak 16,728,064 bytes. Combined
.34 CPU / .38 elapsed seconds. The checks verify finite identities.
The number of representations on the actual start interval requires
separate bounds on the weighted Fourier sum and the geometric region.
