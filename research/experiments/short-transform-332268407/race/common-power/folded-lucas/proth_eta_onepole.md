# Simple poles and two class numbers

A quartic denominator catches all seven composites that passed the [single-pole test](proth_eta_elliptic.md). Among all 267 Proth inputs \(n\equiv17\bmod24\) through 300,000, the original single pole plus a sextic denominator identifies exactly the 77 primes. **Degree six is the minimum** for that sample among inversion-odd rational probes with simple poles, regular at zero and infinity. The composite \(2203649=7\cdot314807=1+269\cdot2^{13}\) passes all three probes. These are small arithmetic controls. Computing their full orbit sums at prize size remains open. [Replay](proth_eta_onepole.py)

## Three equations over the field of three elements

Take \(G_n=1+X+\cdots+X^{n-1}\). For each of the following \(R\), ask separately for \(Y^3-Y=R\bmod G_n\).

\[
 R_1=\frac{X+1}{X-1},\qquad R_4=\frac{X^3-X}{X^4+1},\qquad
 R_6=\frac{(X^2-1)(X^2+1)^2}{X^6-X^5-X^3-X+1}.
\]

The denominators of \(R_4,R_6\) have primitive eighth and twenty-eighth roots respectively. For the sextic denominator \(D\), \(X^{14}=-1\bmod D\) and \(\gcd(D,X^4-1)=1\). Both are units modulo \(X^n-1\) for every odd \(n\). All three probes change sign under inversion. Extend \(R_1\) by the value zero at 1. The other two already have this value.

In the cyclic coefficient ring modulo \(X^n-1\), cubing permutes the positions by \(i\mapsto3i\bmod n\). The equation holds exactly when the right side sums to zero modulo 3 on every orbit. This follows by solving differences along each cycle. For a prime \(n\equiv17\bmod24\), Euler's criterion gives \(3^{(n-1)/2}=-1\bmod n\). All nonzero positions then pair with their opposites in the same orbit, so every probe passes.

At positions \(1\le i<n\), the coefficients of \(R_1\) are \((2i-n)/n\). Those of \(R_4\) repeat the following table indexed by \(i\bmod8\) because \(n\equiv1\bmod8\).

\[
                   b=(0,0,1,1,0,0,-1,-1).
\]

For \(R=P/D\) equal to \(R_4\) or \(R_6\), let \(m=8\) or 28, respectively. Write \(P=cD+P_0\), \(\deg P_0<\deg D\), and let \(H=-P_0/(X^n-1)\bmod D\). The cyclic representative is
\[
      c+\frac{P_0-H+X^n H}{D}.
\]
This is a polynomial of degree below \(n\). Up to degree \(n-1\) its coefficients away from zero are the repetitions of \((P_0-H)(1-X^m)/D\), of degree below \(m\). The replay checks the wrapped multiplication equations and one full period.

The first failing quartic orbit on each earlier composite gives these signed integer sums.

| \(n\) | Starting position | Quartic sum |
|---:|---:|---:|
| 161 | 1 | −4 |
| 2369 | 1 | 8 |
| 3521 | 7 | −10 |
| 6785 | 5 | 5 |
| 20225 | 1 | −14 |
| 33281 | 1 | −4 |
| 157697 | 31 | −40 |

Through 300,000, trial division gives 190 composites. Of these, 17 pass \(R_1\). Three also pass \(R_4\), namely 26369, 105473 and 257537. Their sextic sums starting at 1 are \(47,74,-308\). All 17 fail \(R_6\). The independent control \(805889=7\cdot115127\) passes \(R_1,R_6\) and fails \(R_4\).

## Minimal pole degree on the sample

Write \(A=X-X^{-1}\), \(Z=X+X^{-1}\). Every inversion-odd rational probe over \(\mathbf F_3\) has the form \(A g(Z)\) because the quotient by \(A\) is fixed by inversion. Regularity at zero and infinity makes \(g\) strictly proper. A pole of \(g\) away from \(Z=\pm2\) lifts to two poles of equal order. At \(Z=\pm2\) a pole of order \(r\) lifts to order \(2r-1\) because \(A\) has a simple zero. Thus simple poles require squarefree denominators in \(Z\).

The linear trace factors give \(A/(Z-2)=R_1\), \(A/(Z+2)=(X-1)/(X+1)\), and \(A/Z=(X^2-1)/(X^2+1)\). The middle function is \(2R_1(X^2)-R_1(X)\). The last is its pullback by \(X\mapsto X^2\). Squaring permutes the nontrivial \(n\)-th roots, so passing \(R_1\) implies passing all three. Hence degree at most three provides no additional test.

With at most five simple poles, partial fractions add only \(A/f(Z)\) and \(AZ/f(Z)\) for each of the three monic irreducible quadratics over \(\mathbf F_3\). The composite \(257537=7\cdot36791\) passes \(R_1\) and all six such probes. The replay checks each using direct polynomial inversion and cyclic multiplication. Solvable right sides form a vector space over \(\mathbf F_3\), proving the lower bound even for any collection of these probes. The earlier exact right side \(X-X^{-1}\) has poles at zero and infinity and falls outside this restriction.

## Partial Bernoulli values

For \(d>1\) dividing \(n\) set \(H_d=\langle3\rangle\) in \((\mathbf Z/d)^\times\). The orbit beginning at \((n/d)a\), with \(a\) a unit modulo \(d\), corresponds to \(aH_d\). Use representatives \(1\le x<d\). The two sums are

\[
 S_d(a)=\sum_{x\in aH_d}(2x/d-1),\qquad
 T_d(a)=\sum_{x\in aH_d} b(xd^{-1}\bmod8).
\]

Here \(n/d\equiv d^{-1}\bmod8\). The sum \(S_d(a)\) is integral since multiplication by 3 permutes the coset and \(2\sum x=0\bmod d\). Each probe passes exactly when all its integer sums vanish modulo 3.

For an odd character \(\chi\bmod d\) trivial on \(H_d\), let \(\chi_8=(2/\cdot)\) modulo 8. Write \(B_{1,\chi}=d^{-1}\sum_{x=1}^d x\chi(x)=-L(0,\chi)\). Summing over cosets gives

\[
 \sum_{aH_d}\chi(a)S_d(a)=2 B_{1,\chi},\qquad
 \sum_{aH_d}\chi(a)T_d(a)=\chi_8(d) B_{1,\chi\chi_8}.
\]

The first follows by expanding. For the second, sum the twisted Bernoulli value modulo \(8d\) at the lifts \(x+td\) for \(0\le t<8\). The constant terms cancel, and \(8b(u)=\sum_{t=0}^7 t\chi_8(u+t)\) by the eight-entry table. When the coset count is prime to 3, Fourier inversion recovers the same tests modulo 3 from these values. Even characters contribute zero by inversion. If the coset count is divisible by 3, the original integer sums avoid division by that count.

## An exact class-number criterion in one family

Take \(n=7q\) with \(q\equiv23\bmod24\) prime and \(3\) of order \((q-1)/2\) modulo \(q\). This order is odd and coprime to 6. Modulo 7 the element 3 has order 6. The \(d=7\) orbit therefore has sum zero by inversion. For \(d=q,7q\), there are two cosets interchanged by negation, distinguished by the quadratic character \(\chi(x)=(x/q)\).

At \(d=q\), Dirichlet's imaginary quadratic class number formula gives

\[
              S_q(1)=-h(-q),\qquad T_q(1)=-h(-8q)/2 .
\]

Indeed the two primitive characters have fundamental discriminants \(-q\) and \(-8q\), and \(\chi_8(q)=1\). For \(d=7q\) the two values acquire the same Euler factor \(1-\chi(7)\), since \(\chi_8(7)=1\). Thus \(R_1,R_4\) both pass exactly when **both class numbers are divisible by 3**.

Reduced positive binary quadratic forms give the following independent counts. The sextic columns are orbit sums at positions 1 and 7, representing the two divisor levels. The remaining sums are their negatives or zero.

| \(n\) | \(h(-q)\) | \(h(-8q)\) | Sextic at 1 | Sextic at 7 |
|---:|---:|---:|---:|---:|
| 161 | 3 | 4 | −2 | −3 |
| 3521 | 21 | 20 | −44 | −21 |
| 26369 | 39 | 36 | 47 | −39 |
| 257537 | 279 | 108 | −308 | −279 |
| 805889 | 273 | 364 | −117 | −273 |
| 2203649 | 561 | 492 | 591 | −561 |

This identity explains the escapes. It uses a known divisor \(q\), and the reduced-form calculation loops over possible middle coefficients through \(\sqrt{8q/3}\). The periodic coefficient formulas shorten storage, while the direct orbit calculation still visits up to \(n\) positions.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_onepole.py
~~~
