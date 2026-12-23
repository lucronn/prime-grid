# The squarefree part of every scaled multiplier-29 label

Let \(u=166\,096\,403,\ s=6t+1,\ 0\le t<2^{26}+512\),
\(S=2^u s\), and write
\[
        n=1+58S^2=qr^2,\qquad q>0\text{ squarefree},\quad r>0 .
\]
This includes the [original candidate](proth_diffusion_fareywhole.md)
at \(s=1\) and the entire shifted interval of \(2^{26}\) labels.
Then
\[
               \boxed{q>575\,000\,000\,000\,000>2^{49}.}
\]
Furthermore **no two labels have the same \(q\)**.
The argument uses the real quadratic class number formula, an
explicit analytic upper bound and a finite sieve of small residue
classes. [Replay](proth_diffusion_fareypell.py)

A composite passing the raw divisor parity test must be \(q r^2\)
with \(q\) prime, \(r>1\), and \(\nu_q(r)\) even. This follows by
factoring the divisor count. Its prime part therefore exceeds the
bound, and \(r<\sqrt{n/(575\cdot10^{12})}\). These restrictions
still admit large repeated factors. They give no measured improvement
in finding primes.

## The exact fundamental unit

We have \(q\equiv17\bmod24\) by reducing \(n\) and removing an odd
square prime to three. Also \(29\nmid q\). Thus \(D=58q\) is
squarefree, \(D\equiv2\bmod8\), and \(K=\mathbb Q(\sqrt D)\) has
ring of integers \(\mathbb Z[\sqrt D]\) and discriminant
\(\Delta=4D=232q\). The norm-one unit
\[
   \epsilon=(r\sqrt q+S\sqrt{58})^2
           =2n-1+2rS\sqrt D
\]
is not a square in \(K\). Its positive square root would put
\(\sqrt q\) in \(K\) by adding the reciprocal and dividing by
\(2r\). The squarefree radicands \(1,q,58,D\) are distinct.
Hence \(\epsilon=\eta^k\) for an odd positive \(k\), where
\(\eta=a+b\sqrt D>1\) generates the positive norm-one units.
There is no unit of norm minus one, since such a unit would
make the positive norm-one generator a square.

The coefficient of \(\sqrt D\) in \(\eta^k\) is \(bU_k\) with
\(U_0=0,\ U_1=1,\ U_{j+2}=2aU_{j+1}-U_j\). Thus \(U_k\) is odd,
and \(\nu_2(b)=u+1\). Since \(s<2^{29}\),
\(\epsilon<4n<2^{2u+67}\), whereas
\(\eta>2b\sqrt D>2^{u+2}\). A cube is already too large, so
\[
          \eta=\epsilon,\qquad
          \log\eta>(2u+2)\log2+\log58>230\,258\,512 .
\]
For fixed \(q\) the generator uniquely determines \(n\) and \(s\).
The same size proof also works for every \(u\ge62\) with the
same bound on odd \(s\).

## The narrow class number is at least eight

Let \(h^+\) denote the narrow class number of \(K\). The following
genus argument spells out the needed lower bound. For primes
\(\ell\nmid2D\) take the signs \((2/\ell)\) and \((\ell/p)\)
for all odd primes \(p\mid D\), where parentheses denote Legendre
symbols. Their product equals \((D/\ell)\) by reciprocity, since
\(D/2\equiv1\bmod4\). Every pattern of product one occurs on a
prime by the Chinese remainder theorem and Dirichlet's theorem
on primes in arithmetic progressions. The prime splits in \(K\).
Choose an integral ideal of norm \(\ell\) at each such prime.

Distinct patterns force distinct narrow ideal classes. Otherwise
the product of one ideal with the conjugate of the other would
have a totally positive generator of norm
\(\ell_1\ell_2=x^2-Dy^2\). This is a nonzero square modulo each
odd \(p\mid D\) and is \(1\) or \(7\bmod8\), since \(x\) is odd.
So all the signs would agree. For composite \(q\) this gives
at least \(2^{1+\omega(q)}\ge8\) classes.

For prime \(q\), both odd ramified primes \(29,q\) are one modulo
four. The same calculation applies to a generator of either norm
sign, giving at least four **ordinary** classes. Since there is
no norm-minus-one unit, \(h^+\) is twice the ordinary class number.
This proves the asserted bound for every \(q\).

## A smoothed upper bound

Write \(T=\sqrt\Delta\), \(\chi=(\Delta/\cdot)\) for the primitive
even quadratic character, and \(E_1(z)=\int_z^\infty e^{-t}\,dt/t\).
The real quadratic class number formula in narrow normalization
and the theta integral give
\[
 h^+\log\eta=T L(1,\chi),\qquad
 T L(1,\chi)=\sum_{j\ge1}\chi(j) W(j/T),\qquad
 W(x)=\frac{\operatorname{erfc}(\sqrt\pi x)}x+E_1(\pi x^2).
\]
For the second equality put
\(\theta(v)=\sum_{j\ge1}\chi(j)\exp(-\pi j^2v/\Delta)\).
The even quadratic theta transformation is
\(\theta(v)=v^{-1/2}\theta(1/v)\) by Poisson summation and the
positive quadratic Gauss sum. Split the integral
\(\int_0^\infty\theta(v)v^{-1/2}\,dv\) at one and apply the
transformation on its first part. The two remaining integrals
over \([1,\infty)\) give the displayed terms. The Mellin identity
follows first for real argument greater than one and then by
continuity at one.

We know \(\chi(3)=-1\). The finite sieve below provides either
one or two further odd primes where \(\chi=-1\). Let \(P\) consist
of these primes together with three. Replace \(\chi(j)\) by
\[
     g(j)=[\gcd(j,58)=1]\,(-1)^{\sum_{p\in P}\nu_p(j)} .
\]
This gives an upper bound on the sum. To see it, group the
powers of each \(p\in P\) into pairs of consecutive exponents
starting at an even exponent. Each group yields up to three
successive differences \(W(x)-W(px)\) in the multiplicative
variable. Every such mixed difference is nonnegative, by
integrating the derivatives in \(\log x\). Indeed for
\(D_0=x\,d/dx,\ z=\pi x^2,\ A=\operatorname{erfc}(\sqrt\pi x)/x\),
\[
 \begin{aligned}
 D_0 W&=-A-4e^{-z},\\
 D_0^2 W&=A+(2+8z)e^{-z},\\
 D_0^3 W&=-A+(-2+12z-16z^2)e^{-z}.
 \end{aligned}
\]
The polynomial in the last line is positive only on
\(1/4<z<1/2\), with maximum \(1/4\). There \(x<0.4\) and
\(A\ge1/x-2>1/2\). Thus replacing the character on each
remaining coprime base by one can only increase the result.

### An explicit error for the unrestricted sum

Define \(F(Z)=Z^{-1}\sum_{j\ge1}W(j/Z)\) and
\(C_0=1+(\gamma-\log(4\pi))/2\), with \(\gamma\) Euler's constant.
For \(Z\ge1\) the following bound suffices.
\[
       |F(Z)-\log Z-C_0|\le (2\log Z+3)/Z .                      \tag{1}
\]
For the first part of \(F\) write
\[
        A_0(Z)=\sum_{j\ge1}\frac{\operatorname{erfc}(\sqrt\pi j/Z)}j
          =2\int_0^\infty e^{-\pi v^2}H_{\lfloor Zv\rfloor}\,dv .
\]
Here \(H_m\) is the harmonic sum with \(H_0=0\). Subtracting
\(\log Z\), dominated convergence gives the limit \(C_0-1\)
using \(\psi(1/2)=-\gamma-2\log2\) in the Gaussian integral.
The harmonic difference is bounded by \(2+|\log v|\) for \(Z\ge1\).
Differentiation and the ordinary Gaussian theta transformation give
\[
   A_0'(Z)=1/Z-1/Z^2+(2/Z)\sum_{j\ge1}e^{-\pi j^2Z^2}.
\]
The last sum lies between zero and \(1/(2Z)\) by the integral
test, so \(A_0(Z)-\log Z-C_0+1\) lies in \([0,1/Z]\).
For the \(E_1\) part of \(F\) compare the decreasing Riemann
sum with \(\int_0^\infty E_1(\pi v^2)\,dv=1\). The loss is
bounded by the integral on \([0,1/Z]\) of \(1-2\log v\), since
\(E_1(\pi v^2)\le1-2\log v\) on \(0<v\le1\). This proves (1).
For \(0<Z<1\), \(0<F(Z)<2\) follows from \(A_0(Z)\le A_0(1)\)
and the same decreasing integral test, so the absolute error
is at most \(2+\log(1/Z)\).

### Applying the bound to the signed model

Put \(g(j)=\sum_{d\mid j}c_d\). The coefficients \(c_d\) are
multiplicative, with \(c_2=c_{29}=-1\), no higher powers of these
two primes, \(c_{p^a}=2(-1)^a\) for \(p\in P,\ a\ge1\), and
zero on all other prime powers. Hence
\[
 \begin{aligned}
 \sum_{j\ge1}g(j)W(j/T)&=T\sum_{d\ge1}(c_d/d)F(T/d),\\
 \delta&=\sum_d c_d/d=\tfrac{14}{29}\prod_{p\in P}\frac{p-1}{p+1},\\
 C&=C_0-\delta^{-1}\sum_d c_d\log d/d\\
  &=1+\frac{\gamma-\log\pi}2+\frac{\log29}{28}
                 +\sum_{p\in P}\frac{2p\log p}{p^2-1}.
 \end{aligned}
\]
All the coefficient sums with logarithmic weights converge
absolutely. The constant formula follows by differentiating
the finite product for \(\sum_d c_d d^{-z}\) at \(z=1\).

Assume \(q\le575\cdot10^{12}\), so \(T<365\,240\,000\) and
\(\log T<20\). The error in replacing the first line by
\(T\delta(\log T+C)\) is less than 520,000. Here are the details.

* Keep exponents through 18 for three. In the case of one extra
  prime \(5\le p\le59\) keep exponents through 12 for \(p\).
  With two extra primes, both at least 61, keep exponents
  through four for each. Every discarded \(d\) exceeds \(T\).
  The sum of \(|c_d|\) in the retained box is at most
  \(\max(4\cdot37\cdot25,4\cdot37\cdot9^2)=11988\).
  By (1), after multiplying by \(T/d\), the individual error
  is at most 43. For \(d>T\), use
  \((T/d)(2+\log(d/T))\le2\sqrt{T/d}\).
* For the tail, the product \(\sum_d |c_d|/\sqrt d\) is below
  21, by multiplying \(1+1/\sqrt p\) for \(p=2,29\) and
  \(1+2/(\sqrt p-1)\) for each \(p\in P\). The omitted geometric
  tail in each of the at most three directions is below 0.0002,
  by substituting \((p,k)=(3,19),(5,13),(61,5)\) into
  \(2p^{-k/2}/(1-p^{-1/2})\). Thus the error from discarded
  indices is below \(2\sqrt T\cdot21\cdot3\cdot0.0002<1000\).

## Finite sieve and numerical contradiction

For \(p\ne2,29\) the condition \((58n/p)=-1\) implies
\(\chi(p)=-1\), including when other primes divide \(r\).
For each \(p\) compute the forbidden classes of \(t\bmod p\)
using \(58n=58(1+58\cdot4^u(6t+1)^2)\). The replay starts
with all residues modulo one, lifts the survivors to successive
prime products, and stops lifting once the product reaches the
number of labels. From then on it uses the actual survivor list.
The first pass leaves 2,097 labels with no witness among primes
5 through 59. On every such label there are two witnesses
through 137. Their maximum first and second primes are 127 and
137, both attained at \(t=2\,028\,500\). The second calculation
checks the witnesses by Euler's criterion and the exponent
\(2u+1\) on the multiplier 29.

For the upper bound put \(T=365\,240\,000\) in the main term,
which is increasing in \(T\). Include three in \(P\) and use
\(1.661\) as an upper bound for the part of \(C\) through three.
For each other prime use its largest possible value. Indeed
\[
      \frac{p-1}{p+1}\left(c+\frac{2p\log p}{p^2-1}\right)
\]
has positive derivative when \(c+1>(p-1)\log(p)/(p+1)\),
which holds here since \(c\) includes \(\log T\).
The following are outward integer bounds from the displayed
formulas. The replay uses 36-digit decimal logarithms.

| Extra prime bounds | Upper bound on \((T\delta(\log T+C)+520000)/8\) |
|---|---:|
| 59 | 229,264,188 |
| 127 and 137 | 230,185,694 |

Both are below the proven lower bound \(230\,258\,512\) on
\(\log\eta\). This contradiction proves the squarefree bound.

The replay checked the unit descent directly in 88 smaller
Pell equations. The final low-priority single-thread M4 run
used 0.1586 internal CPU seconds, 0.41 seconds elapsed and
27,262,976 peak resident bytes. Exploratory sieve runs were
additional. GPU and Colab usage was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B proth_diffusion_fareypell.py
~~~
