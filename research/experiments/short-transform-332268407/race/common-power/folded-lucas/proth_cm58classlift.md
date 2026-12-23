# Folded cyclotomic derivatives and a short divisor test

For the [quadratic pool](proth_diffusion_fareypool.md) write
\(n=1+58(2^u s)^2,\ u=166096403,\ s=3073+6i,\ 0\le i<2^{26}\).
An ordinary divisor test for compositeness uses just **32 parity
bits** at a modest cutoff. It has an exact description of all
possible false passes. At full precision 83,073,796 bits suffice
deterministically, or one randomized 128-bit field evaluation has
failure probability below \(2^{-75}\) across the whole pool.

The input uses two arithmetic progressions per bit. Fast evaluation
of the associated Lambert coefficients at the target remains open.
The reduced controls used known factorizations or explicit sieving
of the coefficients. [Single-thread replay](proth_cm58classlift.py)

## Which divisors to count

More generally let \(n\equiv17\bmod24\),
\(3\le h\le\nu_2(n^2-1)\). For \(d>1\) odd put
\(w(d)=\min(h,\nu_2(d^2-1))\), with \(w(1)=h\). Compute
\[
 P_{n,h}(Z)=\sum_{\substack{d\mid n\\1<d<\sqrt n}}Z^{w(d)}
                \quad\text{over }\mathbf F_2.
\]
The two members of a divisor pair have equal weight by reduction
modulo \(2^h\). Thus each nontrivial pair contributes once, with
no coprimality test. The top bin includes all higher valuations.

A prime has \(P_{n,h}=0\). For any \(n\) here, the polynomial is
zero **exactly** under the following two conditions.

1. \(\tau(n)/2\) is odd. Equivalently,
   \(n=p^{4a+1}\prod_{q\ne p}q^{2b_q}\) for primes \(p,q\).
2. Put \(r=p^a\prod_{q\ne p}q^{b_q}\). Then
   \(r^2\equiv1\bmod2^h\).

Indeed \(P_{n,h}(1)\equiv\tau(n)/2-1\bmod2\). If the first
condition holds, choose from each pair the member with \(p\)
exponent at most \(2a\). These members are precisely the divisors
of \(r^2\), including the trivial member 1. For \(r=1\) this
already gives the prime case. Otherwise put \(k=\nu_2(r^2-1)\).
Inside \(r^2\), pair \(d\) with \(r^2/d\), leaving \(r\) fixed.
Since \(\nu_2(r^4-1)=k+1\), paired members agree in every bin
through \(k\) if \(k<h\). The omission of 1 affects only the top
bin, and its partner \(r^2\) has weight above \(k\).
Thus **the first nonzero bin is exactly \(k\)** when \(k<h\).
If \(k\ge h\), all pairs cancel except the pair containing 1.
Its remaining member and the fixed member both contribute at \(h\)
and cancel too.

At the target take \(s_0=83073797\). The [divisor descent](suffix.md)
with \(m=332192807,\ k_0=29s^2<2^{63},\ L=812,\ 4s_0-m=102381\)
excludes every proper divisor \(d>1\) with \(d\equiv\pm1\bmod2^{s_0}\).
Its two inequalities follow from
\[
 102381\ge6+63(2L+1),\qquad
 (102381-126)L\ge65+s_0-102381 .
\]
The cube exception is excluded by \(3\nmid m\).
Consequently \(h=s_0+1\) gives exact detection, since \(r>1\)
is a proper divisor and \(r^2\equiv1\bmod2^h\) forces
\(r\equiv\pm1\bmod2^{h-1}\). For one uniform random
\(Z\in\mathbf F_{2^{128}}\) shared by all labels, the union bound
on accidental zeros of nonzero polynomials is
\(2^{26}h/2^{128}<2^{-75}\). The test can only reject composites.
Any discovery still requires a primality proof.

A two-bit version uses \(P(1)\) and \(P'(1)\).
For a composite \(pq^2\) with distinct primes and full precision,
the two nontrivial pairs have representatives \(q,q^2\) of
consecutive weights. The derivative always rejects that case.

## A shared series and conditional costs of clipping

Exactly one member of each pair is two modulo three. At fixed \(h\)
all bits are supplied by
\[
 P_{n,h}(Z)=Z^h+[x^n]\sum_{\substack{d>0\ {\rm odd}\\d\equiv2\bmod3}}
                    Z^{w(d)}\frac{x^d}{1-x^d}.
\]
The extra \(Z^h\) removes the trivial pair. For \(3\le j<h\),
the residues \(d\equiv 2^{j-1}\pm1\bmod2^j\) give bin \(j\).
Bin \(h\) takes \(d\equiv\pm1\bmod2^{h-1}\).
Combine each residue with \(d\equiv2\bmod3\), giving two
progressions per bin. In particular \(h=34\) uses 64 progressions.
This identity also gives XORs of the output vectors over a group
of labels. Testing each vector for zero is a separate operation.

Put \(Q=2^{h-1},\ B=2^{24},\ T=2^{26}\). After the small sieve
every remaining prime divisor exceeds \(B\).
For \(h=34\), the [earlier assumptions](proth_cm58strict.md)
on individual squares, pairs of distinct squares and fourth powers
give an upper estimate **below \(4.8\cdot10^{-10}\)** for the
expected number of composite passes.

* The case \(r=q\) prime requires \(q\equiv\pm1\bmod Q\).
  Summing \(2T/[q(q-1)]\) along both progressions costs at most
  \(4T\zeta(2)/(Q-2)^2<2^{-37}\).
* Distinct squares cost at most \(0.251579^2/(2T)\) using the
  previous split-prime bound and the joint incidence assumption.
  A fourth power costs at most \(2T/B^3\) by bounding \(1/p^2\)
  by \(1/B^2\) and summing \(1/[p(p-1)]\) over integers.

A stronger assumption gives another estimate for arbitrary repeats.
Suppose each odd \(r>1\) supported on primes above \(B\) has
\(\Pr(r^2\mid n)\le2^{\omega(r)}/\varphi(r^2)\), as with
uniform units and at most two simple roots at each prime.
The bound is at most \(r^{-39/20}\) because
\(2B/(B-1)<2^{24/20}\). Sum over \(r\equiv\pm1\bmod Q\)
to get at most \(5T/(Q-1)^{39/20}\), using
\(2\zeta(39/20)<5\) by integral comparison. This is below
\(2^{-36}\) at \(h=34\), and below \(2^{-98}\) at \(h=66\).
The fixed set of labels has no proved uniformity of this kind.

## The sign as one folded derivative

For odd \(N\) write \(W=X+X^{-1}\) and define
\[
 G_N(W)=X^{-(N-1)/2}\frac{X^N-1}{X-1},\qquad
 C_N(W)=X^{-\varphi(N)/2}\Phi_N(X)\quad(N>1).
\]
Thus \(G_N=\prod_{1<d\mid N}C_d\). These are integral polynomials
and are units at zero and one modulo two if \(3\nmid N\).
Put \(\mathcal L(F)=WF'/F\). At \(n\equiv17\bmod24\),
\[
                  C_n'(1)\equiv [\omega(n)=1]\pmod2 .
\]
Indeed \(G_d(1)=\sin(d\pi/6)/\sin(\pi/6)\) and
\(G_d(-1)=\sin(d\pi/3)/\sin(\pi/3)\) are the characters
\(\chi_4(d)=(-1)^{(d-1)/2},\chi_3(d)=(d/3)\) for \(d\) prime to six.
For either character, Möbius inversion gives value one at
\(C_n\) for at least two distinct factors, and the corresponding
character of \(p\) if \(n=p^e\). In the latter case \(e\) is odd
and \(p\equiv17\bmod24\), so the two values differ in sign.
Use \(C_n'(1)\equiv(C_n(1)-C_n(-1))/2\bmod2\).
This recovers the [class-number bit](proth_cm58ideal.md)
and the [primitive-root sign](proth_diffusion_fareyjoint.md).

### Vanishing orders at zero

For \(n>1\) prime to six define
\[
 r_p=2^{\nu_2(p^2-1)-3},\quad R=\sum_{p\mid n}r_p,\quad
 R_*=\sum_{p^e\parallel n}r_p(2^{\nu_2(e+1)}-1).
\]
Over \(\mathbf F_2\) the following orders are exact.
\[
 \begin{aligned}
 \operatorname{ord}_0(C_n-1)&=
 \begin{cases}
 R &\omega(n)=1,\\
 2R-1 &\omega(n)>1,
 \end{cases}\\
 \operatorname{ord}_0\mathcal L(C_n)&=2R-1,\\
 \operatorname{ord}_0\sum_{d\mid n}\mathcal L(G_d)&=2R_*-1
                    &&\text{for nonsquare }n.                    \tag{1}
 \end{aligned}
\]
The last line removes the primitive restriction, using ordinary
divisors with unit weights. On the prize pool the prime order is
\(2^{332192806}-1\). At composites the order is below \(2^{s_0}\).
In fact \(R_*\le\sum e r_p\). Set \(a_p=\nu_2(p^2-1)-1<s_0\)
by the descent. Since \(a_p-1<\log_2 p\) and
\(2^{a_p-2}/(a_p-1)\le2^{s_0-3}/(s_0-2)\), the bound follows
from \(\log_2 n<332192870<4(s_0-2)\).

For the first two lines use the Dickson polynomial
\(D_p(W)=X^p+X^{-p}\). In characteristic two put \(X=1+t\),
so \(W=t^2/(1+t)\). The factorization
\[
 D_p(W)+W=X^{-p}(X^p+X)(X^p+X^{-1})
\]
has \(t\)-order \(4r_p+2\), hence \(W\)-order \(2r_p+1\).
Since \(C_p^2=D_p/W\), the first nonconstant degree is \(r_p\).
The first odd degree is \(2r_p-1\), by differentiating the
unfolded ratio. Indeed, with \(\beta_d=(-1)^{(d-1)/2}d\) and
\(K(X)=X/(1+X)\),
\[
        \mathcal L(G_d)=K(X^{\beta_d})+K(X)
\]
has \(t\)-order \(2^{\nu_2(\beta_d-1)}-2\) for \(d>1\).
Here \(X\partial_X W=W\), and replacing an exponent by its
negative adds one to \(K\).

Start with the prime of least \(r_p\) and add each new distinct
factor \(q\) by replacing \(F\) with \(F(D_q)/F\).
This is the cyclotomic quotient identity. Its first odd term of
degree \(j\) gives a nonzero difference at \(j+2r_q\). On the
first step, even terms start at degree at least \(r_p\) and their
differences at least \(r_p+4r_q>2r_p-1+2r_q\).
Thereafter the first nonconstant term is odd. Division by a unit
preserves the resulting leading degree. Additional prime powers
act by Dickson substitution of odd index, preserving both orders
because these polynomials have only odd powers and linear term one.

For the last line let \(\sigma_a\) denote substitution
\(X\mapsto X^a\) near one and put \(\Delta=\sigma_5+1\).
Every \(\beta_p\) is \(5^{b_p}\) in the 2-adic units, with
\(2^{\nu_2(b_p)}=r_p\). This follows by lifting through the
groups \(1+4\mathbf Z/2^j\mathbf Z\), generated by five since
\(\nu_2(5^{2^k}-1)=k+2\).
Thus \(\sigma_{\beta_p}=(1+\Delta)^{b_p}\) and
\(\sigma_{\beta_p}+1\) starts in degree \(r_p\) in \(\Delta\).
The operators converge on the Laurent series here because
\(\Delta\) raises order. Since \(\tau(n)\) is even, summing the
formula for \(\mathcal L(G_d)\) amounts to applying
\[
          \prod_{p^e\parallel n}\left(\sum_{j=0}^e
                 \sigma_{\beta_p}^j\right)
\]
to \(K\). The geometric sums start in degrees
\(r_p(2^{\nu_2(e+1)}-1)\). Also \(\Delta K\) starts in \(W\)
degree one and each further \(\Delta\) adds four, by \(D_5\).
This proves (1).

In particular one can read this last vanishing test by counting
all ordinary divisors modulo \(2^{j+2}\), folding opposite classes.
Their parities are all zero exactly when \(R_*\ge2^j\). Indeed
the folded classes are cyclic of order \(2^j\) with generator
five, and their group algebra is
\(\mathbf F_2[\Delta]/(\Delta^{2^j})\).
The valuation bins at the start of this note use far fewer outputs.

### Vanishing orders at one

For at least two distinct prime factors let \(D\) be the largest
\(r\) for which an odd number of distinct \(p\mid n\) satisfy
\(r_p=r,\ p\equiv5,7\bmod12\), or zero if absent. Then
\[
 \operatorname{ord}_1 C'_n=
 \begin{cases}
  4(R-D)+2 & D>0,\\
  4R & D=0 .
 \end{cases}
\]
In particular the first possible order is six.

Set \(X=\zeta Y,\ Y=1+t\), where \(\zeta\) has order three over
\(\mathbf F_2\). Then \(W-1\) has \(t\)-order one. Write
\(H=K(\zeta Y)\), use \(\sigma_a\) on \(Y\) now, and put
\(E=\sigma_{-1}+1,\ E^2=0\). Möbius inversion of the logarithmic
derivative gives the operator
\(\prod_{p\mid n}(\sigma_{\chi_3(p)p}+1)\) on \(H\), up to
an invertible substitution from extra powers. Indeed replacing
\(X^d\) by \(\zeta Y^{\chi_3(d)d}\) in \(K\) costs the constant
\([\chi_3(d)=-1]\), and the exponent normalization contributes
\([(d\bmod4)=3]\). Both sums vanish for multiple distinct primes.

Write the operator as \(A(\Delta)+E B(\Delta)\).
Here \(A=\prod(1+\sigma_{\beta_p})\) starts in degree \(R\).
The negative-degree part of
\[
 \frac BA=\sum_{p\equiv5,7\bmod12,\ p\mid n}
                   \frac{\sigma_{\beta_p}}{1+\sigma_{\beta_p}}
\]
is exactly \(\sum\Delta^{-r_p}\) over the same primes, since
\(\sigma_{\beta_p}=1+\Delta^{r_p}+O(\Delta^{2r_p})\).
Therefore \(B\) starts at \(R-D\) if \(D>0\) and has order at
least \(R\) otherwise.

Finally \(\Delta^jH\) has order \(4j\) and \(E\Delta^jH\)
has order \(4j+2\). To see this, \(\Delta H\) has order four
and \(EH=(Y+Y^{-1})/(1+Y+Y^{-1})\) order two. Every result \(f\)
satisfies \(Yf'=f+f^2\). At positive even leading degree this
forces the next coefficient to equal the leading one. Substitution
\(t\mapsto t+t^4+t^5\) and subtraction then raise the order by
exactly four. The two progressions of degrees are disjoint.

## Why high precision on the raw polynomial stalls

For odd \(N,N'\) prime to three with \(3\mid N-N'\), put
\(m=\nu_2(N-N')\ge b+3\), \(b\ge1\). The first differing
Taylor degrees modulo \(2^b\) are exact.

| Functions | At zero | At one |
|---|---:|---:|
| \(G_N,G_{N'}\) | \(2^{m-b-1}\) | \(2^{m-b}\) |
| \(\mathcal L(G_N),\mathcal L(G_{N'})\) | \(2^{m-b}-1\) | \(2^{m-b+1}\) |

Work in the quadratic algebra \(X^2-WX+1=0\), free over the
power series ring in the local coordinate. At zero
\(X^4-1=W^2X^2-2WX\); at one,
\(X^3+1=(W-1)((W+1)X-1)\), so \(X^6-1\) starts in degree two
modulo two, as does \(X^4-1\) at zero.
For a multiple \(a\) of 12 with \(l=\nu_2(a)\ge b+2\),
\(X^a-1\) has respective orders \(2^{l-b}\) and \(2^{l-b+1}\)
modulo \(2^b\), with initial coefficient \(2^{b-1}\) times a unit.
Indeed in \((1+J)^{2^e}-1\) use \(J=X^4-1\) or \(X^6-1\)
and \(e=l-2\) or \(l-1\). The first surviving binomial index
is \(k=2^{e-b+1}\), with coefficient valuation \(b-1\). All
other surviving indices are at least \(2k\), and at degree
\(2k\) the term from index \(2k\) vanishes since the linear
coefficient of \(J\) is even. Odd powers preserve the result.

Let \(N>N'\) and \(a=(N-N')/2\). Subtraction gives
\[
 (W-2)(G_N-G_{N'})=
 (X-1)X^{-1}(X^{(N'+1)/2}+X^{-(N-1)/2})(X^a-1).
\]
The prefactor before \(X^a-1\) is a unit at one. At zero modulo
two it has order one in \(W\), since \((N+N')/2\) is odd
and \((X-1)^2=XW\bmod2\). Its possible constant part divisible
by two contributes only from twice the computed precision order.
For the logarithmic difference, clearing \(X-X^{-1}=2X-W\)
and \((X-1)^2=X(W-2)\) gives
\[
 (2X-W)(W-2)(\mathcal L(G_N)-\mathcal L(G_{N'}))
       =W\cdot(\text{unit})\cdot(X^{2a}-1)\pmod{2^b}.
\]
The terms proportional to \(N-N'\) or \(a\) vanish.
At one both cleared factors are units. At zero divide by expanding
\((W-2X)^{-1}=W^{-1}\sum_{j=0}^{b-1}(2X/W)^j\) and likewise
for \(W-2\). Each extra \(2^j\) multiplies the starting order
of \(X^a-1\) or \(X^{2a}-1\) by \(2^j\) while losing only \(j\)
degrees, so the leading terms above survive. This proves the table.

Every two target labels agree modulo \(3\cdot2^{332192810}\)
because odd squares agree modulo eight. The same congruence
persists for integral polynomial probe indices, whenever the
output indices are odd and prime to three. Products and inverses
of the unit series through the common precision preserve agreement.
Thus even very high raw precision can hide the primitive derivative.
The divisor-dependent indices in the preceding tests require
additional information.

## Controls

Direct folded polynomial division through \(n=2047\) verified 682
orders, including 359 with multiple distinct factors, 85 prime-sign
comparisons, and 668 nonsquare all-divisor products. Integer
recurrences at the two centers verified 120 lift comparisons.
Progression sieving verified 85 independent Lambert extractions.
On 384 constructed repeated-factor shapes, all 1,146 cutoff
checks matched the exact prediction.

At \(u=9,\ s=3073+6i,\ 0\le i\le11070\), all 1,791 primes
passed. Of 9,280 composites, the clipped outputs for
\(h=3,4,5,6,7\) retained respectively **16, 6, 6, 3, 0**.
The two-bit version also retained zero composites here.
For comparison the 256 folded classes of (1) retained 59.
A larger-multiplier control at \(u=112,\ s=795119468394792699607849\)
has \(n=pq^2\), \(p\) prime and \(q=77309411329=1+9\cdot2^{33}\)
prime. Its two nonzero bins at full precision are 34 and 35,
so the 32-bit test passes it. This multiplier exceeds the target
range. The final replay took 0.827 internal CPU seconds, 1.86
elapsed seconds and 28,344,320 peak resident bytes on one thread.
GPU use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58classlift.py
~~~
