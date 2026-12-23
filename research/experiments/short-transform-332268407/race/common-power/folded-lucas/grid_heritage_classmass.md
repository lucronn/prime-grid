# Finite bounds for the 127-grid divisor classes

Fix \(P=127,\ M=466410537,\ Y=2^{233205269},\ B=2^{22}\).
A prime q is permitted at f if \(q=x^2+127 f^2 y^2\). The
[quintic condition](grid_heritage_quintic.md) corresponds to \(f=1\),
and the joint quintic and eighth-root condition corresponds to \(f=4\).
At all five levels a prime label \(1+127\cdot2^j\) with even j in the target interval qualifies.

Define
\[
 \nu=\sum_{B<q\le Y}\frac2{q-1},\quad
 m_*=\sum_{B<q\le Y}\frac{2\log q}{(q-1)M\log2},\quad
 m(n)=\sum_{B<q\le\sqrt n}\frac{2\log q}{(q-1)\log n},\quad
 W=\sum_{q>B}\frac2{q(q-1)}
\]
over permitted primes. The uniform column covers every
\(332192806\le\log_2 n\le466410537\), including the two earlier
exponents at the decimal threshold. All bounds are unconditional.
[Arb replay](grid_heritage_classmass.py)

| f | Lower ν | Upper ν | Upper \(m_*\) | Uniform upper \(m(n)\) | Upper W |
|---:|---:|---:|---:|---:|---:|
| 1 | 3.2352567 | 3.2352785 | 0.10000276 | 0.10000387 | 3.83244 × 10⁻⁹ |
| 2 | 1.6175659 | 1.6176085 | 0.05000535 | 0.05000751 | 1.90886 × 10⁻⁹ |
| 4 | 0.8087339 | 0.8088180 | 0.02501053 | 0.02501478 | 9.52766 × 10⁻¹⁰ |
| 8 | 0.4042750 | 0.4044740 | 0.01252490 | 0.01253495 | 4.77355 × 10⁻¹⁰ |
| 16 | 0.2019606 | 0.2024034 | 0.00630538 | 0.00632775 | 2.40278 × 10⁻¹⁰ |

The [cofactor reference sum](proth_cm58depth.md#false-passes) has
upper bound \(R=\exp(\nu)(1+(\nu+2)m(n))-1\), since the sum of
removed log sizes plus the largest removed log size is at most one.
The replay gives uniform upper bounds 37.719, 4.9530, 1.40301,
0.54368 and 0.24141 respectively. At \(f=4\), multiplying W by all
\(2^{26}\) original positions gives less than 0.063940.

To interpret that last figure as an upper bound on expected repeated
factor incidences requires the assumption that each \(q^2\) strikes
each label with probability at most \(2/(q(q-1))\). Interpreting R as
an expected ratio of squarefree composite passes to primes requires
a separate cofactor assumption. The fixed sequence of powers of two
can have very different local behavior from uniform unit residues.
The bounds on sums by themselves do not establish a discovery probability.

For the [previous screen](grid_heritage_rebase.md) at \(B=2^{20}\),
the five ν intervals are [3.2542748, 3.2542995], [1.6270663, 1.6271117],
[0.8134066, 0.8134935], [0.4065999, 0.4068017], [0.2030906, 0.2035363].
The moment upper bounds in the table apply to both cutoffs.

## Classes of odd ideals

Let \(w=\sqrt{-127}\), \(K=\mathbf Q(w)\) with full ring of integers,
and \(\mathfrak p=(11,w-4)\). The class number is five by the
[reduced forms](grid_heritage_quintic.md#the-polynomial-and-the-local-test).
There is no element of norm 11, so this prime generates the class
group. A generator of \(\bar{\mathfrak p}^5\) is \(74+35w\), by
the norm and evaluation of w modulo 11.

Write \(c=2f,\ U=(\mathbf Z/c)^\times\). On elements with odd integral
norm set \(\lambda(x+yw)=(x+y)/(x-y)\bmod c\).
Indeed x,y are integral of opposite parity since an element with both
half-integral coordinates has even norm. This ratio is multiplicative
as \(w^2=1\bmod c\). It is unchanged by multiplication by a rational
odd unit and extends to quotients of elements of odd norm.

For an odd ideal I record the two coordinates
\[
  j\bmod 5,\quad \lambda(\text{generator of }I^5)\in U ,
\]
where \(I\mathfrak p^j\) has ordinary class one. The sign of a generator
is immaterial. Take \(j=-2,-1,0,1,2\), replacing negative powers by
positive powers of the conjugate. Let g be \(11^{|j|}\) and r be 0 at
\(j=0\), and otherwise \(4\) or \(92\) according as \(|j|=1\) or 2,
with the sign of j. Thus \(r^2=-127\bmod g\).

The generator of I times this ideal of norm g is uniquely \(a+b+bw\)
with a positive odd and \(a+(1+r)b=0\bmod g\). Set \(t=1+2b/a\bmod c\).
Then the second coordinate equals \(t^5\lambda(74+35w)^j\). Fifth
power is bijective on U. Every pair of coordinates occurs by taking a
positive odd a and
\[
 b=d a\bmod fg,\quad
 d=(t-1)/2\bmod f,\qquad d=-(1+r)^{-1}\bmod g .
\]
The condition at \(g=1\) is vacuous. This gives \(5f\) classes, with
conjugation acting by inversion. An odd split rational prime has its
two prime ideals in the identity class precisely when it has the
required representation. For a principal generator this is the
condition \(t=1\bmod 2f\), equivalent to \(f\mid b\).

In each class the norm is
\[
 (a^2+2ab+128b^2)/g
 =\big(128(b+a/128)^2+127a^2/128\big)/g .
\]
Counting b in its residue class at fixed odd a up to norm X costs at
most one in error per row. Replacing the decreasing row lengths
divided by fg by half their integral costs at most the initial length
divided by fg. The main term is \(\pi X/(4 f\sqrt{127})\). At \(X\ge1\)
the error is bounded by
\[
 \left(\frac{\sqrt{128g/127}+1}{2}+\frac{2}{f\sqrt{128g}}\right)\sqrt X .
\]
Summing over the five values of j gives less than \(18\sqrt X\).
Summing also over t gives \(18f\sqrt X\).

## Finite part at one

Set \(b=da+fgv\). Write \(Q(a,v)=Aa^2+Ba v+Cv^2\) for the preceding
norm in these variables. Here the middle coefficient B is local to
this paragraph. Its discriminant is \(-508f^2\). To enforce a odd,
take the zeta sum over all nonzero vectors up to sign and subtract
\(2^{-s}\) times the sum for \(Q_e=(2A,B,C/2)\), corresponding to
even a. Both forms have the same discriminant. Reduce each separately
by integral determinant-one changes of variables to \(|B|\le A\le C\).

Put \(\Delta=f\sqrt{127}\). The part of the Laurent constant that
depends on the individual form is
\[
 V(Q)=\frac{\pi^2}{6A}+\frac{\pi\log A}{2\Delta}
 +\frac{\pi}{\Delta}\sum_{v\ge1}
 \frac{2\rho^v\cos(\pi Bv/A)-2\rho^{2v}}
      {v(1-2\rho^v\cos(\pi Bv/A)+\rho^{2v})},
 \qquad \rho=e^{-2\pi\Delta/A}.
\]
The horizontal axis gives \(A^{-s}\zeta(2s)\). For positive v, completing
the square and summing the integrals over the other coordinate gives
\(\sqrt\pi\Gamma(s-1/2)A^{s-1}\Delta^{1-2s}\zeta(2s-1)/\Gamma(s)\).
The difference of the row sum and integral is bounded by the total
variation, summable over v near one. At one the Poisson formula for a
shifted reciprocal quadratic gives the displayed series. Reduction
ensures \(\rho<0.005\). Summing through 11 leaves less than \(10^{-26}\)
per form by the geometric tail.

For each nonprincipal character of \(C_5\times U\), take the Fourier
sum of \(V(Q)-V(Q_e)/2\). Common constants cancel. The result is
\(L_\chi(1)\) for \(L_\chi(s)=\sum_{I\text{ odd}}\chi(I)/(NI)^s\).
The principal residue is \(L_*=5\pi/(4\sqrt{127})\).
Conjugate ideals give real coefficients and the Euler products are
positive at real \(s>1\). For each nontrivial quadratic character the
replay also compares with \(L(1,\psi)L(1,\psi\chi_{-127})\) evaluated
independently by periodic digamma sums. Here \(\psi\) has discriminant
−4, 8 or −8. These characters agree with applying \(\psi\) to the
ideal norm since \((x+y)/(x-y)=x^2+127y^2\bmod 8\).

## From constants to the finite prime sums

Write \(-L_\chi'/L_\chi=\sum\Lambda_\chi(d)/d^s\).
For any nonprincipal character the partial sums of its coefficients
have absolute value at most \(18f\sqrt X\). By partial summation the
tail of \(L_\chi(1)\) after X is bounded by \(3\cdot18f/\sqrt X\),
and the log-weighted partial sum at one is at most \(7\cdot18f\)
in absolute value. The [prime-power estimate](proth_diffusion_fareybudget.md#short-ranges)
gives \(\sum_{d\le X}|\Lambda_\chi(d)|/\sqrt d\le12\sqrt X\).
Expanding the log-weighted sum by convolution with \(\Lambda_\chi\)
therefore bounds \(|\sum_{d\le X}\Lambda_\chi(d)/d|\) by
\(43\cdot18f/L_\chi(1)\). For the principal character use the
\(f=1\) count for all odd ideals. The same [convolution estimate](proth_diffusion_fareybudget.md)
with main term \(L_*X\) gives error at most \(1+14\cdot18/L_*<810\)
about \(\log X\).

Average over characters and write \(\Lambda_0\) for the resulting
nonnegative coefficients, supported on prime ideal powers in the
identity class. Put \(h=5f\). The table gives E such that
\[
 \left|\sum_{d\le e^u}\Lambda_0(d)/d-u/h\right|\le E,\qquad
 \left|\sum_{2\le d\le e^u}\frac{\Lambda_0(d)}{d\log d}
       -\frac{\log u}{h}-C_f\right|\le2E/u .
\]
The second statement follows by partial summation. Taking the Laplace
average as the rate tends to zero identifies
\(C_f=(\gamma+\log L_*+\sum_{\chi\ne1}\log L_\chi(1))/h\), as in
the [determinant-58 calculation](proth_cm58depth.md#evaluating-the-constants).

| f | Minimum nonprincipal \(L_\chi(1)\) | E | \(C_f\) | Euler prefix through \(2^{22}\) | Permitted primes through \(2^{22}\) |
|---:|---:|---:|---:|---:|---:|
| 1 | 0.92385020 | 839 | −0.119815407 | 0.425100305 | 29,488 |
| 2 | 0.92385020 | 1,677 | 0.004274308 | 0.276778787 | 14,718 |
| 4 | 0.92385020 | 3,353 | 0.084656670 | 0.220926557 | 7,288 |
| 8 | 0.77443947 | 7,997 | 0.130660200 | 0.198808606 | 3,592 |
| 16 | 0.69381031 | 17,851 | 0.156002664 | 0.190082105 | 1,748 |

For the prefix subtract all powers of each odd rational prime \(q\le B\).
A split prime whose prime ideal has class order e contributes
\(-2\log(1-q^{-e})/e\). An inert one contributes \(-\log(1-q^{-2})\).
The prime 127 contributes \(-\log(1-127^{-e})/e\) with \(e=\min(f,2)\),
since its generator w has ratio −1. The replay enumerates reduced forms
at \(f=16\), checking that every split prime occurs exactly twice in
inverse classes, then projects to each smaller f. Independent enumeration
of \(x^2+127f^2y^2\) confirms every permitted prime in each prefix.

At \(u=\log Y\) subtracting the full prefix overcharges by less than
\(10^{-25}\) from powers above Y. The remaining higher powers from
\(q>B\) contribute at most \(2\sum_{q>B}1/(q(q-1))\le2/B\). Replacing
\(2/q\) by \(2/(q-1)\) increases the sum by at most \(2/B\), in the
opposite direction. This gives the stated interval for ν. In the
log-weighted version the omitted prefix costs less than
\(2\log B+7\) by the factorial bound. All higher powers above B and
the change of weight each cost less than \(2\sum_{k>B}\log k/(k(k-1))<1\).
Thus \(m_*\) is within \((E+50)/(M\log2)\) of
\(233205269/(Mh)\), and
\[
 m(n)\le1/(2h)+(E+50)/(332192806\log2).
\]

For W the replay adds all permitted primes from B through \(T=2^{26}\)
with upward rounding. Beyond T, each positive lattice point
\((x,dy)\), \(d=f\sqrt{127}\), has a rectangle of width two centered
at x extending from \(d(y-1)\) through dy. Opposite parity of x and fy
makes the interiors disjoint. With \(H=\sqrt T\) all radii in the
rectangle exceed \(H-1-d\) and are at most \(\sqrt q(1+1/H)\).
Integrating the inverse fourth power of radius in that quarter-plane
bounds the remaining contribution by
\[
 \frac{2T}{T-1}\frac{\pi(1+1/H)^4}{8d(H-1-d)^2}.
\]

## Reproduction

The default cutoff is 22 bits. Use the 20-bit option for the previous
grid. The 22-bit run used about 2.13 CPU seconds on one thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_classmass.py --bits 22
~~~
