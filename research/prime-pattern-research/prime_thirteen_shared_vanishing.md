# A bound on any 85,000 sites at prefix 44

At least **4,915,001 of 5,000,000** sites have an error of magnitude
at least $2^{302000000}$ after the polynomial adjustment defined
below. The 84,999 possible exceptions can occur anywhere in the
list. The proof allows the polynomials to be chosen after seeing
all residues.

This appendix to [the shared power](prime_thirteen_shared_power.md)
concerns a single state of the calculation. It bounds the magnitudes
of literal errors. A compressed description could take fewer bits.
The bound gives no primality decisions or timing advantage.

## Inputs and claim

Let $P$ be the product of all primes from 5 through $10^8$ and
$F=P2^{187940951}$. Put $H=332192750$ and $M=5000000$. Use

$$
u_j=10^{17}+14933623+6j,\qquad N_j=1+Fu_j,\qquad 0\le j<M.
$$

The [certified leading interval](prime_thirteen_hulls.md#the-shared-screen)
is $C\,10^{99999930}\le F<(C+1)10^{99999930}$ with

~~~text
C = 19557905294721607714413136220326050730373608868847064
~~~

It gives $2^H<F<2^{H+1}$. The first 44 binary digits of $F/2$
give the integer $L_0=13915735428593$. Write $X=3^{L_0}$.
The bit length of $X$ is $b=22055918824277$ and
$d=\lfloor\log_F X\rfloor=66394$. In particular
$d(H+1)<b-1$ and $b<(d+1)H$. Every $u_j$ is 5 modulo 6 and lies
between $2^{56}$ and $2^{57}$, so $2^{H+56}<N_j<2^{H+58}$.

Choose integer polynomials $U,V$ of degree at most $h=8192$.
Every coefficient of $U$ has magnitude below $2^{2(H+60)}$.
Require $V\ne0$. Its lowest nonzero coefficient has magnitude
below $2^{32}$ and every later coefficient has magnitude below
$2^{64}$. Let $s$ be the order of vanishing of $V$ at zero, so
$0\le s\le h<d-2$. For each site let $e_j$ be the centered
remainder of $XV(u_j)-U(u_j)$ modulo $N_j$. No invertibility
assumption on $V(u_j)$ is needed. The special case $V=1$, $U=0$
bounds the centered residues themselves.

Suppose $n=85000$ distinct sites all satisfy $|e_j|<2^{302000000}$.
Index these sites by $i$ and denote their original indices by $j_i$.
Below, $u_i,N_i,e_i$ refer to these selected sites. Put
$m=d+h=74586$, $k=m+1$ and $L=2600000$.

## Find small integer weights

Map each integer vector $0\le c_i<2^L$ to its $m$ sums
$\sum_i c_i\binom{j_i}{q}$ for $0\le q<m$. Each sum takes at most
$n2^L\binom{M}{q}$ values. For $q>0$, using Euler's number $e$,

$$
\log_2\binom{M}{q}
\le q\log_2(eM/m)+q\log_2(m/q)
\le 8q+1.45(m-q).
$$

Here $eM/m<256$, $\log_2 e<1.45$ and $\ln x\le x-1$.
As $n<2^{18}$, the base-two logarithm of the number of possible
outputs is at most

$$
m(L+18)+9.45\binom m2<nL.
$$

Two vectors agree on every sum. Their nonzero difference $\alpha$
satisfies $|\alpha_i|<2^L$ and $\sum_i\alpha_i u_i^q=0$ for
$0\le q<m$. This follows because the binomial polynomials form
a basis over the rationals and $u_i$ is affine in $j_i$.

Define

$$
D_i=\prod_{\ell\ne i}(u_i-u_\ell),\qquad
R(t)=\sum_i\alpha_i\prod_{\ell\ne i}(t-u_\ell).
$$

At least one $R(u_i)=\alpha_iD_i$ is nonzero. Expanding
$R(t)/\prod_i(t-u_i)=\sum_i\alpha_i/(t-u_i)$ at infinity, the
first $m$ coefficients vanish. Thus $\deg R\le n-m-1=n-k$.
Write $R(t)=t^a B(t)$ with $B(0)\ne0$. Then $B$ has integral
coefficients, each of magnitude below
$n2^L2^{57n}<2^J$, where $J=7445018$. Indeed each product
in $R$ has sum of absolute coefficients $\prod_{\ell\ne i}(1+u_\ell)$.
The weights

$$
w_i=\frac{B(u_i)}{D_i}=\frac{\alpha_i}{u_i^a}
$$

retain the bound $|w_i|<2^L$ even when $R(0)=0$.

## Bound the common denominator

The denominator of $w_i$ divides both $|D_i|$ and $u_i^a$.
For a prime $p$ in the common denominator, take an index $i$
where this prime has its largest denominator valuation. Then
$p\mid u_i$ and $p\ge5$. In counting $v_p(D_i)$, the number
of other $u_\ell$ congruent to $u_i$ modulo $p$ is bounded by
$\sum_j v_p(u_j)$ over selected sites. For each $r\ge2$ at most
$\lfloor(M-1)/p^r\rfloor$ other indices are in the same class
modulo $p^r$, because 6 is invertible there.

Summing with weights $\log_2 p$ gives an upper bound on the
logarithm of the least common denominator,

$$
\sum_i\log_2 u_i + M\sum_{p\ge5}\frac{\log_2 p}{p(p-1)}
<57n+M=9845000.
$$

For the last inequality, extend the sum to all integers from 5.
In natural logarithms the sum telescopes to
$\ln(5)/4+\sum_{r\ge5}\ln(1+1/r)/r$.
The series is at most $\sum_{r\ge5}1/r^2\le1/4$, and
$(\ln 5+1)/4<\ln2$.

## The weighted integer quotients

Set $z=-1/F$, $r=d-s$ and $A(t)=XV(t)-U(t)$. Consider

$$
S=\sum_i w_i u_i^r\frac{A(u_i)-e_i}{N_i}.
$$

Each quotient is integral. Consequently $S$ either equals zero
or has magnitude above $2^{-9845000}$. To compute the same sum
another way, let $Q(t)=B(t)t^r A(t)$, of degree at most $n-1$.
The polynomial $(Q(t)-Q(z))/(1+Ft)$ has degree at most $n-2$.
Its values at $u_i$ sum to zero with weights $1/D_i$ by comparing
the highest coefficients in Lagrange interpolation. Partial
fractions of $1/\prod_i(t-u_i)$ at $z$ give
$\sum_i1/(D_iN_i)=(-F)^{n-1}/\prod_iN_i$. Hence

$$
S=T-E,\qquad
T=\frac{(-F)^{h+s+n-k} B(z) A(z)}{\prod_i N_i},
\qquad E=\sum_i w_i u_i^r\frac{e_i}{N_i}.
$$

The factor $B(z)$ has magnitude between $1/2$ and $2^{J+1}$,
since $B(0)$ is a nonzero integer and the tail has magnitude at
most $2^J/(F-1)$. Likewise $|(-F)^s V(z)|$ lies between $1/2$
and $2^{33}$. The bound
$2(H+60)+1+h(H+1)<b-4$ gives $F^s |U(z)|<2^{b-4}$.
Thus $X/4<|(-F)^s A(z)|<2^{b+34}$. Substitution yields

$$
\begin{aligned}
\log_2|T| &> b-1+(h+n-k)H-3-n(H+58)=-23741977,\\
\log_2|T| &< b+(h+n-k)(H+1)+34+J+1-n(H+56)=-16108315,\\
|E| &< 2^{18+L+57d+302000000-(H+56)}=2^{-23808330}.
\end{aligned}
$$

So $0<|S|<2^{-16108314}$. This contradicts the common denominator
bound and proves the claim.

## Independent checks

Run [the standard-library replay](prime_thirteen_shared_vanishing.py)
from this directory.

~~~sh
/usr/bin/time -l nice -n 19 python3 -B -W error prime_thirteen_shared_vanishing.py
~~~

Starting from the certified interval for $F$, integer squaring
with outward rounding to 192 significant bits checks the prefix
and both bit lengths. The remaining bounds use integer and
rational arithmetic. The replay checks the weighted identity,
moment cancellations and denominators on 1,664 reduced examples,
including 1,312 with $a>0$. These examples prescribe the polynomial
and recover integral weights by scaling. The large vector exists
by the counting argument. The replay uses no search for it.

On one low-priority M4 thread with Python 3.14.6 the run used
0.20 user seconds, 0.01 system seconds and 0.22 elapsed seconds,
with peak resident memory 18,415,616 bytes.
