# Centered progressions for the shortened half-product

The [half-product identity](proth_cm58wrapmove.md) introduces a
factor \(1+X^{N+r}\) when summing its rational terms. This factor
can be removed exactly for **every** row \(r\). For odd \(r\) both
signs also merge into one contiguous progression. The unpaired
center matters in one residue class.

At the prize exponent consider the XOR of rows \(1\) through
\(8\,192\) at the prime-test width. On the \(2^{26}\) labels,
exact representation of this prefix requires at least

* 12,712,224 entries in a single periodic table,
* 10,676,000 entries in total across an XOR of periodic tables, or
* order 6,067,672 for a homogeneous constant-coefficient binary
  linear recurrence.

These bounds concern the initial rational rows. Later rows can
cancel them. They give no estimate of the predictive value of
partial sums for primality. [Arithmetic replay](proth_cm58wrapmoveperiod.py)

## Removing the long period

Take \(n=16K+1=17\bmod48,\ N=8K,\ W=2K-2\) and odd
\(1\le h\le4K-1\). Use the binary field and define
\[
 Q_r=(1+X^{2r-1})\prod_{j=1}^r(1+X^j),\qquad
 D=\deg Q_r=r(r+1)/2+2r-1.
\]
Let \(c(t)\) be the periodic continuation of \([X^t]1/Q_r\)
from nonnegative indices. For a sufficiently divisible \(T\),
\(Q_r\mid1+X^T\). The numerator \((1+X^T)/Q_r\) has degree
\(T-D\) and is reciprocal. Thus
\[
 c(-D-t)=c(t), \qquad c(t)=0\quad(-D<t<0).
\]
In the [earlier fixed-row method](proth_cm58wraprows.md) the
lower endpoint fell in this gap. Here we have two indices
\[
 \begin{aligned}
 t_\pm(m)&=m(N+r)+(10K+1\pm h)/2-(2r-1)K-r(r+1)/2,\\
 t_\pm(m)+D/2&=(m-\delta)(N+r)\pm h/2,\qquad \delta=(r-3)/4 .
 \end{aligned}
\]
For \(a=\lfloor(r+1)/4\rfloor\), the exact row contribution is
\[
 U_r=\sum_{m=a}^W\big(c(t_+(m))+c(t_-(m))\big)
           +[r=3\bmod4]\,c(t_+(\delta)).                         \tag{1}
\]
The final term is evaluated only for integral \(\delta\).
An inverted interval \(\sum_{m=a}^W\) denotes the XOR over
\(W+1\le m<a\).

Indeed, for \(m>\delta\) both indices exceed \(-D/2\) since
\(h/2<(N+r)/4\). Ordinary negative coefficients then agree
with the continued ones. For \(m<\delta\) both ordinary
coefficients vanish. At integral \(\delta\) only the plus
coefficient can contribute. In an inverted interval \(m\ge W+1\)
we have
\[
 t_-(W+1)+D=(2K-1)N+r+K+(10K+1-h)/2-1>0.
\]
The indices with \(m<\delta\) are therefore in the zero gap.
If the center is beyond \(W\) then \(r\ge8K-1\), so \(D>h\)
and both center indices are also in that gap.

For odd \(r\) the integer reflection \(m\mapsto2\delta-m\)
interchanges the signs under \(t\mapsto-D-t\). Thus (1) becomes
\[
                   U_r=\sum_{m=2\delta-W}^{W} c(t_+(m)).
\]
For computation split \(1/Q_r\) into partial fractions of odd
root orders \(d\le 2r-1\). A pole of multiplicity \(e\) gives a
coefficient component with period
\(P=d2^{\lceil\log_2 e\rceil}\). Each progression can now be
reduced in length modulo \(2P\) and summed by binary doubling.
The zero gap and reflection apply to the full coefficient
sequence before this split.

## A primitive order seen in just one row

Fix \(h=(n+1)/6\) and a prefix through \(R\). Every prime
\(p\ge5\) with \(R<p\le2R-1\) occurs in only one denominator,
in the factor \(1+X^p\) at \(r=(p+1)/2\), with multiplicity one.
Write \(b_p(x)\) for the parity of the representative of
\(x\bmod p\) between \(-p/2\) and \(p/2\). All fractional
arguments of \(b_p\) are interpreted modulo \(p\).

At a nonidentity \(p\)-th root \(z\), the product of the first
\((p-1)/2\) factors \(1+z^j\) is \(z^{-1/16}\). Its square
is \(z^{(p^2-1)/8}\) by pairing the complementary factors in
\(\prod_{j=1}^{p-1}(1+z^j)=1\). The remaining factor is
\(1+z^{1/2}\). Fourier inversion therefore gives the order-\(p\)
component of \(c(t)\) as
\[
 \sum_{z^p=1,\ z\ne1}\frac{z^{-t+1/16}}{1+z^{1/2}}
     =\sum_{y^p=1,\ y\ne1}\frac{y^{1/2-A}}{1+y}
     = b_p(A),\qquad A=2t+3/8 .
\]
Here \(y=z^{1/2}\). Pair inverses in the middle sum. It is even
as a function of \(A\). For \(0\le A<p/2\), each positive odd
integer \(d<2A\) contributes the sum of \(y^{d/2}\) over
nonidentity roots, which is one. There are \(A\) terms.

At the two actual coefficient indices this gives
\(A=(m+5/8)n\pm h\bmod p\). Define
\[
 \alpha=1-\frac{(r+1)\bmod4}{4},\qquad
 k=(n-4)/8-\alpha \pmod p.
\]
The contribution of order \(p\) to the prefix is
\[
 G_p(n)=[\alpha=1]b_p(h)
           +\sum_{j=0}^{k-1}\sum_{\pm}b_p((\alpha+j)n\pm h).      \tag{2}
\]
Indeed \(a+5/8=\alpha\bmod p\) and \(W+1-a=k\bmod p\).
Every full period of the paired summands cancels. If \(p\nmid n\)
each sign covers all residues, and for \(p\mid n\) the two signs
agree pointwise. Consequently signed representatives of \(k\)
give the same answer under the inverted-interval convention.
For evaluating (2), use
\(b_p(x)=x-\lfloor(x+\lfloor p/2\rfloor)/p\rfloor\bmod2\)
on integer representatives. The two linear terms cancel.
Euclidean floor sums for the two signs take \(O(\log p)\)
arithmetic steps.

## Nonconstancy for unrestricted inputs

As \(n\) ranges over \(17\bmod48\), every residue modulo \(p\)
occurs. Set \(n=4+8\alpha+8k\bmod p\) and compare (2) to its
value at \(k=0\).

* For \(p=3\bmod8\) take \(k=-1\). The new pair has arguments
  \(4/3,5/3\). Their centered representatives sum to three.
* For \(p=7\bmod8\) the same choice gives \(-1,0\).
* For \(p=5\bmod8,\ p\ge13\), take \(k=-1\). The extra pair
  cancels and the center changes from \(13/6\) to \(5/6\).
  The two centered representatives sum to three, obtained by
  adding \(p\) to one numerator and subtracting it from the other.
* For \(p=1\bmod8,\ p>85\), take \(k=-3\). The three pairs
  are \(x\pm5/2\) for \(x=8,24,40\). Both representatives in
  each pair are obtained by subtracting \(p\) from the odd
  numerator before division by two. They differ by five.
* Direct substitution at \(p=5,17,41,73\) gives changed bits
  for \(k=-2,-3,2,-3\), respectively.

Thus \(G_p\) has period exactly \(p\). In the index
\((n-17)/48\), each other order has period dividing a power
of two times its odd order, by the progression lengths and
indices in (1). No other order contains \(p\), so the full prefix
has a period divisible by every such \(p\). Their product has
natural logarithm \(R+o(R)\) by the prime number theorem.

## The actual finite list

On [the prize progression](proth_diffusion_fareypool.md)
\(n_i=1+29\cdot2^{332192807}(3073+6i)^2\) each order \(d\)
for \(R=8192\) gives a sequence of period dividing \(d\) in \(i\).
Indeed \(n_{i+d}-n_i\) contains the factor \(3d2^{332192809}\),
absorbing the denominators of all indices and more than twice
the needed coefficient period. The multiplicity is at most
\(\deg Q_R<2^{26}\).

The replay checked (2) using small modular powers. Every one of
the 872 primes \(8192<p<16384\) changed its bit from label zero
at some \(1\le i\le9\). In ascending order the SHA-256 input
used four little-endian bytes for \(p\), one for \(G_p(n_0)\),
and four little-endian bytes for the first differing label.
The digest was

~~~text
599117c3100caa37d3b349af1b5b1537a2d13a17e3e0eeb65e3361787f94a09e
~~~

The product of these primes has 11,818 bits, their sum is
10,676,000, and \(\sum_p\operatorname{ord}_p(2)=6\,067\,672\).
In the binary shift operator the full prefix sequence has
annihilator
\[
 \operatorname{lcm}_{d<16384,\ d\ {\rm odd}}(1+X^d)
     =\prod_{d<16384,\ d\ {\rm odd}}\Phi_d(X)
\]
of degree \(\sum_d\varphi(d)=54\,396\,641\). Each factorization
is squarefree since \(d\) is odd.

Any exact representation by a recurrence of order \(L\)
extends to agreement for all future labels if
\(L+54\,396\,641\le2^{26}\). The difference obeys the product
recurrence, with initial zeros at least equal to its order.
Otherwise \(L\ge12\,712\,224\). Periodic tables with total
length \(L\) also give a recurrence of order at most \(L\).
For infinite agreement each required prime divides some table
length. One table needs the entire product, and the total length
across several tables is at least the sum of the primes.
For a general linear recurrence, the minimal annihilator
divides the squarefree polynomial above. Its roots must include
one of order \(p\) for each required prime, since the other
orders are prime to \(p\). Such a root has binary conjugacy
orbit of size \(\operatorname{ord}_p(2)\). Summing these degrees
gives the stated recurrence bound.

## Controls and cost

Literal geometric coefficients agreed with (1) on 5,632 rows,
including 3,064 inverted ranges, 2,816 merged odd rows and
1,408 centers. For \(5\le p\le89\) the replay inverted the
original product on nonidentity roots by checking the binary
word against the factors in the cyclic ring. Literal sums
from that word agreed with (2) on 958 representatives.

The final single-thread nice-19 run used 0.099175 internal CPU
seconds, 0.23 elapsed and 18,284,544 peak resident bytes. Earlier
controls were additional. GPU and Colab usage was zero.
Computing the unique order in each selected row leaves other
orders in those rows as well as the rest of the prime indicator.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --python 3.12 python -B proth_cm58wrapmoveperiod.py
~~~
