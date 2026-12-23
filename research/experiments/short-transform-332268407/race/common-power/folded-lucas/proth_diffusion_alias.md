# What cyclic tags retain about the three requested coefficients

At \(m=332192807\) the contribution with one copy from the
full active product is **\((1,0,0)\)** at the requested indices
\(5,21,29\). Reducing the two input polynomials separately
modulo \(x^7-1\) gives **\((0,0,0)\)** at this same tag degree.
The discrepancy follows from an explicit single contributing
factor and a six-term cancellation.

With independent factor switches, even high tag precision and
pools of periods have exact collisions. The fixed product with
all factors included may admit a special-purpose identity. [Replay](proth_diffusion_alias.py)

## The product and the tag

Use the [Artin–Hasse factors](proth_diffusion_ghost.md) and the
[normalized limits](proth_diffusion_gap.md). Put
\[
 K=m-3,\quad N=29\cdot2^K,\quad
 e_d=d\,8^{w(d)-1},\qquad H(d)=L(d)/d
\]
for odd positive \(d\) of binary weight \(w(d)\). Take
\[
 F(T,x)=\prod_{e_d\le N}\mathcal E(Tx^{e_d})^{-H(d)},\qquad
 S_N(x)=\sum_{\substack{j\ge1\ {\rm odd}\\2^j\le N}} x^{2^j}.
\]
Work over the binary field. The ordinary target sums all
coefficients in \(T\) of
\([x^{u2^K}]S_N(x)F(T,x)\) at \(u=5,21,29\), then takes the
XOR of the three bits. At a fixed \(x\) degree this substitution
\(T=1\) is finite. It gives the original factors \(\phi_d\)
by Frobenius. The XOR is the [raw output at label 29](proth_diffusion_joint.md).

In the ring with \(x^n=1,\ T^{2^b}=0\) the product is determined
by the sums of \(H(d)\bmod 2^b\) in each class of
\(e_d\bmod n\). Indeed identical base factors combine by adding
their exponents, and the \(2^b\)-th power of each base is one.
At \(n=7\) the class is just \(d\bmod7\).

## The full product at degree one in T

Each factor contributes \(x^{e_d}\) at degree one, since \(H(d)\)
is odd. A term of \(S_N\) contributes precisely when
\[
                 d\,2^{3(w-1)}+2^j=u2^K,\qquad w=w(d).
\]
For \(K>9\) every active \(d\) has \(3(w-1)<K\), since otherwise
\(d\le29\) and \(w\le4\). The valuation of the sum forces
\(j=3(w-1)\), so put \(g=K-j=m-3w>0\). Then
\[
        d=u2^g-1,\quad w=g+w(u-1),\quad 4w=m+w(u-1).
\]
Conversely a positive integral \(w\) from this formula works if
\(g>0\) and \(j=3(w-1)\) is odd. At the target only \(u=5\)
works, giving
\[
   w=83048202,\qquad j=249144603,\qquad d=5\cdot2^{83048201}-1 .
\]
This extracts the one-copy contribution without forming the
integer \(d\) or enumerating the factors.

The last possible \(j\) is bounded by \(m+1\), giving
\(\lfloor(m+2)/2\rfloor=166096404\) terms in \(S_N\).
Their residues modulo seven repeat \(2,1,4\), so each block of
six cancels. Hence the image of \(S_N\) is zero. The product
of these separately reduced inputs loses every tagged degree.
More generally the same cancellation applies to any odd period
\(n>1\) with \(2\operatorname{ord}_n(4)\) dividing 166096404.
Enforcing the total degree cutoff before folding would require
the information on which pairs lie beyond the cutoff.

## Switching a pair of weight-two factors

Here vary the on/off settings of factors, keeping \(\phi_1\)
included. A pair of settings exists with identical period-seven
summaries through **332,192,802 bits of \(H\)** and different
output at label 29. The construction works separately for
each of the three coefficients and also for the XOR.

Write \(P=m-6=332192801,\ X=x^8\). Only the terms of
\(S_N\phi_1\) at multiples of eight can contribute. In \(X\)
these start at \(X^3\), by the degree-24 expansion of
[the first factor](proth_diffusion_ghost.md). All the remaining
factors have exponents divisible by eight. Set
\[
  a=332192787,\qquad
  D=u2^P-(a+3+8c)
\]
using \(c=0,7,11\) for \(u=5,21,29\) respectively. For \(c>0\)
include the nonconstant part \(\phi_c-1\). It starts at
\(X^{8c}\). Let \(I\) be the positions of the set bits of \(D\).
Then \(0\notin I\) and
\[
 |I|=P+w(u-1)-w(a+2+8c)=a.
\]
The last three popcounts \(w(a+2+8c)\) are \(15,16,17\)
respectively. All positions from 29 through \(P-1\) belong to
\(I\), and \(P\) is absent.

For each \(i\in I\) take the nonconstant part of the weight-two
factor of index \(d_i=1+2^i\). It starts at \(X^{1+2^i}\).
All these factors are active. Including the first factor and
the optional \(\phi_c-1\), the product starts at
\[
         X^{3+8c+a+D}=X^{u2^P}
\]
with coefficient one. Replacing any \(i\) in the indicated
interval by \(P\) strictly increases this first exponent, so
the target coefficient becomes zero. For \(u=29\) both products
also vanish at the two lower targets, giving a difference
in the final XOR.

For period seven take \(i=P-3\). The two choices of \(d_i,d_P\)
are congruent modulo seven. The [gap valuation](proth_diffusion_gap.md)
gives
\[
 \nu_2\big(H(1+2^k)-L(1)^2\big)=k+4\quad(k\ge2).
\]
Thus the \(H\) values agree modulo \(2^{P+1}\). This also
handles any pool of odd periods with a common positive return
\(h\le P-29\) of 2. Taking \(i=P-h\) gives agreement through
\(P-h+4\) bits in every period. For any single odd period
\(1<n\le2^{28}\) the order of 2 is at most \(2^{28}-1\),
giving at least **63,757,350 bits**.

To obtain ordinary on/off masks, subtract the two constructed
products and expand each shared factor \(\phi_d-1\). The result
is the XOR over common masks of the difference between including
\(d_i\) and including \(d_P\). Since the target bit of this XOR
is one, at least one common mask gives a difference. Its two
settings have identical summaries. Additional tags that coincide
on the exchanged pair preserve this example.

## Any pool of periods for arbitrary masks

Let \(M\) count the active factors of weight at least three.
A summary of a subset of these factors, sufficient to recover
the label-29 bit after adding any subset of the weight-two
factors and the fixed first factor, must distinguish **all
\(2^M\) subsets**. In particular a pool storing \(b_j\) bits
in each of \(n_j\) residue cells satisfies
\[
            \sum_j b_j n_j \ \ge\ M\ >\ 2^{154455841}.
\]
This applies to arbitrary predetermined additive tags as well,
counting every cell. A summary that can combine disjoint inputs
satisfies the stated condition. The bound concerns reuse under
varying masks, even with an unrestricted decoder.

To prove it put \(z=x^{64}\) and \(R=29\cdot2^{m-9}\).
Each high-weight factor begins with \(1+z^{e_d/64}\), and
the positive exponents \(e_d/64\) are distinct by unique odd
part. All are strictly below \(R\) since equality forces
\(d=29,\ K=9\). Two distinct subsets give products whose
difference starts at \(z^j\) for the smallest such exponent
in their symmetric difference.

By the [column construction](proth_diffusion_ghost.md), for each
\(k\ge1\) a product of \(S_N\phi_1\) and nonconstant parts of
weight-two factors, restricted to powers of \(x^{64}\), starts
at \(z^k\) through the required precision when \(k\le R\).
Briefly, after extracting \(X^3\) from the first factor in
\(X=x^8\), selecting high indices by the set bits of \(b\)
adds \(8b+w(b)\) with all further terms at least nine later.
Choose \(b\) so \(8k-3-8b-w(b)\) lies in \([3,11]\), possible
since upward steps are at most nine. The explicit four prefixes
from the factors of indices 3 and 5 in the cited calculation
cover all nine choices with the indicated first term modulo
eight.

Choose \(k=R-j\). Multiplying by the difference above gives
first term \(z^R\) and a difference of one in the final XOR.
Expanding the selected nonconstant parts again supplies an
ordinary common on/off mask that distinguishes the two subsets.
Thus the high-weight summary is injective.

### Size of M

Let \(C_n\) count binary words of total cost \(n\), where 0
costs one and 1 costs four. It satisfies
\(C_0=C_1=C_2=C_3=1,\ C_n=C_{n-1}+C_{n-4}\).
Pad \(e_d\) to \(m+2\) bits. Its word is \(v1\) followed by
\(3w(v)\) zeros, where \(v\) has cost \(m+1\). Conversely
each such \(v\) gives a unique odd \(d\). At \(m\ge19\) it
has length at least five, and \(e_d\le N\) precisely when
\(v\) begins with \(0,10,110\) or \(11100\). The prefix
\(11101\) would exceed the cutoff since the final one follows
it. Removing the \(m-1\) indices of weight one or two gives
\[
      M=C_m+C_{m-4}+C_{m-8}+C_{m-13}-(m-1).
\]

For \(\alpha^4=\alpha^3+1,\ \alpha>1\), the four initial
checks starting at \(n=8\) and \(n=2\) respectively yield
\(C_n>\alpha^{n-2}\) for \(n\ge8\) and
\(C_n<(2/3)\alpha^n\) for \(n\ge2\) by the recurrence.
Put \(l=1.380277569,\ r=1.380277570\), bracketing \(\alpha\)
by substitution. Directed binary powering gives
\[
 l^{m-2}>\tfrac{17}{10}2^{154455840},\qquad
 r^{m+1}<\tfrac32\,2^{154455842}.
\]
The replay carries a 64-fractional-bit mantissa, rounding down
for the lower bound and up for the upper bound at every step.
Using \(1+\alpha^{-4}>5/4\) on the first two summands and
all words for the upper bound gives
\[
        2^{154455841}<M< C_{m+1}<2^{154455842}.
\]

## Checks

The replay enumerates all active indices for \(19\le m\le25\),
checking the count by prefixes and all 21 one-copy answers.
It compares the full binary products under both settings for
the following collisions. Index 1 is included throughout.

| \(m\) | First setting | Second setting | Identical period-seven precision | First triple | Second triple |
|---:|---|---|---:|---|---|
| 10 | All | Omit 7 and 21 | 3 bits | 1,0,1 | 1,1,1 |
| 11 | All | Omit 7 and 21 | 3 bits | 0,0,1 | 0,1,1 |
| 13 | 1,5,17 | 1,5,129 | 8 bits | 1,1,0 | 0,0,1 |

Indeed \(H(7)+H(21)=0\bmod8\), and \(H(17),H(129)\) are
\(169,425\bmod512\). The replay also checks the nonconstant
product construction at \(m=13\) with \(a=7,\ c=11\).
At \(m=10\) all 1,024 high-weight masks give distinct output
vectors across the 256 common weight-two settings.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_alias.py
~~~

One low-priority thread used 0.325 CPU seconds in the script,
1.71 seconds elapsed and 33,783,808 bytes peak resident memory.
