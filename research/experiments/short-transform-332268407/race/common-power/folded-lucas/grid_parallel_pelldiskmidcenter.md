# A shared coefficient window for 100,000,001-digit candidates

Two independent sieves agree on **15,190,681 survivors** among
134,217,728 candidates. All the representation counts now lie in
one interval of 58-bit offsets. A shift by 639 isolates two survivors
in a common polynomial. Each of their counts needs just one coefficient
after 21 neighboring contributions were proved zero. The two coefficient
values and both primality results remain unknown.

The [full-size arithmetic check](#two-full-size-squarings) reached depth
51 on the first survivor. Each of two squares took about 0.81 CPU
seconds. The one-year budget for the current generator and independent
check allows 0.0747 seconds per square even with free selection.

[Calculation and replay](grid_parallel_pelldiskmidcenter.py) ·
[Independent sieve](grid_parallel_pelldiskmidcentercheck.py) ·
[Native check](grid_parallel_pelldiskmidcentercheck.cpp) ·
[Projection test](grid_parallel_pelldiskmidcenterfold.md) ·
[Primality certificate](grid_parallel_pelldiskmidcenterproof.md) ·
[Signed reduction](grid_parallel_pelldiskmidcentersquare.md)

## The progression

Take \(q=166096408,\ Q=2^q,\ t=2^{q/2},\ 0\le j<2^{27}\).
Define
\[
 d=27+50j,\quad c=d^2-10,\quad k=(Q+c)/25,\quad N_j=1+kQ.
\]
The identity \(25N_j=(Q-5)^2+Qd^2\) removes the mixed term
in the [previous progression](grid_parallel_pelldiskmidnine.md#forcing-an-odd-coordinate).
Since \(t=16\bmod25\), the integers
\[
 a=(3(Q-5)-4td)/25,\qquad b=(4(Q-5)+3td)/25
\]
satisfy \(a^2+b^2=N_j,\ b=4\bmod8\), and \(k=7\bmod8\).
The labels increase strictly. Using \(0<c<2^{66}\) gives
\(1<25N_j/Q^2<1+2^{-64}\). Ball arithmetic puts
\(\log_{10}N_j\) between 100000000.56214569433 and
100000000.56214569434. Since \(1<\sqrt{N_j}<Q/4\), a square
would require a root in this interval equal to \(\pm1\bmod Q/2\).
An odd power \(u^e=N_j,\ e\ge3\) would force \(u=1\bmod Q\)
because the geometric quotient is odd. Both cases are impossible.

Let \(A(n)\) count positive odd pairs \(x,y\) with \(x^2+8y^2=n\)
modulo two. Equivalently this is \([z^n]\Delta^9\) over the binary
field, with \(\Delta=\sum_{x>0,\ x\text{ odd}}z^{x^2}\).
The [reciprocity and parity arguments](grid_parallel_pelldiskmidnine.md#exact-parity-and-false-hits)
apply because the same Gaussian norm, residue and proper-power
conditions hold. A prime has \(A(N_j)=1\). A composite with this
bit set has the form \(P u^2\) for a prime P. Imposing
\(\gcd(x,y)=1\) inside the parity count gives the exact prime
indicator on this family. The independent proof uses
\(2^{25(N_j-1)/4}=-1\bmod N_j\).

## What the sieves checked

At an odd prime \(p\ne5\) with \(p=1\bmod4\), solve
\(d=\pm i(Q-5)/t\bmod p\) with \(i^2=-1\bmod p\). For \(p=3\bmod4\)
both \(Q-5\) and d must vanish. Through \(T=71582789\) this
happened only at 251 with \(j=135\bmod251\). At five direct
division gives \(j=0\bmod5\). The other implementation used
\(a=\pm i b\bmod p\) at split primes and checked both coordinates
directly at inert hits.

Both masks, packed in increasing j with low bit first, have SHA-256
`93b91051491f38e3438260dce0f356056a0c51db8e520a5553e8fc29aee35783`.
The native pass also checked \(\gcd(d,Q-5)=1\) for every survivor.
Thus a survivor has no prime divisor \(3\bmod4\), including primes
above T. The first survivor is \(j=19,\ d=977,\ c=954519\).
One native run used 2.05 CPU seconds for the mask and 4.64 for
the gcd check. The Python and NumPy sieve took 3.41 CPU seconds.

## One interval of addresses

Restrict \(u\in[-Q/128,Q/128),\ v\in[-Q/32,Q/32)\) and take
\(x=32u+11,\ y=4v+1\). Each positive odd solution has exactly one
choice of signs in this rectangle. Indeed \(x^2=57\bmod64\)
forces \(x=\pm11\bmod32\), and \(|y|<Q/8\) by the norm bound.
Then
\[
 x^2+8y^2=129+64(g(u)+h(v)),\qquad
 g(u)=16u^2+11u,\quad h(v)=2v^2+v.
\]
In the binary field put
\[
 \begin{aligned}
 D&=Q/8,\quad \beta=7D/8-2,\quad P=D/4,\\
 S&=(D+68)/25,\quad r_j=j(25j+27)/2,\\
 F(X)&=\left(\sum_u X^{g(u)}\right)\left(\sum_v X^{h(v)}\right),\\
 T(Y)&=\sum_{m\ge0}\left([X^{Dm+\beta}]F\right)Y^m .
 \end{aligned}
\]
Here T denotes the section polynomial. The rectangle gives
\(x^2+8y^2<3Q^2/16\), so \(\deg T<3D/16<P\).
For an offset i write \(M_i=1+Q(Q+719+200i)/25=1+Q(7+8(S+i))\).
Substitution gives
\[
 B_i=[Y^{S+i}]T=A(M_i),\qquad B_{r_j}=A(N_j).
\]
The same rectangle bound covers all i between the extreme offsets.
There are 225,179,979,825,020,928 consecutive positions including
both ends, about 25 PiB for a packed dense bit array. Only the
specified offsets are candidate labels.

## Two orientations

Work modulo \(Z^P\). Frobenius gives \((1+Z)^P=1\).
For a common origin shift h define
\[
 V_h(Z)=(1+Z)^{S+h-1}T((1+Z)^{-1}),\qquad
 H_h(i)=[Z^{P-1-i}]V_h .
\]
Use \(a\subseteq i\) for containment of binary one-bits.
For \(0\le i<W\) with W a power of two and \(0\le S+h\le P-W\),
\[
 H_h(i)=\bigoplus_{a\subseteq i} B_{h+a},\qquad
 B_{h+i}=\bigoplus_{a\subseteq i} H_h(a).
\]
Expand each monomial with exponent \(S+h-1-m\bmod P\).
By Lucas' theorem the coefficient at \(P-1-i\) is one precisely
when that exponent equals \(P-1-a\) for some \(a\subseteq i\).
The degree and interval bounds force \(m=S+h+a\).
Applying the same subset sum twice cancels all strict subsets.

At \(h=0,\ W=2^{58}\), use a second polynomial
\((1+Z)^{-S-W}T(1+Z)\) for the reversed order. Its coefficient
at \(P-1-i\) sums \(B_{W-1-a}\) for \(a\subseteq i\).
An address with b ones costs \(2^b\) terms forward or \(2^{58-b}\)
in reverse. The sum over all trial survivors falls from
133,015,249,643,171,968 to 2,189,760,148,140,160 when using
the shorter formula at each address. These counts include
duplicates and assume the high coefficients of both polynomials
are available. Their ratio of 60.74 measures only terms read.

## Isolating two survivors

The only survivors with five ones in their original offsets are
\(j=19,38\). None has fewer. Each takes 32 terms in the original
forward formula. A common shift \(h=639\) gives the exact identities
\[
 A(N_{19})=H_{639}(4130),\qquad A(N_{38})=H_{639}(17924).
\]
There are seven strict subsets of 4130 and fifteen of 17924.
They share the empty subset. The replay checks the 21 distinct
offsets \(i=639+a\) by modular arithmetic on \(M_i\). These
neighbors need not have the Gaussian representation of a label.

* A prime \(p=5,7\bmod8\) occurring exactly once is inert in
  \(\mathbb Z[\sqrt{-2}]\), excluding any representation.
* Otherwise the replay exhibits a squarefree divisor \(L=1\bmod8\)
  with each prime occurring exactly once and a small prime r for
  which \(LM_i\) is a quadratic nonresidue. In particular \(M_i/L\)
  is nonsquare. For \(i=643\) take \(L=3\cdot19\). Here
  \(M_i=6\bmod9,\ M_i=323\bmod361,\ 57M_i=3\bmod5\).

For the second case, assume there is a representation and use
unique factorization in \(\mathbb Z[\sqrt{-2}]\). Write the element
as \(\alpha\gamma\) with norms \(L,M_i/L\), respectively. The
norms are coprime. Both are \(1\bmod8\), so both imaginary
coefficients are even. Conjugating just \(\alpha\) preserves the
imaginary coefficient modulo four and hence odd y. On classes
up to sign and full conjugation, a fixed point would force one
factor to be real or purely imaginary. Odd nonsquare norms rule
out both. The involution proves \(A(M_i)=0\). An independent
congruence check reproduced every exclusion.

This isolates two bits algebraically. Both still require a coefficient
of degree near \(2^{166096403}\). No value or prime follows solely
from the exclusions.

## Controls and selection cost

For smaller even q, choose the unique odd \(d_0\) in \([1,49]\)
making the Gaussian numerators divisible by 25, then use
\(S=(D+(d_0^2-185)/8)/25,\ r_j=j(25j+d_0)/2\).
A direct sweep lifts \(y^2=(1+7Q-x^2)/8\bmod Q\) with the required
sign and clips to the rectangle. Independently, a lookup of h(v)
modulo D supplies the partners for g(u). The lookup is unambiguous
because \(h(v)-h(w)=(v-w)(2v+2w+1)\). Binary subset transforms
recover the coefficients in each order.

Both orientations agreed at **110,834 positions** for even q from
14 through 26. The replay also tests the shifted windows where
they fit. Of 164 labels, 20 had odd parity and 18 were prime.
Primitive parity agreed with primality on all 164. A further 9,216
labels at \(q=48,88,\ldots,368\) with the actual d progression
gave 177 primes. Direct powering and FLINT agreed throughout.

At prize size the direct sweep still needs \(Q/64=2^{166096402}\)
visits. A [cyclic projection](grid_parallel_pelldiskmidcenterfold.md)
gave 167 apparent hits, including a proven false hit at \(j=68\).
For the previous progression, a [shared lift](grid_parallel_pelldiskmidjumpzero.md)
reduces the exponent to 110,730,954, still infeasible. The
[rank bound](grid_parallel_pelldiskmidliftgeom.md) covers a particular
way of storing all continuations.

## Conditional selection estimate

Apply the [25-answer search](grid_parallel_pelldiskmidnine.md#selection-with-one-proof-attempt)
on \(C=15190681\) trial survivors. Each answer is the parity over
an arbitrary requested subset. The following assumptions about
unknown values on this fixed list are unverified.

* The prime count X has mean \(\mu\ge110C/10^9=1.67097491\).
* \(E[X(X-1)]\le1.30\mu^2\).
* For each survivor and each prime \(p>T\), the probability of
  \(p^2\mid N_j\) is at most \(2/(p(p-1))\).

Every composite mark needs a square divisor above the screen.
The gcd check lets us remove inert primes from the
[large-square estimate](grid_parallel_pelldiskodds.md#large-squares-and-the-resulting-estimate).
For 1,937,530 such primes in \((T,2T]\), subtract a lower bound
on their contribution using the largest inert prime of each segment.
This leaves \(1.588392773312\cdot10^{-9}\) per survivor, or
0.024128768 expected composite marks at most under the model.
The conditional lower estimate for selecting a prime in one
attempt is **50.1581%**. The search requires exact answers to
the subset queries. Their time cost remains unknown, so this
percentage gives no one-year forecast.

## Two full-size squarings

The [full-size replay](grid_parallel_pelldiskmidcenterfull.py) uses the
first survivor \(j=19\), with 332,192,812 bits in N. The early chain
consists of pure squarings. To compute an independent reference
at depth m, write \(2^m=hq+r\), so the residue is \(2^r Q^h\bmod25N\).
Use \(L_0=0,\ L_1=1,\ L_{a+2}=-cL_{a+1}-25L_a\). Since
\(Q^2+cQ+25=25N\),
\[
 \begin{aligned}
 Q^h&=L_h Q+L_{h+1}+cL_h\bmod25N,\\
 L_{2h}&=L_h(2L_{h+1}+cL_h),\\
 L_{2h+1}&=(L_{h+1}-5L_h)(L_{h+1}+5L_h).
 \end{aligned}
\]
The recurrence matched 180 small modular powers. It constructs the
depth-49 input at 332,192,816 bits. Two signed squares then took
0.828164 and 0.796403 CPU seconds. Recomputing depth 51 by the
recurrence took 4.77589 CPU seconds and gave the same residue
modulo \(25N\). Reduced modulo N, its 332,192,809 bits have SHA-256
`f5ba3ca9b5e8e415c5ce6bbbe3c7638b9947bd93f7269f3a757cde83cd065955`
in minimal big-endian bytes. The exact recurrence grows with
\(\lfloor 2^m/q\rfloor\), limiting this check to early depths.

The [proof schedule](grid_parallel_pelldiskmidcenterproof.md#witness-and-verification)
needs 242,410,950 squares to save the witness and 332,192,813
to finish. Independent verification adds 89,781,863 for a total
of 421,974,676. A 365-day year allows 74.734 ms per square before
selection or overhead. The two samples average 812.284 ms on one
CPU core. The [2.67× reduced-size improvement](grid_parallel_pelldiskmidcentersquare.md)
and the [previous generator benchmark](grid_parallel_pelldiskmidproduce.md)
use much smaller operands. Sustained GPU throughput remains unmeasured.
