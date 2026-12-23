# Distinct radii and a direct cancellation in the \(D\) scan

Use the [interval scan](proth_diffusion_fareycap.md) at
\(h=83048201,\ k+\ell=h+1,\ K=2^k,\ P=2^\ell\).
Take \(C=p=1,\ P/2\le D=x+y\le P\), so \(D\) is the shorter
axis since \(D(y+z)=P^2+y^2\).

* At \(k=3\) every legal \(D\) with a nonempty residue list gives
  a **different squarefree part** of \(K^2D^2-P^2\).
  There are more than \(2^{83048155}\) such groups.
* At \(\ell=55365467,\ k=27682735\), at least \(2^{13841362}\)
  groups have **odd correction parity after summing all their
  nodes**. Their radii have at least \(2^{13841361}\) squarefree
  parts.

These are counts for memoization by rational multiples of square
roots. In this very family one can bypass the roots. At each
node the correction is simply
\[
       [\,z>(2K-1)x,\quad z-(2K-1)x\equiv1\bmod32\,].           \tag{1}
\]
The sum over different nodes is open.
[Replay](proth_diffusion_fareyradical.py)

## Why a single inequality suffices

At fixed \(D\), \(0<y<D\) must be even and satisfy
\(y^2\equiv-P^2\bmod D\). Each such \(y\) gives a distinct
legal node by \(x=D-y,\ z=(P^2-xy)/D\), with \(z>y\) since
\(D\le P\). In particular \(D\) is odd, all its prime divisors
are \(1\bmod4\), and \(3\nmid D\).

Orient the correction by positive \(C=1\). With \(s\) the
integer in the interval formula, the row has
\(A=s^2-K^2,\ B=A+1+2s\). Its value \(\rho\) satisfies
\[
       D\rho=(y+sD)^2+P^2-K^2D^2.
\]
The residue test is \((y+sD)^2\equiv\pm D\bmod32\).
As \(D\equiv1\bmod4\), it requires \(D\equiv1\bmod8\), and then
exactly two classes of \(s\bmod16\) work, both odd. Indeed
the odd squares modulo 32 are \(1,9,17,25\), each from two
opposite residues modulo 16.

Start with \(|y+sD|<KD\), which gives \(-K\le s<K\).
Exactly \(K/4\) of these integers satisfy the residue condition
when \(D\equiv1\bmod8\), an even number. The true radius lies
strictly between \((K-1)D\) and \(KD\) because
\((P/D)^2\le4<2K-1\). The only odd index that can drop is
\(s=K-1\). Its value is \(z-(2K-1)x\), odd and congruent to
\(x+z\equiv1\bmod4\), so a discarded marked row contributes
exactly (1). There is always at least one hit before taking
parity for each legal \(D\equiv1\bmod8\). For \(D\equiv5\bmod8\)
the residue list is empty and (1) also vanishes.

## A real quadratic norm bound

Write \(R=P/K\), with \(4\mid R\) at the cuts considered here.
Removing the square factor \(K^2\) from the radicand leaves
\[
                   D^2-u b^2=R^2
\]
with \(b>0\) odd, \(u\) squarefree and \(u\equiv1\bmod8\).
For two representations with the same \(u\), choose the sign
of \(b'\) so that \(Db'-D'b\) vanishes modulo four. The opposite
sum has valuation one. Their product is \(R^2(b'^2-b^2)\),
divisible by \(8R^2\). Consequently the following are integers
\[
       a=\frac{DD'-ubb'}{R^2},\qquad
       c=\frac{Db'-D'b}{R^2},\qquad a^2-uc^2=1 .
\]
For the first divisibility multiply the numerator by \(b\) and
use the second divisibility and \(D^2-ub^2=R^2\).

If the positive representations agree in \(D/b\bmod4\), no
sign change is needed. Assume \(D<D'\) and set
\[
       v=\frac{D'+\sqrt{D'^2-R^2}}{D+\sqrt{D^2-R^2}} .
\]
Then \(1<v<16/(4+\sqrt{15})<3\) using \(K\ge8\), and
\(a=(v+1/v)/2\) is strictly between one and two. This contradicts
integrality. There are only two possible slopes modulo four,
so no squarefree part occurs more than twice at a fixed cut.

At \(K=8\), any distinct pair must have opposite slopes, giving
\[
 a=\frac{DD'+\sqrt{(D^2-R^2)(D'^2-R^2)}}{R^2},\qquad 31<a<127 .
\]
The inequalities are strict since \(D,D'\) are odd and the endpoints
are even. The complete list with \(u=\operatorname{sf}(a^2-1)
\equiv1\bmod8\) is
\[
 (a,|c|,u)=(33,8,17),\ (41,4,105),\ (87,4,473),\ (105,4,689).
\]
But \(D'=aD+ucb\). Both \(D,D'\equiv1\bmod8\), so
\(a\equiv1\bmod8,\ 8\mid c\) are necessary in this list.
Only \(a=33\) remains. Then \(u=17\), and reduction of
\(D^2-17b^2=R^2\) modulo three gives \(3\mid b\) since
\(3\nmid D\). This makes \(3\mid D'\), a contradiction.

## A lower bound on the number of legal groups

At the last cut \(\ell=h-2\), put \(P=2N^2\) and \(Q=N/8\).
Take odd \(i\in[N,5N/4)\) and \(j=4v,\ 1\le v\le Q\).
There are \(Q^2\) pairs. Their norms \(D=i^2+j^2\) lie in
\((P/2,P)\) and equal one modulo eight.
Nonprimitive pairs have a common odd factor \(d\ge3\), so their
count is at most
\[
 \sum_{3\le d\le Q}(Q/d+1)Q/d < Q^2/2+Q\log Q .
\]
Here the sum bounds the possible odd factors by allowing all
indices in the numerical upper bound. At target size this leaves
more than \(Q^2/4=P/512\) primitive pairs. Each maps to the root
\(i/j\bmod D\) of minus one. Two such pairs with the same norm
and root have determinant divisible by \(D\) and smaller than
\(D\) in magnitude, hence coincide. Multiplication by \(P\)
and choice of the even representative from an opposite pair
provide a legal \(y\).

Let \(r(m)\) count roots of minus one for odd \(m\), zero for
even \(m\), and \(r(1)=1\). As in the [Gaussian interpretation](proth_diffusion_fareycap.md),
for \(m>1\) these are counted by ordered primitive positive pairs
of odd norm \(m\). Thus \(\sum_{m\le X}r(m)\le X\) for \(X\ge1\).
The square of side \(\lfloor\sqrt X\rfloor\) has at least one
excluded diagonal pair, leaving room for \(r(1)\).
Also \(r(m)^2\le(r*r)(m)\) for Dirichlet convolution. On powers
of a split prime the comparison is \(4\le4a\) at exponent \(a\ge1\),
and it holds trivially for the other primes. Therefore
\[
 \sum_{m\le P}r(m)^2\le P\sum_{m\le P}r(m)/m
                     \le P(1+\log P).
\]
Cauchy–Schwarz gives more than \(P/[2^{18}(1+\log P)]\)
distinct \(D\). Since \(1+\log P<2^{26}\) this exceeds
\(2^{83048155}\). The uniqueness proof applies to each one.

## Nonzero groups at another cut

Set \(t=13841365,\ \ell=4t+7,\ k=2t+5,\ N=2^{2t+3}\).
Then \(P=2N^2,\ R=N/2\). For a hit in (1),
\[
         P^2+x^2=D(x+z)>2KDx,\qquad
         x<\frac{P^2}{(2K-1)D}\le\frac{2P}{2K-1}<N .
\]
In particular \(x^2<D\). Its congruence \(x^2\equiv-P^2\bmod D\)
determines at most one positive \(x\), so two hits for the same
\(D\) cannot cancel.

Take all positive \(w<2^t,\ w\equiv\pm1\bmod16\), and set
\[
 x=w^2,\qquad y=2N(N-w),\qquad z=2N(N+w),\qquad
 D=N^2+(N-w)^2.
\]
These are the [initial tree triples](proth_diffusion_fareytail.md)
at the stated level and have \(P/2<D<P\). Since \(x<R/4\)
and \(z>P\), the inequality in (1) holds. Its residue is
\(w^2\equiv1\bmod32\). The \(D\)'s decrease strictly, giving
\(2^{t-3}\) different odd groups and at least \(2^{t-4}\)
distinct squarefree parts. This counts distinct groups. The
displayed subfamily itself has even cardinality.

## Checks and cost

The replay enumerates all 95 possible integers \(a\) at \(K=8\).
At levels 6 through 16 the direct interval counts agreed with
(1) on 10,423 nodes and all retained \(D\)'s had distinct
squarefree parts within their level. At level 16 there were 1,548
groups with nonempty lifts, 78 with odd correction parity.
Further tests covered both complete smaller cuts at levels 11
and 15 and 317 nodes obtained by the Chinese remainder theorem
in the 64 predicted odd groups at level 43.

The low-priority single-thread M4 replay took 0.4027 internal
CPU seconds, 0.59 elapsed seconds and 44,351,488 bytes maximum
resident memory. Exploratory runs included an interrupted
larger direct scan, replaced by the selected-group check.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyradical.py
~~~
