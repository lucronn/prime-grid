# Rational rotations of the dense fifth power

The [low part of the fifth power](grid_parallel_pelldiskmiddenseimplicit.md)
contains **8,999 distinct valuation-two pairs** from rational centers
of denominator at most 65,536. They toggle 3,413 labels an odd number
of times. The [offline calculation](grid_parallel_pelldiskmiddenseangle.py)
gives this contribution to the 216-bit tail at the full exponent.

~~~text
8f567db1d7a6a1422cee9a6a10bf4490342d2bb260ebfe6db5b4c8
~~~

Every label reached by these rotations already fails the
[trial screen](grid_parallel_pelldiskmiddensecheck.md). More generally,
forcing the projection onto any rational unit direction to equal one
only reaches square multipliers. Even allowing all denominators, the
uniform size argument below covers less than **1/2,048** of one
valuation-two branch of the local congruence. The full low tail
remains unknown.

## Changing the center

Write
\[
 q=332192812,\quad m=q/2,\quad L=2^m,\quad H=2^{27},\quad
 k=1+30j,\quad N=1+L^2 k,\quad 0\le j<H .
\]
The [Gaussian coordinates](grid_parallel_pelldiskmiddenseimplicit.md#one-unary-input-and-no-shifted-iterations)
satisfy \(A^2+C^2=N\) with A odd and \(4\mid C\). For each absolute
pair orient \(A=-1,\ C=1\bmod5\). Then \(x=A+2C,\ y=A-C/2\) are
both one modulo ten and \(x^2+4y^2=5N\). The valuation of interest is
\(a=\nu_2((x^2-1)/40)\).

Choose a primitive Pythagorean triple
\(u^2+v^2=D^2\) with u odd, v even and both positive. The rotated
coordinates are
\[
 X=uA+vC,\qquad Y=uC-vA,\qquad X^2+Y^2=D^2N .
\]
Signs can be absorbed in the original pair. Forcing \(X=D\)
gives \(Y^2=D^2L^2 k\). Hence \(k=r^2\) with signed r and
\[
 A=(u-vLr)/D,\qquad C=(v+uLr)/D .                         \tag{1}
\]
This holds whether the projection was fixed by a dyadic condition
or by a narrow real sector. The coordinate axis \(v=0\) gives
the [already counted high pairs](grid_parallel_pelldiskmiddenseimplicit.md#isolating-the-high-part).

For \(D>1\), u and L are units modulo D. Equation (1) is integral
exactly when \(r=-v(uL)^{-1}\bmod D\). The same congruence gives
\(D\mid N\). Thus \(D\) is coprime to 30. The replay enumerates every
primitive center through \(D\le B=65536\) with
\(u=h^2-l^2,\ v=2hl,\ D=h^2+l^2\), \(h>l>0\) coprime of opposite parity.
It visits the one progression of signed roots in
\(|r|\le\lfloor\sqrt{1+30(H-1)}\rfloor\), retaining \(r^2=1\bmod30\).

## Distinct pairs and exact valuations

The unsigned pairs from these records are distinct when \(2B^2<L\).
Indeed, in complex notation a record is
\((u+iv)(1+iLr)/D\). If absolute coordinates agree, then \(|r|\)
agrees and the records agree up to a sign and possibly conjugation.
After moving those operations to one side, the ratio of two unit
directions has imaginary part either zero or of magnitude
\(2L|r|/(1+L^2r^2)<2/L\). A nonzero imaginary part has magnitude
at least \(1/B^2\). Hence the directions agree after the sign and
conjugation. Positivity of u and v and primitivity force the original
triples and the signed roots to agree.

Let \(\epsilon,\eta\) be the signs turning (1) into the prescribed
residues of A and C modulo five. It suffices to compute L modulo \(5D\).
After the sign choice,
\[
 D^2(x^2-1)\equiv v(3v+4\epsilon\eta u)\pmod L .
\]
The integer on the right has magnitude below \(7B^2<L\) and is
nonzero. A zero would require \((u,v,D)=(3,4,5)\), already excluded.
Thus its valuation minus three gives a exactly. Every contribution
in the table belongs to the low part.

| a | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Pairs | 8,999 | 4,548 | 1,893 | 772 | 319 | 130 | 30 | 8 |

The 10,428 primitive centers give 16,699 pairs on 6,492 labels,
with 4,581 odd counts. Their combined partial tail is

~~~text
32d8e1b53488505029503753fdffcba95ab9dd830924b9b6eb2f9f
~~~

At \(j=0\) the three low pairs in this set cancel the one high pair
in parity. At every recorded point the replay also rebuilds x and y
using L modulo \(5D\,2^{a+5}\) and checks both input valuations.
Direct polynomial reduction and the reciprocal impulse recurrence
agree for each partial tail. At \(q=44,\ B=128\), a separate search
through integer legs and all signed roots recovered the same 5,415
distinct points from 20 centers.

## Limit on uniform dyadic sectors

Within the valuation-two case take \(C=8\bmod16\). Indeed
\(A^2-1=L^2 k-C^2\) has valuation six and \(4AC\) has valuation
five, so \((A\pm2C)^2-1\) has valuation five. For each C in that
class there is a unique 2-adic A equal to one modulo four with
\(A^2=N-C^2\). We count residues of C on this formal branch,
without assuming that they all yield bounded integer solutions.

Require \(Y=0\bmod2^s\) with \(s\le m\). Then
\(X^2=D^2\bmod 2^{2s}\). Choose the sign with \(X=D\bmod4\);
it satisfies \(X=D\bmod 2^{2s-1}\). A uniform sufficient bound to
force \(X=D\) over the whole row is
\[
             2^{2s-1}>D(\sqrt{N_{H-1}}+1).
\]
Since \(\sqrt{N_{H-1}}>2^{m+15}\), this requires
\[
       s>q/4+8+\tfrac12\log_2 D,\qquad D<2^{m-16}.
\]
Higher s cannot increase this bound on precision from \(X^2=D^2\bmod
2^q\). Once \(X=D\), an actual hit has \(\nu_2(Y)=m\).

For any fixed primitive center the eligible residues satisfy
\(C=\pm v/D\bmod2^s\) by inverting the rotation. This includes both
sign choices. The axis contributes none in this branch. Summing
the proportions for all centers through B gives at most
\[
 \sum_{D\le B}2\cdot 2^{4-s(D)}
 <2^{-q/4-3}\sum_{h^2+l^2\le B,\ 0<l<h}\frac{1}{\sqrt{h^2+l^2}}
 <2^{-q/4-3}\sqrt B .
\]
For each h there are fewer than h choices of l and each summand
is at most \(1/h\). Taking \(B=2^{m-16}\) gives the claimed limit,
even with overlapping sectors and a different depth for each center.

Finally, all last 216 multipliers are nonsquares. Their formal
impulse vectors in the [tail](grid_parallel_pelldiskmiddense.md)
are triangular with ones on the diagonal because \(1/R\) has
constant term one. The replay checks every column. Thus before
applying arithmetic restrictions, the nonsquare positions alone
span the whole output space. The rank concerns possible input bits.
The actual parity at each label still depends on its representations.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenseangle.py
~~~
