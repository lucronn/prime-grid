# A complete binary subtree from one modular multiplication

Use the [positive triple tree](proth_diffusion_farey.md) for \(c=1\).
Write \(L\) for the XOR over children, and
\[
 T=f_4+Lf_3+L^3f_1,\qquad
 D=x+y,\quad P=2^\ell,\quad xy+xz+yz=P^2 .
\]
For a node of \(S_\ell\) with \(d\ge1\) and **\(P\ge2^{d+2}D\)**,
let \(b\) be the least nonnegative residue of \(2^{d-1}y\bmod 2D\),
and \(e\) the least absolute residue of \(D^{-1}\bmod32\), taken
in absolute value. Then
\[
 \boxed{\displaystyle L^d T=[D\equiv1\bmod32]
                       +[16\min(b,2D-b)>eD]\pmod2.}             \tag{1}
\]
This sums every branch down to the three terminal levels, including
the branches that select the larger even coordinate.
[Replay](proth_diffusion_fareyfold.py)

At \(h=2n+1=83048201\) there are actual subtrees of depth
\(d=10381020\) to which (1) applies outside the
[late roots](proth_diffusion_fareytail.md) and
[smaller-only continuation](proth_diffusion_fareybranch.md).
Their roots at level \(2n-d\) agree in coordinate order and in
all \(d\) low bits. Their responses require at least \(2^{d-2}\)
threshold crossings if expressed by intervals in \(y/D\). A
homogeneous linear recurrence valid for every such node needs
dimension at least \(d\). Formula (1) avoids those two representations.
Summing the responses over different starting nodes is a separate problem.

## What happens after selecting the larger even entry

Throughout the smaller-choice path, \(D=x+y\) stays fixed and
\[
 Y=y/D\longmapsto \tau(Y)=2\min(Y,1-Y).
\]
The parameter \(P\) doubles at each step. In particular
\(z=(P^2-xy)/D\) stays larger than \(x,y\). At step \(j\), counting
from zero, the first choice of the larger entry gives
\[
             V=(z-x,2x,2x+4y).
\]
At this child the even sum is \(4D\) and the scale is \(2^{j+1}P\)
with \(P\) the original scale.

In any triple with scale \(P'\ge y'+z'\) we have \(x'>z'\), since
\[
 (x'-z')(y'+z')=P'^2-(y'+z')^2+y'^2>0.
\]
When the odd coordinate is largest, either choice quadruples the
even sum and doubles the scale. The deepest choice in \(L^dT\)
starts at depth \(d+2\), at most \(d+1-j\) levels after \(V\).
Hence \(P\ge2^{d+2-2j}D\) suffices for every choice after \(V\)
to see the odd coordinate largest. The hypothesis of (1) implies it
for every \(j\).

## Two finite tables

The possible residues of \(D\) are \(1\bmod4\), since
\(y^2\equiv-P^2\bmod D\) and every odd prime dividing \(D\)
has \(-1\) as a square. Given \(D,y\bmod32\), the third
residue is fixed by \(z\equiv(y-D)y/D\bmod32\).
All marks use only these residues since
\(w\equiv x-(y/2)(z/2)x^{-1}\bmod16\).

For the post-selection triple \(V\) above, using only choices with
the odd coordinate largest, direct substitution gives
\[
       L^m T(V)=[m=0][D\equiv5\bmod8][y\equiv2\bmod4].
\]
The replay tests \(0\le m\le4\) on all 128 residue pairs.
At depth four and thereafter, both even coordinates are divisible
by 32 since their common power of two increases at every step.
Then \(f_4\) and both child \(f_3\) marks vanish. All eight
\(f_1\) marks agree and cancel.

Consequently the first \(d-1\) choices can be restricted to the
smaller even entry. For the last \(LT\) the first four comparisons
on the smaller path depend only on the bin \(\lfloor16Y\rfloor\).
No dyadic endpoint occurs since \(D\) is odd and \(0<Y<1\).
A larger choice forces the remaining comparisons as proved above.
The 2,048 cases give these masks, with bit \(i\) the value at bin \(i\)
independently of \(y\bmod32\).

| \(D\bmod32\) | 1 | 5 | 9 | 13 | 17 | 21 | 25 | 29 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(LT\) | 0001 | e000 | ff80 | ffe0 | 8000 | fff8 | fe00 | f800 |
| \(e\) | 1 | 13 | 7 | 5 | 15 | 3 | 9 | 11 |

For the finite substitution the replay constructs one representative
per cell with determinant divisible by 64 and sufficiently large
\(z\), then evaluates the original three marks and all children.
The stated residue and order rules make those representatives
exhaustive. This proves \(LT=[D\equiv1\bmod32]+[16Y>e]\).
Finally \(\tau^{d-1}(Y)=\min(b,2D-b)/D\), by repeated reflection
modulo two, proving (1).

## Actual earlier nodes with a prescribed ratio

Let \(n=4d+20\), \(d\ge5\), and set
\[
   r=n-d-2,\qquad J=2^r,\qquad M=J^2/4,\qquad s=d+4.
\]
Start at the inserted root of level \(r\). At age \(r-1\)
the [initial formula](proth_diffusion_fareytail.md) gives the nodes
\[
       ((J/2-u)^2,Ju,J(J-u)),\qquad u=J-p,\qquad
       J/2<p<J,\quad p\equiv1\bmod 2^d.
\]
Choose **the larger** even entry at this point, then choose the
smaller one \(s\) times. The first choice puts the entire subtree
outside every continuation restricted to smaller choices after age
\(r-1\). The inserted root level \(r<n-1\) excludes the late roots.

Just after choosing the larger entry,
\[
 D=M+p^2,\qquad Y_1=g(p/J),\qquad
 g(t)=\frac{2(t-1/2)^2}{1/4+t^2}.
\]
After the next \(s\) choices the node is at level \(2r+s=2n-d\).
Here \(P/D>2^{d+6}/5\), so (1) holds at every depth from 1 to \(d\).
Choose \(p\) on the monotone branch
\(Y_1=1/4+Y/2^s\), \(0<Y<1/2\).
Indeed \(\tau^s(Y_1)=2^sY_1-2^{s-2}=Y\) on this branch.
Thus the final \(y\) is divisible by \(2^{s-2}\).
As \(D\equiv1\bmod2^d\), the three residues modulo \(2^d\)
are \((1,0,0)\). Every node has the same order \(y<x<z\).

The range of \(g\) on \(1/2<t<1\) is \((0,2/5)\), with
\(0<g'(t)\le6\). Rounding up to the next allowed \(p\) changes
the requested \(Y\) by at most
\[
               6\cdot2^{s+d-r}=6\cdot2^{-d-14}<2^{-d-11}.
\]
This bound applies whenever the requested value has that much
margin from the endpoints, including all the points used below.

## Interval and transfer bounds

On these nodes \(L^jT=[\tau^{j-1}(Y)<1/16]\) for \(1\le j\le d\).
For \(0\le a<2^{d-2}\), take points at
\[
           Y=\frac{a+1/32}{2^{d-1}},\qquad
           Y=\frac{a+31/32}{2^{d-1}}.
\]
The iterated tent map of order \(d-1\) runs between zero and one
on each such interval of width \(2^{1-d}\), alternating direction.
Its values at these two points are \(1/32,31/32\) in some order,
with rounding error below \(2^{-12}\). Thus actual legal nodes
force opposite outputs within each of \(2^{d-2}\) disjoint intervals.

The same rounding bound realizes every binary prefix
\(b_1\ldots b_{d+3}\) of \(Y\) starting with zero by taking the
center of its interval. For \(2\le j\le d\),
\(L^jT=1\) precisely when \(b_{j-1},\ldots,b_{j+3}\) are all
equal, since \(\tau^{j-1}(Y)=2\,\mathrm{dist}(2^{j-2}Y,\mathbb Z)\).
Disjoint blocks of five bits therefore give at least
\(2^{\lfloor(d+3)/5\rfloor}\) distinct response vectors.
At the target that is \(2^{2076204}\) distinguishable cases for
any state required to answer every depth.

Alternating the first \(d-1\) bits starting with zero and repeating
the final bit four more times gives the vector \(0^{d-1}1\).
The first mark vanishes since \(Y\) begins with \(01\).
By Cayley–Hamilton, a fixed matrix recurrence
\(L^jT=a^\mathsf{T}A^{j-1}v\) of dimension below \(d\) cannot
have so many leading zeros followed by a one. This conclusion
allows arbitrary initialization from the full node.

## Checks

At \(d=5,6,7\) direct complete trees on 112 actual chamber witnesses
agreed with (1), and all three first-hit vectors were checked.
The low-priority replay, including both finite tables, took 0.1455
internal CPU seconds, 0.44 elapsed seconds and 40,583,168 bytes
peak resident memory. The target bounds use the symbolic construction.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyfold.py
~~~
