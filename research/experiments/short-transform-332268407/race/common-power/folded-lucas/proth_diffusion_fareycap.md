# An exact subtree at depth 41,524,097 and the cost of covering the tree

The [four-height formula](proth_diffusion_fareywall.md) gives one
parity for all four heights at a distinct node. At the actual exponent
I get **one** on the complete subtree starting with
\[
  n=41,524,100,\quad h=2n+1,\quad \ell=n+2,\quad
  (x,y,z)=(3,2,(4^\ell-6)/5).
\]
The child selecting the larger even entry contributes one, the other
zero. This covers \(2^{n-3}\) distinct nodes of \(S_{h-2}\), or
\(2^{-n}\) of the whole level. The full sum is open. Even allowing
the best choice of where to stop on each path, separate applications
of the interval scan below take more than \(2^{83,048,169}\) units
of work at the target. [Replay](proth_diffusion_fareycap.py)

## Counting whole intervals

Write \(P=2^\ell,\ k=h+1-\ell=d+3,\ K=2^k,\ D=x+y,\ E=y+z\),
where \(d\) is the remaining depth. For the row of \(H_k\) put
\(s=(B-A-C)/2\). Then \(AC=s^2-pK^2\) and
\[
 \begin{aligned}
 AE\rho&=(Ay+sE)^2+(AP)^2-pK^2 E^2,\\
 CD\rho&=(Cy+sD)^2+(CP)^2-pK^2 D^2.
 \end{aligned}                                                  \tag{1}
\]
These follow by substituting \(xy+xz+yz=P^2\).

With \(A>0\) use \(W=E,\ I=A\). Alternatively, keep \(x,y\) and
all residues fixed and send \(z\) to infinity in \(H_k\). For
\(C\ne0\) the test changes exactly when the actual sign differs
from the sign of \(C\). Orienting each such row by \(C>0\)
therefore gives the correction to the value at infinity, with
\(W=D,\ I=C\) and either sign of odd \(A\). The mark forces \(A\)
odd because \(x\) is odd and \(y,z\) even. Rows with \(C=0\)
are included only at infinity. In either orientation any row
counted in the correction requires
\[
  0<I<\sqrt p\, K W/P,\qquad
  |Iy+sW|<\sqrt{pK^2W^2-I^2P^2}.                               \tag{2}
\]
The first orientation has baseline zero because \(A>0\).

Choose \(W=\min(D,E)\), the sum of the two smaller entries.
The largest entry is at least either of the others, so
\(P^2\ge3W^2/4\). Indeed for the smaller pair \(u,W-u\)
with \(u\le W/2\), the lower bound is \(W^2-u^2\).
Hence \(I<4^k\) for \(k\ge3\). This bound is checked explicitly
when testing the longer direction.

In the \(C>0\) orientation the valuation of \(I\) is even,
since \(A\) is odd and \(\nu_2(C)<2k\). Write \(I=4^j m\),
\(m\) odd, \(s=2^j u\). In the \(A>0\) orientation use \(j=0\).
The other coefficient is
\[
            (u^2-p4^{k-j})/m.
\]
Generate \(u\equiv2^{k-j}r\bmod m\) for each root \(r^2=p\bmod m\).
Test the 16 lifts modulo \(16m\) for the residue of \(\rho\).
Shifting by \(16m\) preserves all three coefficients modulo 32.

For a retained lift, \(Iy+sW\) runs over one class \(a\bmod Q\),
where \(Q=16m\,2^jW\). Let \(b\) be the largest integer strictly
below the radius in (2), reduced modulo \(Q\). The interval parity is
\[
 \left\lfloor\frac{b-a}{Q}\right\rfloor-
 \left\lfloor\frac{-b-1-a}{Q}\right\rfloor\pmod2 .
\]
Removing a full period from the radius removes two hits.
This works even for a square radicand, using the integer square root
of the radicand minus one.

## The baseline for \(z\) at infinity

At \(k=3\), rows with \(C<0\) automatically pass the sign test at
infinity. Enumerating the mixed rows on each of the 128 legal
residue triples gives \([D\bmod32\in\{9,13,21\}]\) for this part.
When \(C=0\), only \(p=1,\ B=A-16\) can contribute. The test
is \(0<A<16y/D,\ AD\equiv\pm1\bmod32\). This adds
\([16y>eD]\), where \(e\) is the absolute least residue of
\(D^{-1}\bmod32\).

For larger \(k\), use the [lifting identity](proth_diffusion_fareywall.md)
on triples with \(z\) tending to infinity at fixed residues.
It needs only the residue conditions, signs and distinct even entries.
The child selecting \(z\) has its first coordinate tending to infinity
and both other entries bounded. Its value vanishes because each
mixed row has \(A>0\) and there are finitely many at each \(k\).
The other child preserves \(D\) and maps \(y/D\) to
\(2\min(y/D,1-y/D)\). Iterating yields the full baseline
\[
   [D\bmod32\in\{9,13,21\}]+
   [16\,\operatorname{dist}(2^{k-3}y,2D\mathbb Z)>eD]\pmod2.     \tag{3}
\]
The same fold also appears in the
[square-only subtree calculation](proth_diffusion_fareyfold.md).

## A switch at the target

At the stated node \(k=n,\ D=5,\ P/K=4\). It is a legal node
since \(\ell\) is even and \(4^\ell\equiv1\bmod5\).
In (3), \(e=13\) and the distance is four, so the baseline is zero.
The upper bound in (2) leaves only \(C=1,2,3\).
The value 2 has odd valuation. For \(C=1\) the square
\((Cy+sD)^2\) would be \(\pm5\bmod32\), impossible.
For \(C=3\) only \(p=7\) reaches the interval.
Set \(w=6+5s\). The conditions become
\[
   |w|<2^n\sqrt{31},\qquad w\equiv1\bmod5,\quad
   3\nmid w,\quad w^2\equiv17\bmod32 .
\]
Indeed integrality requires \(s^2\equiv7\cdot4^n\bmod3\).
The square residue follows from \(CD\rho\equiv\pm15\bmod32\).
The allowed classes modulo 240 are 41, 71, 121 and 151.
The certified integer floor of the radius is 169 modulo 240.
Four positive and three negative hits remain, giving one.

Selecting the smaller even entry gives \(D'=5,\ y'=4\) and
\(P'/K'=16\). The correction is empty and the baseline is zero.
Thus every later first switch on the smaller path has zero total
contribution. Along that path \(D\) stays five and \(P/K\)
quadruples, keeping the correction empty at each step.

For the immediate larger choice, \(E'=20,\ y'=6\), so use the
first line of (1) independently. Only \(A=3,p=7\) remains after
the residue filters. The radius is \(2^{n-1}\sqrt{496}\). The
certified floor is 818 modulo 960 and the eight classes are
178, 238, 338, 398, 658, 718, 818, 878. This gives 15 remaining
hits, again odd. Dividing the linear expression by two yields
\(9+10s\), with the same conditions as \(-w\) above. Thus the
two calculations also agree by an explicit bijection. The replay
verifies both square-root brackets by squaring consecutive integers.

## Coverage and a lower bound for separate scans

When \(W\le P/(\sqrt7 K)\), all corrections in (2) vanish.
Count distinct nodes satisfying \(W\le B\) for any \(B\le P\).
The conditions \(D\le B\) and \(E\le B\) are disjoint since
\(DE=P^2+y^2\). Let \(R(X)\) sum the number of roots of
\(-1\bmod m\) over odd \(m\le X\), including one root modulo one.

* For \(D\le B\), \(y^2\equiv-P^2\bmod D\) with \(0<y<D\).
  Each opposite pair gives one even \(y\), and \(z>y\) follows
  from \(P\ge D\). The count is \((R(B)-[B\ge1])/2\).
* For \(E\le B\), write \(E=4^a m,\ y=2^a u\) with \(u,m\)
  odd and \(a\ge1\). This follows from \(E(x+y)=P^2+y^2\)
  with \(x+y\) odd. Then \(u^2\equiv-4^{\ell-a}\bmod m\) and
  \(0<u<2^{a-1}m\). These conditions give an odd positive \(x\).
  At \(a=1\) opposite pairs have one odd representative, with
  the tie at \(m=1\) excluded. For \(a\ge2\) exactly half the
  lifts of each root are odd. The count is
  \(\sum_{a\ge1}2^{a-2}R(B/4^a)-[B\ge4]/2\).

Equivalently \(R(X)\) counts primitive Gaussian integers of odd
norm at most \(X\), divided by four. For each split odd prime,
a root selects one conjugate Gaussian factor and all of its power.
Primitivity excludes taking both. The four units give the same
choice. In a disk of radius \(\sqrt X\), half the integer pairs
have opposite parity up to \(O(\sqrt X)\) boundary error.
Removing common odd factors by Möbius inversion multiplies the
main term by \(\prod_{p>2}(1-p^{-2})=8/\pi^2\) for primes \(p\).
Thus \(R(X)=X/\pi+O(\sqrt X\log(2X))\) for \(X\ge1\).
Together the two counts give \(3B/(4\pi)+O(\sqrt B\log^2(2B))\).
With fixed \(K\) the limiting fraction is \(3/(\pi K\sqrt7)\),
about **4.51%** for \(K=8\). That is a fraction of nodes with
empty correction intervals. Evaluating and summing the baselines
also costs work.

For a uniform bound use \(R(X)\le9X/4\) by enclosing the disk
in a square. Hence at most \(27B/16\) distinct nodes at any
level have \(W\le B\). Put \(M=h-2,\ \lambda=1/(16h)\).
At level \(\ell\) there are at most \(27\lambda2^\ell/16\)
such nodes for \(B=\lambda P\), each with \(2^{M-\ell}\)
descendants at level \(M\). A union bound over fewer than \(h\)
levels covers at most \(27/64\) of the \(2^{M-2}\) terminal
nodes. Even after excluding the terminal tie, at least half of
the level has **no** distinct ancestor with \(W/P\le\lambda\),
counting the terminal node itself.

Now permit any partition of the distinct terminal nodes into
whole subtrees rooted at distinct nodes, even an adaptive one.
Charge one per subtree plus one for each positive index visited
by the explicit \(p=7\) scan, before checking valuations. If a
subtree contains any of those uncovered paths, its charge exceeds
\[
       \sqrt7 K W/P > \frac{\sqrt7}{2h} 2^{M-\ell}.
\]
Summing over the partition gives more than \(2^{M-3}/h\),
which exceeds \(2^{83,048,169}\) at the target. Scanning a longer
axis cannot help. Indeed \(W\) already minimizes
\(xu^2+y(u-v)^2+zv^2\) over nonzero integer pairs, by considering
zero and nonzero coordinates separately. A different unimodular
basis cannot supply a shorter vector for this scan.

The bound concerns visiting successive indices independently for
each subtree. A formula summing several indices or starting nodes
together would need a separate analysis. A next test is to group
by \(D\) and \(C\) in (1), summing the permitted roots \(y\)
before evaluating the interval parity.

## Replay

The checks covered 384 baseline cells, 988 complete small trees,
227 comparisons with the second orientation, 4,088 exact threshold
counts and 18 whole levels checked against the strict divisor
problem. At levels 10, 13, 16, respectively, the counts with empty
intervals at \(K=8\) were 10 of 256, 94 of 2,048 and 730 of
16,384 including the tie in the geometric count. Smaller versions
of the target switch agreed with direct expansion at
\(n=4,8,12,16\). The single low-priority M4 replay used 7.1314
internal CPU seconds, 7.67 seconds elapsed and 209,469,440 bytes
peak resident memory. Exploration and earlier runs were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareycap.py
~~~
