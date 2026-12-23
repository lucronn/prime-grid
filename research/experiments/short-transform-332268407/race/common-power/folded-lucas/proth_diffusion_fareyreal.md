# The three nonsquare heights on the same positive tree

For \(c=3,5,7\), let \(F_c(h)\) be the parity of positive solutions of
\[
       i^2+mv=c4^h,\qquad v>4m,\qquad v-4m\equiv\pm1\bmod32.
\]
The [square-height tree](proth_diffusion_farey.md) suffices for all
three. A family of real quadratic geodesics replaces the difference
of squares. Their Farey edge contributions vanish after three
transfers. The remaining comparisons still use actual integers, and
the tree has exponentially many triples. [Replay](proth_diffusion_fareyreal.py)

## Combined rule

Use the levels \(S_r\) with \(xy+xz+yz=4^r\), \(x>0\) odd and
\(0<y\le z\) even. Define \(L_c(x,y,z)\) by counting
\[
   D=nX-mY-\ell Z>0,\qquad D\equiv\pm1\bmod32
\]
over all three cyclic placements \((X,Y,Z)\) of \((x,y,z)\) and
all indicated rows. Count placements with multiplicity even at
\(y=z\). The rows are symmetric in \(m,\ell\).

| \(c\) | \((n,m,\ell)\) |
|---:|---|
| 3 | \((2,1,1),(1,2,3),(1,3,2)\) |
| 5 | \((1,1,4),(2,2,2),(1,4,1),(1,4,5),(1,5,4)\) |
| 7 | \((3,1,2),(3,2,1),(1,3,6),(2,3,3),(1,6,3),(1,6,7),(1,7,6)\) |

For \(E=y+z\) count each of \(A=x+y,x+z\) with \(A>E\) and
the indicated predicate to obtain \(P_k(x,y,z)\).

| \(k\) | Predicate |
|---:|---|
| 2 | \(E\equiv16\bmod64\) or both \(E\equiv4\bmod16,\ A\equiv9,13\bmod16\) |
| 3 | \(E\equiv4\bmod16\) |

For \(h\ge13\) the sum modulo two is
\[
 \boxed{\displaystyle
 \sum_{c=3,5,7}F_c(h)=1+
 \sum_{S_{h+1}}(L_3+L_5+L_7)+
 \sum_{S_{h-1}}P_2+\sum_{S_{h-2}}P_3.}                       \tag{1}
\]
The constant one cancels the outer one in the
[strict cutoff](proth_diffusion_unfold.md) when the square contribution
is kept in the child form of the square-height tree.

## Real quadratic geodesics

The residue test forces \(v\) odd. If \(2^h\mid i\), then
\(4^h\mid m\), impossible by the strict inequality. Write
\[
 t=\nu_2(i),\quad i=2^t |s|,\quad m=4^t a,\quad
 d=2^{h-t},\quad j=2^{t+1}.
\]
Then \(s,a\) are odd, \(av=cd^2-s^2\), and \(v>j^2a\).
Only \(d\ge128\) can contribute since otherwise \(j/d\ge4\).
Choose the sign of \(s\) making the unique \(u\equiv s/a\bmod d\)
in \(0<u<d\) satisfy \(u\equiv1\bmod4\). Set
\[
 b=(s-au)/d,\qquad g=(b^2-c)/a,\qquad
 Q(X,Y)=aX^2+2bXY+gY^2 .
\]
The coefficient \(g\) is integral by \(a\mid s^2-cd^2\) and
\(\gcd(a,d)=1\). Thus \(b^2-ag=c\).

For \(Z=(u+\mathrm i j)/d\) put
\[
      Q_Z=a(u^2+j^2)+2bud+gd^2=j^2a-v .
\]
Consequently the strict test says \(Q_Z<0\), or equivalently
that \(Z\) is inside the semicircle with real endpoints
\((-b\pm\sqrt c)/a\). Use all integral forms of this determinant
up to overall sign, oriented by \(a>0\), with weight
\[
       \mu(Q)=[\sigma Q(1,0)\equiv\pm1\bmod32],\qquad
       \sigma=u^2+j^2\bmod32 .
\]
This is the original residue test since \(32\mid d\).
Conversely, each marked form with \(Q_Z<0\) recovers odd \(a\),
odd \(s=au+bd\) and \(v=j^2a-Q_Z\), giving a unique solution.
There are finitely many such forms since
\((au+bd)^2+j^2a^2<cd^2\).

## Replacing geodesics by weighted Farey edges

For a Farey triangle take the majority sign of \(Q\) on its
three primitive vertex columns. The nonsquare \(c\) prevents
zeros at rational vertices. The weighted sign at \(Z\) is also
unambiguous since a marked \(Q_Z\) is odd. Follow the vertical
ray from infinity down to \(Z\). The difference of the signs
at its ends, modulo two, is the sum of the majority flips along
the ray and the two endpoint discrepancies.

Across an edge with endpoint columns \(V,W\), a flip needs opposite
signs. Orient the form so \(Q(V)=m>0\) and \(Q(W)=-n<0\).
Let \(r\) denote their bilinear product, so \(mn+r^2=c\) by
unimodularity. The other two vertices are \(V\pm W\), so the
majority flips exactly when \(|m-n|<2|r|\). If \(V,W\) have
denominators \(a,b\) then \(bV-aW=\pm(1,0)\). The ordinary
edge weight is therefore
\[
 W_{c,\sigma}(a,b)=
 \sum_{\substack{m,n>0,\ r\in\mathbb Z\\mn+r^2=c\\|m-n|<2|r|}}
       [\sigma(mb^2-na^2-2rab)\equiv\pm1\bmod32]\pmod2.       \tag{2}
\]
Every term determines one integral form up to sign in this basis.
This table is symmetric, even separately and periodic modulo 32.

At a triangle with a minority vertex \(V\), write the other
vertices \(W,T\), choosing signs with \(V+W+T=0\).
Orient the form so that
\[
 Q(V)=-n,\qquad Q(W)=m,\qquad Q(T)=m-n+2r=\ell ,
\]
where \(n,m,\ell>0\), \(r\) is the product of \(V,W\), and
\(mn+r^2=c\). This gives precisely the finite rows above.
At infinity the initial triangle has vertices \(\infty,0,1\).
Only minority vertex \(\infty\) causes a discrepancy. Exchanging
the other vertices preserves \(\mu=[\sigma n\equiv\pm1\bmod32]\).
When \(m=\ell\), the even value \(n=2r\) gives weight zero.
Thus the infinity term always cancels.

At the terminal triangle identify a column \((p,q)\) with its
vector \((dp-uq,jq)\) as in the square-height construction.
Denote the negatives of the three pairwise dot products by
\(X,Y,Z'\) opposite \(V,W,T\), respectively. They are positive
and the squared norms in order are \(Y+Z',X+Z',X+Y\).
In particular \(Z'\) is the negative product of \(V,W\).
There is no Farey edge through the point by the
[orthogonality argument](proth_diffusion_farey.md).
Writing \((u+\mathrm i j,d)=\alpha V+\beta W\) gives
\[
 |\alpha|^2=X+Z',\qquad |\beta|^2=Y+Z',\qquad
 \operatorname{Re}(\alpha\overline\beta)=Z' .
\]
It follows in the minority-negative orientation that
\[
 Q_Z=-n(X+Z')+m(Y+Z')+2rZ'=-nX+mY+\ell Z'.
\]
More generally any real form has \(Q_Z\) equal to the sum of
its three vertex values times the positive opposite products.
Thus unanimous signs agree with the point, and in the minority
case disagreement is precisely \(D=-Q_Z>0\). Its residue gives
the weight because \(32\mid d\). Summing the discrepancy gives
\(L_c\). Each edge and endpoint involves a finite list of forms,
so the sign decomposition uses only finite nonzero sums.

## Three transfers

Use the operator \(U\) and the vertical-ray identity (3) in the
[square-height proof](proth_diffusion_farey.md). Pair the \(u\)'s
by shifts \(d/2,d/4,d/8\). These preserve the initial scale
\(\sigma\) as the smallest shift is a multiple of 16.
The finite tables satisfy
\[
                   U^3W_{c,\sigma}=0
\]
for every \(c=3,5,7\) and \(\sigma=1,5,\ldots,29\).
At stage \(k=1,2,3\), set \(d'=d/2^k\). For each odd-denominator
vertex with denominator \(a\) and even vertex with denominator
\(b\), write \(A,E\) for their squared norms at \(d'\).
Require \(A>E\). The remaining mark is
\[
 M_{c,k}(A,E)=(U^{k-1}W_{c,\sigma})(a-b,a+b),\qquad
 A\equiv\sigma a^2\bmod32,\quad E\equiv\sigma b^2\bmod64.       \tag{3}
\]
The norm congruences use \(16\mid d'\) and \(2\mid b\).
The replay enumerates all eight scales and all \(16\cdot16\)
odd-even residue pairs at each stage and each \(c\), verifying
that the output depends only on these two norm residues.
The sum over \(c\) vanishes at stage one and gives exactly
the predicates \(P_2,P_3\) at the other stages.

## Completing the levels

At stage \(k\), including \(k=0\), \(d'j=2^{h+1-k}\).
The square-height lattice bijection places the terminal triangles
on \(S_{h+1-k}\) after extending to all \(d'\ge2\) and all
\(0<u<d'\) with \(u\equiv1\bmod4\). On this level the even
norm is \(y+z\) and the two odd norms are \(x+y,x+z\).
Write \(P_{c,k}\) for the two counts using (3) with \(A>E\).

The extension adds \(d'=2^b\) with \(1\le b\le6-k\).
Here \(j\ge256\), \(j/d'\ge4\), so the triangle is \(0,1,\infty\)
and its triple, up to the order of the even coordinates, is
\[
 (j^2-u(d'-u),\ ud',\ (d'-u)d').
\]
All norm comparisons hold. The first coordinate exceeds 15 times
the sum of the other two, so the local positive tests require
that coordinate in the positive slot. All residues are independent
of \(h\). Direct substitution yields the following counts in order
of increasing \(b\).

| \(c\) | \(k=0\) | \(k=1\) | \(k=2\) | \(k=3\) |
|---:|---|---|---|---|
| 3 | 0 0 1 2 4 8 | 2 1 0 0 0 | 0 0 0 0 | 0 0 0 |
| 5 | 0 1 2 4 8 16 | 0 0 0 0 0 | 0 0 0 0 | 0 0 0 |
| 7 | 0 1 2 4 8 16 | 2 1 0 0 0 | 0 2 0 0 | 2 0 0 |

Hence
\[
 F_c(h)=[c=5]+\sum_{S_{h+1}}L_c+
       \sum_{k=1}^3\sum_{S_{h+1-k}}P_{c,k}\pmod2 ,
\]
which gives (1).

## Controls

Direct geodesic enumeration matched the majority decomposition
at 4,032 individual points. Summing all \(u\) also matched all
three transfers at 54 combinations of \(c,d,j\). At \(h=13\),
independent divisor enumeration and the geodesic count gave the
same integer totals.

| \(c\) | Strict solutions | \(L_c\) | \(P_{c,1}\) | \(P_{c,2}\) | \(P_{c,3}\) |
|---:|---:|---:|---:|---:|---:|
| 3 | 5,251 | 806 | 757 | 262 | 120 |
| 5 | 5,980 | 701 | 0 | 270 | 0 |
| 7 | 11,183 | 1,606 | 757 | 511 | 119 |

The tree formula agreed in parity with direct divisors at all
24 pairs \(c=3,5,7\), \(6\le h\le13\), including smaller controls
below the proof range. The low-priority single-thread replay took
3.5054 internal CPU seconds, 3.85 seconds elapsed and 42,926,080
bytes peak resident memory. Exploratory checks were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareyreal.py
~~~
