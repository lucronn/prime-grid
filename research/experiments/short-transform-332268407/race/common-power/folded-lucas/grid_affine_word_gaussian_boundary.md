# The equality case for a marked Gaussian primality witness

Let \(\eta=1+i,\ z=a+bi\), with \(P=|z|^2\) an odd rational prime.
Write \(\beta=(-i)^h z,\ \alpha=1+2^h z=1+\eta^{2h}\beta\).
At the boundary \(r=h/2\) set \(F=\eta^r\), so
\(E=\eta^{4r-2h}=1\) and \(\alpha=1+F^4\beta\).

**Claim.** If \(P\ge61\) and \(2^r>(|z|+1)^2\), no proper nonunit
Gaussian divisor of \(\alpha\) is 1 modulo \(Fz\). This extends the
[marked witness proof](grid_affine_word_gaussian_witness.md) for
\(\eta\mid E\). In fact the argument works whenever
\(P\ge61\) and \(r\ne v_\eta(\beta-1)\).

The [verifier](grid_affine_word_gaussian_witness.py) needs odd
\(r=2k+1\). It can use equality for \(h\equiv2\bmod4\) when
\(P\ge61\) and \(r>\operatorname{bitlength}(P)\), since then
\(2^r>2P>(\sqrt P+1)^2\). Both screened orientations at
\(h=166096350\) have a 113-bit parent. They meet this condition with
\(r=83048175\) and \(k=41524087\). This moves one doubling from
verification to preparation. Their primality remains open.

## Descent

A divisor congruent to one modulo \(Fz\) has a cofactor with the
same congruence, since \(\alpha\equiv1\bmod Fz\). Also \(\beta\)
is an associate of z. A proper split therefore gives
\[
 1+F^4\beta=(1+F\beta u)(1+F\beta v),\qquad uv\ne0.
\]
Expansion yields \(u+v=Ft,\ t+\beta uv=F^2\) for a Gaussian integer t.
It is nonzero since \(\beta\) is a nonunit coprime to F. Eliminating
v gives
\[
 \beta u^2-\beta tFu+F^2=t.
\]
Keep t fixed and allow both u and F to vary. The two root exchanges
\[
 u'=tF-u,\qquad F'=\beta tu-F
\]
are integral involutions preserving this equation. At every step F
is congruent modulo \(\beta\) to the original F up to sign, so F
never vanishes.

Put \(B=|\beta|=\sqrt P,\ U=|u|,\ V=|F|/\sqrt B\). While \(u\ne0\)
we have \(U\ge1,\ V\ge1/\sqrt B\). If \(U\ge V\) and
\(|u'|\ge U\), then \(|u'|\ge |tF|/2\). Hence
\[
 |t|\sqrt B\,UV/2\le |uu'|\le V^2+|t|/B
                 \le UV(1+|t|/\sqrt B).
\]
If \(V\ge U\) and \(|F'|\ge|F|\), then
\(|F'|\ge|\beta tu|/2\). The same estimate holds with
\(|FF'|/B\) in the middle and \(U^2\) in place of \(V^2\).
Both estimates contradict \(\sqrt B/2>1+1/\sqrt B\), which follows
from \(P\ge61\), since \(|t|\ge1\). One of the two exchanges
strictly decreases the nonnegative integer \(|u|^2+|F|^2\). Continue
until \(u=0,\ F=F_0\), where \(t=F_0^2\).

## All possible reverse paths

Two consecutive exchanges of the same coordinate would undo one
another, contradicting strict decrease. The last forward exchange
changed u. Thus the reverse path starts with a u exchange, alternates
coordinates and has either \(2m\) or \(2m+1\) exchanges, with m
the number of F exchanges. For \(m=0\) the only possible path has
one exchange and the original u equals \(tF\), forcing \(v=0\).
So \(m\ge1\).

Set \(u_0=0\). After each complete pair of reverse exchanges,
\[
 u_j=tF_{j-1}-u_{j-1},\qquad F_j=\beta tu_j-F_{j-1}.
\]
An optional last u exchange leaves \(F_m\) unchanged. In both cases
\(F_m=\eta^r\) and \(|F_m|>|F_0|\). Write \(\lambda=\beta t^2=\beta F_0^4\).
The first pair gives \(F_1=(\lambda-1)F_0\). For \(j\ge1\) use
\(\beta tu_j=F_j+F_{j-1}\) to obtain
\[
 F_{j+1}=(\lambda-2)F_j-F_{j-1}.
\]
Consequently \(F_j=F_0 Q_j(\lambda)\) for the integer polynomials
\[
 Q_0=1,\quad Q_1=X-1,\quad Q_{j+1}=(X-2)Q_j-Q_{j-1}.
\]

As \(F_0\mid\eta^r\), a nonunit \(F_0\) would be divisible by \(\eta\).
Then \(\lambda\equiv0\bmod\eta\) and all \(Q_j(\lambda)\equiv1\bmod\eta\)
by the recurrence in \(\mathbb F_2\). The quotient \(F_m/F_0\) would
be a unit since its only possible prime divisor is \(\eta\), contrary
to strict growth. Thus \(F_0\) is a Gaussian unit, \(F_0^4=1\) and
\(\lambda=\beta\).

Evaluating the recurrence and its derivative at 1 gives, for each
integer \(s\ge0\),
\[
 \begin{aligned}
 (Q_{3s},Q_{3s+1},Q_{3s+2})(1)&=(1,0,-1),\\
 (Q'_{3s},Q'_{3s+1},Q'_{3s+2})(1)&=(-s,2s+1,-s-1).
 \end{aligned}
\]
Indeed the initial triples are \((1,0,-1)\) and \((0,1,-1)\).
Each next derivative is \(Q_j(1)-Q'_j(1)-Q'_{j-1}(1)\), giving the
displayed triples by induction. Since \(\beta\equiv1\bmod\eta\)
and \(\eta\mid Q_m(\beta)\), one must have \(m=3s+1\).
Now \(Q_m(X)=(X-1)H_m(X)\) with \(H_m(1)=2s+1\) odd.
Thus \(H_m(\beta)\) is a unit modulo \(\eta\) and
\[
 r=v_\eta(F_m)=v_\eta(Q_m(\beta))=v_\eta(\beta-1).
\]
This requires \(2^r\le|\beta-1|^2\le(|z|+1)^2\), proving the claim.

## Why the boundary needs a guard

At \(h=14,\ r=7,\ z=7+8i\), the parent has prime norm 113 and
\(v_\eta(\beta-1)=7\). There is a proper split
\[
 114689+131072i=(-7+120i)(1033-1016i).
\]
Subtracting one from the factors gives \(Fz\) times \(i\) and
\(8-9i\), respectively. This violates the divisor exclusion when
the size check is dropped. The second factor has composite norm.

A separate example also passes the full terminal test at the
unguarded boundary. Set \(z=-5+4i,\ P=41,\ h=10,\ r=5\). Here
\(\beta-1=4-4i=iF\), and
\[
 \alpha=-5119+4096i=(5-36i)(-131-124i),\qquad
 N=|\alpha|^2=1321\cdot32537=42981377.
\]
Both norms are prime. The two factors minus one equal \(Fz\) times
\(-i\) and \(-4-3i\), respectively. The orientation modulo N is
\(I=10755839\). Use \(x=39369776,\ d=x^3-x,\ R=(x,1)\) on
\(d y^2=X^3-X\). Here \(\gcd(d,N)=1\). Independent affine arithmetic
gives the following reductions.

| Prime | I | x | d | \(V=[4]R\) | \([-5+4i]V\) |
|---:|---:|---:|---:|---|---|
| 1,321 | 257 | 13 | 863 | (783, 890) | (0, 0) |
| 32,537 | 18,629 | 6 | 210 | (23144, 6683) | (0, 0) |

The projective verifier after two doublings returns the abscissa
30,315,091 modulo N and passes the oriented terminal test. The guarded
verifier requires three doublings and rejects this witness.
