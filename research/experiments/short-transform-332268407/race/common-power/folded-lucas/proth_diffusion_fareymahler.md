# Direct affine lift of the square-and-triangle readout

For a whole interval of the [regular quadratic labels](proth_diffusion_fareyreadout.md)
one can compute the parity and the 17 marked bits in a single pass
with \(O^*(2^{2r/3})\) work for a fixed multiplier range. The pass
streams points directly, without storing the decimated series.
The actual parameters require **\(2^{110\,730\,958}\) low residues**.
This is an exponent reduction from enumerating the square coordinate
through \(2^{r+O(1)}\). The resulting operation count still exceeds
the annual budget. [Integer implementation and checks](proth_diffusion_fareymahler.py)

## Fix the common low bits before testing any label

Let \(r=166\,096\,402,\ R=2^r,\ s=3073+6i,\ 0\le i<2^{26}\),
and \(h=(29s^2-5)/8\). The [two-series identity](proth_diffusion_fareyternary.md)
gives the raw bit as the parity of positive solutions of
\[
 x^2+8a^2=1+232R^2s^2=1+40R^2+64R^2h .
\]
Give \(x\) the unique sign with \(x=1\bmod4\), keeping \(a>0\).
For each point at a requested label XOR the packed value
\(2^{17}+(h\bmod2^{17})\). The top bit gives the interval parity.
The other bits give the joint readout. The same pass can maintain
one accumulator per interval when more than one is needed.

Choose \(b\) minimal with \(58s_*^2<2^{2b}\) for the greatest multiplier
\(s_*\) of interest. Set
\[
 A=2^{r+b},\quad L=\min\{r+3,\lceil(2r+2b+6)/3\rceil\},
 \qquad d=2^L,\quad m=d/2,\quad H=A/d.
\]
Then \(0<a<A\) and \(|x|<2A\). The bound \(L\le r+3\) ensures
\(d^2\mid64R^2\). For \(0\le z<d\), set \(a=z+dT\). There is a
unique \(x_0\in[0,d)\), \(x_0=1\bmod4\), with
\[
 x_0^2+8z^2=1\bmod2d .
\]
Indeed put \(x_0=1-4v\bmod d\) and solve
\(v-2v^2=z^2\bmod 2^{L-2}\) by Newton iteration starting at
\(v=z\bmod2\). The derivative is odd and each update doubles
precision. For \(r\ge1\) also \(2d\mid40R^2\).

Substitute \(x=x_0+dX\). The entire congruence modulo \(d^2\)
becomes one **affine** congruence
\[
 \begin{split}
 c&=(x_0^2+8z^2-1-40R^2)/(2d),\\
 X&=\alpha T+\beta\bmod m,\qquad
 \alpha=-8z/x_0,\qquad \beta=-c/x_0,\\
 -2H&\le X<2H,\qquad 0\le T<H .
 \end{split}
\]
The quadratic terms disappear upon division by \(2d\) and reduction
modulo \(m\). For each resulting pair test \(a>0\) and recover
\[
                s^2=\frac{x^2+8a^2-1}{232R^2}.
\]
Require an integer square and the positive root in the requested
progression. These exact tests discard all spurious points. Each
original point has a unique sign, \(z,X,T\), so there is no
multiplicity correction.

## Why all the affine searches together stay short

The difference lattice has basis \((m,0),(\alpha,1)\). Reduce to a
Gauss basis \(v,w\) with determinant \(m\). All candidates are of the
form \((\beta,0)+jw+kv\). Bounds on
\(\det(v,(X-\beta,T))=jm\) come from the four corners of the box.
At fixed \(j\), the two coordinate intervals give an exact interval
of integers \(k\) by floor and ceiling division.

For the target \(b=32,\ L=110\,730\,958,\ H=2^{55\,365\,476}\) and
\(m=32H^2\). The shorter reduced vector satisfies
\(\|v\|^2\le2m/\sqrt3\) by the reduced angle and the determinant.
The range of \(jm\) has width at most
\(\sqrt{17}H\|v\|<m\). Thus at most one line is visited per residue.
Some individual lines can be long.

For the total number of points, the map \(z\mapsto z/x_0(z)\)
is a permutation modulo each power of two through \(d\). In fact,
for distinct \(z,z'\), put \(e=\nu_2(z-z')<L\). The equation for the
two roots and \(\nu_2(x_0+x'_0)=1\) give
\[
 \nu_2(x'_0-x_0)\ge\min(L,e+2)>e.
\]
Hence \(zx'_0-z'x_0\) has valuation exactly \(e\), proving the claim.

Charge at most one initial point per \(z\). Since \(m\ge32H^2\)
at the target, a fixed \(T\) determines at most one \(X\) in its
interval. Charge each further point by its difference \((u,t)\)
from the point with least \(T\), where
\[
 0<t<H,\quad |u|<4H,\quad u=-8t\,z/x_0(z)\bmod m.
\]
For \(g=\gcd(8t,m)\) the congruence requires \(g\mid u\). Each
allowed \(u\) has exactly \(2g\) options for \(z\) by the permutation
property. Since \(g\) divides \(4H\), there are \(8H/g-1\) such
values of \(u\). Each fixed \(t\) therefore costs fewer than \(16H\)
possible differences with their residues. Altogether the number of
box points examined is at most
\[
              d+16H^2=\tfrac54 d
\]
at the stated target. The work bound hides polynomial factors in
the bit sizes for Newton lifting, modular inversion, reduction and
the final integer tests. One residue at a time suffices. The smaller
controls can have \(m<32H^2\) and use the general line loop. If
several points at one residue share the least \(T\), take the one
with smallest \(X\) first. The extra differences with \(t=0\)
have \(u>0\) divisible by \(m\), adding fewer than \(4Hd/m=8H\)
charges, within the slack from summing over only \(H-1\) positive
values of \(t\).

## A pointwise Mahler bound at the actual positions

For any subset of labels, consider the binary function of the
trial coordinate \(a\) giving the parity of its accepted points.
One can restrict to any single marked bit as well. At full size
each class of \(a\) modulo \(P=A/8\) contains at most one point
in the entire pool.

Indeed the actual bound \(4\cdot232s_*^2<9\cdot2^{64}\) gives
\(|x|<3A/2\). Also \(3\mid x\), by reducing
\(x^2+8a^2=2\bmod3\). If \(a'=a\bmod P\), the difference of the
two norms gives \(16P\mid x'^2-x^2\). The sign convention implies
\(8P\mid x'-x\), so \(24P=3A\) divides this difference.
The size bound forces equality.

With \(x'=x\) one has \(R^2\mid a'^2-a^2\). If \(a'\ne a\), then
\(\nu_2(a'-a)\le r+31\) and \(2^{r-31}\mid a'+a\).
It follows that \(2^{r-32}\mid a\), so
\(x^2=1\bmod 2^{2r-61}\). As one of \(x\pm1\) has valuation one,
the size bound gives \(|x|=1\), impossible since \(29s^2\) is
not a square. Thus \(a'=a\) and the labels coincide.

Suppose the function is nonempty on \(0\le a<A\).
Choose its occupied class \(a=z\bmod P\) with \(0\le z<P\).
Lucas' theorem gives
\[
       \Delta^{7P}f(z)=\bigoplus_{j=0}^{7} f(z+jP)=1.
\]
Thus any polynomial giving the pointwise parity with 2-adically
integral values, including a truncated binomial expansion, needs
degree at least **\(7A/8\)**. Even on the unpadded full trial
interval \(1\le a\le\lfloor\sqrt{29}Rs_*\rfloor\), its length
exceeds \(4P\), so choosing four consecutive entries of the occupied
class gives degree at least \(3A/8\). These bounds concern the
pointwise predicate. Direct aggregation or a different indexing
can avoid forming its coefficients.

## Reduced tests

Ten batches matched every recovered point against an independent
integer square scan. Each packed answer was checked separately by
factoring \(1+232R^2s^2\) and using half the divisor count modulo two.
The box routine matched 496 exhaustive small boxes. The Newton roots
and the ratio permutation were verified in full at nine precisions.

| \(r\) | First \(s\) | Labels | Low classes | Box points | Literal trials | Actual points | Packed answer | Lift CPU s | Scan CPU s |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 9 | 1 | 2 | 4,096 | 512 | 22,057 | 3 | 131,249 | 0.01849 | 0.00256 |
| 11 | 1 | 3 | 16,384 | 2,050 | 231,603 | 1 | 131,684 | 0.07617 | 0.02776 |
| 11 | 1 | 8 | 16,384 | 32,731 | 1,941,068 | 5 | 133,928 | 0.08350 | 0.19389 |
| 12 | 1 | 8 | 32,768 | 32,482 | 3,882,140 | 8 | 178 | 0.14717 | 0.36273 |
| 10 | 1 | 16 | 8,192 | 130,605 | 4,058,597 | 10 | 620 | 0.08255 | 0.34808 |

On the sixteen-label batch the lift took about one quarter of the
literal square-scan time. The timings compare two ways to recover
the same representations. Small batches often favored the literal
scan. The final single-thread low-priority replay used 1.70159
internal CPU seconds, 1.84 elapsed and 27,295,744 peak resident
bytes. Initial controls used additional CPU time.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B proth_diffusion_fareymahler.py
~~~
