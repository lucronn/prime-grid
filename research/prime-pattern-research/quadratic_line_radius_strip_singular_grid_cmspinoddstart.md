# Starting the binary shell at an odd center

## Protocol · 2026-12-19

For odd \(Y>0\), put \(y=2^hY,\ h\ge1\). Predict that every
normalized odd triple on \(x^2+2z^2+5w^2=2y^2\) comes from a
height-one seed by \(h-1\) steps of the
[five tree](quadratic_line_radius_strip_singular_grid_cmfivebranch.md),
with a different inverse sign on the first edge and a different
output coordinate. Predict an odd seed count given by the
square-index neighbor recurrence and, before strikes, order at
least \(h-1\) in the signed address polynomial with leading
coefficient \(F_{h-2}\bmod2\) for \(h\ge2\).

Check the count on **all** odd \(Y\) through 49, then 125.
At \(Y=1,3,5,7,9,11\), then \(13,15,17,21,23,25,27,35,49\),
use every height with \(2^hY\le512\). Compare full triples to
independent enumeration. Test every inverse, the address order,
and every signed odd label against direct divisor counts with
the five selector. Compare every bin through eight address bits
without strikes and with strikes through seven and seventeen.
Keep multiples of five in the raw tree. Controls use only the
scaled unit seed, the later inverse at the boundary, and the
unstruck word in place of the masked answer. Reject each
identity at its first mismatch. Price the literal trees against
the [ordinary schedule](quadratic_line_radius_strip_singular_grid_cmspinordinaryprice.md)
without assuming access to a factorization of its center.

## Seed and inverse

Orient each odd positive triple by \(x=1,\ w=-1\bmod4\)
and \(z=-1\bmod4\) at height one, \(z=1\bmod4\) above it.
Set
\[
 u=(x+w)/4,\quad v=(x-w)/2,\quad x=2u+v,\quad w=2u-v.
\]
Then the shell is
\[
          12u^2-8uv+3v^2+z^2=4^hY^2 .
\]
Modulo eight, \(u\) is even at height one and odd later.
Thus \(v=1\bmod4\) at height one and \(-1\bmod4\) later.
The unique unit seed at \(Y=1\) is \((0,1,-1)\).
For either \(e=\pm1\) apply the earlier tree step
\[
      u'=ev,\qquad v'=2e(v-u)-z,\qquad z'=z+2e(v-3u).
\]
It quadruples the norm. At the first step \(v-u,v-3u\)
are odd, giving \(v'=-1,\ z'=1\bmod4\) from the seed signs.
Later both differences are even and the same output signs hold.

For a child choose \(e\) so \(eu'=1\bmod4\) at child height
two, \(eu'=-1\bmod4\) above two. Then
\[
       v=eu',\qquad u=e(4u'-v'-z')/8,\qquad
                         z=(4u'-3v'+z')/4 .
\]
In fact \(v'=-1+4r,\ z'=1+4s\) in the output equation
modulo sixteen forces \(r+s\) odd. Hence \(v'+z'=4\bmod8\),
which gives integrality and odd \(z\). The parent norm forces
the claimed parity of \(u\), and the equation for \(v'\)
then fixes the sign of \(z\bmod4\). This proves bijectivity
including the boundary. The output label reads **\(2u+v\)**,
with repeated representations counted separately.

## Number of seeds

Let \(S(Y)\) count the normalized seeds before any exclusions.
In the [determinant-ten lattice](quadratic_line_radius_strip_singular_grid_cmspinclass.md)
write coordinates \((z,x,w)\), \(x=w\bmod4,\ z=x\bmod2\),
with \(Q=(2z^2+x^2+5w^2)/8\). In its displayed basis
\((1,1,1),(2,0,0),(1,-3,1)\), only \(100,010,110,111\)
have odd \(Q\) modulo two. The last class lies in the
bilinear radical modulo two, so adding twice a lattice
vector preserves \(Q\bmod4\). Its representative
\((4,-2,2)\) has \(Q=7\), impossible for odd \(Y^2\).
The three other classes contain the three root axes and
have equal populations by transitivity. Exactly two have
odd triples. Of eight signs on a positive odd triple four
satisfy the lattice relation. Flipping \(w\) converts that
relation to the one used for the tree. Thus \(S(Y)\) is
one sixth of the full lattice count at \(Q=Y^2\).

For \(p\ne2,5\) the [neighbor count](quadratic_line_radius_strip_singular_grid_cmspinoddneighbor.md)
therefore gives
\[
 S(pY)=\left(p+1-\left(\frac{-5}{p}\right)[p\nmid Y]\right)S(Y)
        -p S(Y/p),
\]
where a nonintegral argument gives zero. At \(5\mid Y\),
reduction modulo five forces \(5\mid x,z\), then \(5\mid w\).
Dividing by five preserves the signs and \(S(Y)=S(Y/5)\).
Solving the recurrence at each prime gives
\[
 \boxed{S(Y)=\prod_{\substack{p^a\parallel Y\\p\ne5}}
 \left(\sigma_1(p^a)-\left(\frac{-5}{p}\right)\sigma_1(p^{a-1})\right),
 \qquad \#\text{leaves}=2^{h-1} S(Y).}
\]
Each local factor is \(p^a\) or
\(p^a+2\sum_{j=0}^{a-1}p^j\), always odd. When \(5\nmid Y\),
\(Y\le S(Y)\le Y(\sum_{d\mid Y}1/d)^2\), by squaring the
local geometric sums.

## Signed readout and low degrees

For \(N=2y^2-x^2\), the [theta identity](quadratic_line_radius_strip_singular_grid_cmspindiltheta.md)
equates the parity of representations with \(5\nmid z\)
to \([N=2,3\bmod5]\,\tau(N)/2\bmod2\). If \(5\nmid Y\),
the nonsquare \(2y^2\bmod5\) ensures \(5\nmid N\), and
every leaf has \(N=2z^2+5w^2=2,3\bmod5\). If \(5\mid Y\)
every leaf is removed. Apply the remaining strikes to the
actual \(N\) and read \(x=x_0\bmod2^{m+2}\), equivalently
\((x-1)/4=(x_0-1)/4\bmod2^m\). Both signs of the
integer axis matter.

Before any exclusions put \(n=h-1\) and
\(H_n(t)=\sum_{\rm leaves}(1+t)^{(x-1)/4}\) over the
binary field. Then for every odd \(Y\) and \(n\ge1\)
\[
       \operatorname{ord}_t H_n\ge n,\qquad
       [t^n]H_n=F_{n-1}\bmod2=[n\not\equiv1\bmod3].
\]
Indeed at height two and later set \(U_1=(u+1)/2\),
\(V_1=(v+1)/4,\ Z_1=(z-1)/4\). Write \(G_n\) for the
sum of \(P^{U_1}Q^{V_1}R^{Z_1}\) over leaves with
\((P,Q,R)=(1+p,1+q,1+r)\). Each height-one seed has
two children whose three exponents differ by
\((v,v-u,v-3u)\), all odd. Since \(S(Y)\) is odd,
\(G_1\) starts with \(p+q+r\).

Under \((p,q,r)=t(1+A,B,1+B)\) the first coefficient
is thus \(A\). From here the [five-tree transfer](quadratic_line_radius_strip_singular_grid_cmfivebranch.md)
applies unchanged. The two substitutions have the same
linear part, so the minimum degree increases by at least
one. At the next possible degree the coefficient operator
is \(Df=(1+A)f(0,0)+(\partial_A f)(0,0)\). This cycles
\(A\mapsto1\mapsto1+A\mapsto A\). Now
\((x-1)/4=U_1+V_1-1\), so extract \(A=0,\ B=1\)
and divide by \(1+t\). This proves the formula.
At width \(2^m\le n\), the whole word vanishes modulo
\(t^{2^m}\), so every raw signed bin has even multiplicity.
The strike mask can destroy this conclusion already at
\(Y=1,h=2\). The two signed labels \(5,-3\) give \(N=7,23\).
Striking through seven leaves an odd total.

## Replay and price

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddstart.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddstart.py)
matched 545 then 2,880 seeds on 25 then 38 complete seed
shells. Keeping just the scaled unit loses 3,362 seeds.
Across the two progression checks, 38 then 36 shells gave
4,393 triples and 4,194 inverse edges. The later inverse
alone missed all 398 first edges. All 237 low coefficients
passed. Direct divisor counts agreed at 3,208 then 4,454
labels including 3,812 negative coordinates overall.
All 113,442 bins passed. Dropping strikes changed 4,365
of the masked bins. These are exhaustive finite checks with
no fitted features or statistical enrichment estimates.
Cost **.13 M4 CPU seconds**, .15 wall and 18,448,384 bytes
peak RSS on one low-priority core.

For the [scheduled starts](quadratic_line_radius_strip_singular_grid_cmspinordinaryproof.md)
write \(Y_0=2^{R+1}-Cu_0\) and
\(\ell=v_2(Y_0),\ Y=Y_0/2^\ell,\ h=d/2+\ell\).
Since \(5\mid C\), always \(5\nmid Y\). At each nonzero
start \(\ell=v_2(u_0)\le U-1\). Thus
\[
 S(Y)\ge Y>2^{R-\ell}\ge 2^{2097228},
 \qquad S(Y)>2^{107245323}\ \text{at odd starts}.
\]
The zero start has \(Y=1\). Even there, the full tree
has \(2^{h-1}S(Y)\ge y/2>2^{166490645}\) leaves.
All raw bins through \(m=25\) vanish since
\(h-1\ge59245322\), whereas the root needs
\(m\ge166490621\) and strikes through \(2^{20}\).

The [ordinary budget](quadratic_line_radius_strip_singular_grid_cmspinordinaryprice.md)
already charges an hour including the five masks, 18.185
M4-days of terminal sieving, 84.98–110.13 T4-days of
certification and independent replay, and 75 reserve days.
At 6.7352 T4-days per answer, even a single idealized
320 GB/s pass transfers under \(2^{61}\) bits. One bit
per explicit seed at nonzero starts or per explicit leaf
at any start exceeds this allowance before computing a
single address. The count formula uses factorization only
as a proof device. No target center was factored. A viable
transfer still needs a way to evaluate one masked address
without listing the seeds or paths.
