# Exact interaction range on the power-of-two Eisenstein walk

## Protocol · 2026-12-19

Use both signed seeds at \(y=4\) and the ordered doubling
branches of the [integer walk](quadratic_line_radius_strip_singular_grid_cmspinoddeisdouble.md).
Hold the seed fixed when varying signs. Seek an additive
decomposition into potentials on consecutive sign intervals.
For the scalar \(x\) predict mixed differences of valuation
five at arbitrarily long gaps. For its base-five dyadic
logarithm, predict valuation exactly the number of intervening
signs when at least one intervenes, even with an exterior
prefix or suffix. Check adjacent signs separately. Reconstruct
the logarithm by truncating its telescoping sum and test
shortening the required range by one sign.

Compare every signed word through length five and then through
nine, including negative \(x\), against direct projected updates.
Use finite powers of five for an independent log check and
compare mixed determinants to the cross-product rule. Include
both signs of the boundary control. Reject an exact formula
on one discrepancy. Price the required interval width at the
lag-24 root for a pure power center. Use a tiny low-priority
replay and no production powers.

## The two address functions

Fix \(s=\pm1\) and take \(w_0=(0,-1,s)^t\), the two
seeds from (2)–(3) of the [doubling law](quadratic_line_radius_strip_singular_grid_cmspinoddeisdouble.md)
at \(y=4\). Indeed the sphere forces \(p=0,\ q=-1,\ r=\pm1\),
the oriented shell has size two and the initial symmetry
exchanges the two. Write
\[
 M_\sigma(p,q,r)^t=(2r,\sigma p-q,p+3\sigma q)^t,\qquad
 \ell=(-1,-3,2).
\]
At \(y=4\cdot 2^n\) the integer address of a sign word is
\[
 x=\ell M_{\sigma_n}\cdots M_{\sigma_1}w_0,\qquad x=1\bmod4 .
\]
Define \(\lambda=\log_5 x\) on the dyadic units \(1+4\mathbb Z_2\).
Equivalently \(\lambda\bmod 2^b\) is the unique exponent with
\(5^\lambda=x\bmod 2^{b+2}\). This also works for negative
integer addresses. Repeated squaring gives
\(v_2(5^j-1)=2+v_2(j)\) for nonzero integers \(j\), proving
existence by counting and uniqueness at each precision.

For any two positions, fix all other signs, with \(d\) signs
strictly between the chosen ones. Use the rectangular difference
\(\Delta f=f_{++}-f_{+-}-f_{-+}+f_{--}\) and \(v_2(0)=\infty\).
Then, **uniformly over both exterior words**,
\[
 \boxed{v_2(\Delta\lambda)=d\quad(d\ge1).}                     \tag{1}
\]
For adjacent signs the valuation is two if the pair has a
nonempty prefix, and at least three if the pair starts the
word. The scalar \(x\) behaves differently. If the chosen signs
are the first and last and \(d\ge4\), then
\[
 \boxed{v_2(\Delta x)=5\quad\text{if the penultimate intervening
 sign is negative},}                                          \tag{2}
\]
and \(v_2(\Delta x)\ge6\) if that sign is positive. The
penultimate intervening sign is at position \(n-2\) in
one-based indexing.

## The logarithmic rectangle

Let \(w=(p,q,r)^t\) be the state after the exterior prefix,
\(L=(a,b,c)\) the row \(\ell\) multiplied on the right by
the exterior suffix matrices in reverse time order, and \(M\)
the intervening product in that same matrix order. Then
\(p\) is even, \(q,r\) are odd, and \(a,b,c/2\) are odd.
These facts follow by induction from the state update and
\[
        (a,b,c)M_\sigma=(\sigma b+c,-b+3\sigma c,2a).
\]
Also \(p/2\) is odd after any nonempty prefix and zero at
the seed.

The four \(x\)'s form a matrix with rows indexed by the
later sign and columns by the earlier one. Let
\(D=x_{++}x_{--}-x_{+-}x_{-+}\). Since \(\Delta\lambda\)
is the logarithm of the quotient of these two odd products,
\[
                 v_2(\Delta\lambda)=v_2(D)-2 .
\]
The cross products of the two rows \(L M_\pm\) and the two
columns \(M_\pm w\), each divided by two, are respectively
\[
 R=(6ac,-2ab,-b^2-3c^2),\qquad
 C=(p^2+3q^2,6rq,-2rp)^t.
\]
Put \(G=\operatorname{diag}(1,3,1)\).
The identities \(M_\sigma^t G M_\sigma=4G\) and
\(\det M_\sigma=8\) give the cross-product action
\(\det(M_\sigma)M_\sigma^{-t}=2G M_\sigma G^{-1}\).
The two-by-two determinant therefore equals
\[
                   D=2^{d+2} R G M G^{-1} C .                \tag{3}
\]
Modulo two the column \(G^{-1}C\) is \((1,0,0)^t\).
One step sends it to \((0,1,1)^t\), which both matrices
fix modulo two. The row \(RG\) is \((0,0,1)\bmod2\).
Thus (3) has valuation exactly \(d+2\) for \(d\ge1\),
proving (1). For \(d=0\),
\[
 RC=6ac(p^2+3q^2)-12abrq+2rp(b^2+3c^2)
         =4(c/2+1+p/2)\bmod8 .
\]
This gives the two adjacent cases since \(c/2\) is odd.

## Scalar endpoints

For first and last positions the difference matrix sends
\((p,q,r)^t\) to \(2(0,p,3q)^t\), and
\(\ell(M_+-M_-)=6(-1,2,0)\). Hence
\[
       \Delta x=-36 F M e_r,\qquad F=(-1,2,0),\quad
       e_r=(0,0,1)^t .
\]
The first intervening step sends \(e_r\) to \(2e_p\) with
\(e_p=(1,0,0)^t\). Starting at \(e_p\), one further step
gives even \(p\) and odd \(q,r\). After at least two such
steps \(p=2\bmod4\). Immediately before the last intervening
step this holds whenever \(d\ge4\). In that state \(q+r\)
is zero modulo four if the preceding sign was negative,
and two modulo four otherwise. Indeed the sum after a sign
\(\sigma\) is \((1+\sigma)p+(3\sigma-1)q\) in the previous
coordinates. The last step gives \(F M_\sigma(p,q,r)^t=
2(\sigma p-q-r)\), of valuation exactly two in the negative
case and at least three in the positive one. Including the
initial factor two and 36 proves (2).

## Exact truncation of additive potentials

Allow arbitrary position-dependent functions of consecutive
sign intervals, summed in the desired residue ring, plus
a constant. If no interval covers two particular positions,
their mixed difference vanishes. Thus (2) forces a full-word
interval for \(x\bmod64\) at every length \(n\ge6\).
For \((x-1)/4\bmod16\) the same obstruction follows by
dividing the scalar differences by four.

For \(\lambda\bmod2^b\) with \(b\ge2,\ n\ge3\), the **least
possible maximum interval length** is
\[
                         \min(n,b+1).                         \tag{4}
\]
For sufficiency, begin with the all-plus word of the same
length and change the signs in time order. The increment at
position \(j\) sees the earlier signs and an all-plus suffix.
Any individual change at \(i<j-b\) changes this increment by
a mixed difference with \(d=j-i-1\ge b\), zero at this
precision by (1). Replace those old signs one at a time by
plus. Each increment now depends on the current symbol and
at most \(b\) earlier ones. The telescoping sum remains exact.
For necessity use two signs at distance \(\min(n-1,b)\).
Their gap is positive and less than \(b\), so (1) gives a
nonzero mixed difference. For \(b=1\) all mixed differences
vanish, and single-symbol functions suffice.

At the [lag-24 root](quadratic_line_radius_strip_singular_grid_cmspinoddeisread.md)
with \(K=166490646\), specialize to \(y=2^{K+1}\).
There are \(n=K-1=166490645\) signs per seed. The physical
address modulus is \(2^{K-25}\), so its dyadic logarithm
needs \(b=K-27=166490619\) bits. Equation (4) saves just
25 symbols in the longest interval. A complete table for
that interval would have \(2^{166490620}\) entries.
If retaining 28 additional high address bits directly, (4)
requires the whole word. The result concerns additive
interval decompositions of the address itself. It leaves
open computing the aggregate of a restricted mask without
materializing such tables, or using a nonlinear state.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeiswalk.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswalk.py)
checked 124 then 1,920 signed words, including 1,018
negative addresses, and matched each full histogram to the
shifted product. Enumeration of the 2,048 powers of five
modulo \(2^{13}\) independently checked the logarithms.
All 11,260 separated rectangles and 3,586 adjacent ones
passed. At the two long-gap scalar controls 240 rectangles
each had exact valuation five or at least six. The truncated
sum reconstructed 12,036 logarithm residues. Shortening
the radius from \(b\) to \(b-1\) where \(n>b\ge2\) changed
4,224 answers. Timed **.08 M4 CPU seconds**, .09 wall and
19,595,264 bytes peak RSS. No production powers, model
fitting, GPU or cloud work.
