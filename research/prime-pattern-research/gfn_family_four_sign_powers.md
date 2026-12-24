# Odd powers and square classes on the signed grid

## Result · December 23, 2026

No nontrivial odd power in $\mathbf Z[\sqrt2]$ passes the
[weighted grid](gfn_family_four_sign_units.md) conditions.
Two square classes force an additional bit in the divisor
progression, but only **92 of 4,772,712** signed survivors
through 38 bits belong to them. This saves at most a small
fraction of lookups in the specified full-grid comparison.
The screen decides no additional candidates.

Use $\alpha=x+y\sqrt2$, $x,y>0$, even x, $m=2^{22}$,
$H=|x^2-2y^2|$, $s=\gcd(x,y)$ and $\delta=2$ for even
$x/s$, 1 otherwise. The independent guards through weight
two require

$$
r=x+y\sqrt2<1087000,\qquad
833544587590\le H<992960^2,\qquad H<\delta^2s^4.
$$

The [two-curve construction](gfn_family_four_dual_norm.md)
uses the integer norm of $f_\sigma(\alpha^m)$ with
$f_\sigma(T)=T^2+\sigma\sqrt2 T+1$ and $\sigma=\pm1$.

## Odd powers

Suppose $\alpha=(u+v\sqrt2)^\ell$ for odd $\ell\ge3$.
Taking real odd roots in both embeddings gives $u,v>0$
since $r>|x-y\sqrt2|$. Reduction modulo $\sqrt2$ gives
even u. Write $w=H/r$. The absolute embedding gap of
the root is

$$
r^{1/\ell}-w^{1/\ell}=2\min(u,\sqrt2 v)\ge2.
$$

For $\ell\ge5$ this is less than $17-15=2$ since
$r<17^5$, $w>15^5$, and $r^t-w^t$ increases with
$t>0$ when $r>w>1$. For cubes the larger root is below
103. The [integer enumeration](gfn_family_four_sign_powers.py)
checks even $2\le u\le102$ and $1\le v\le72$. Six cubes
meet the embedding and height limits. Their largest s
is eight, too small for the Hasse condition.

A cube would give a structural rejection. The roots of
$f_{-\sigma}$ are primitive eighth roots whose cubes are
roots of $f_\sigma$. Thus $f_{-\sigma}(T)$ divides
$f_\sigma(T^3)$ by monic division in $\mathbf Z[\sqrt2][T]$.
At $T=(u+v\sqrt2)^m$ both embeddings exceed two by the
height bounds. In each embedding $f_{-\sigma}(T)>1$
and $f_\sigma(T^3)>f_{-\sigma}(T)$, so the smaller norm
would be a proper divisor.

## An extra progression bit

Test $\alpha=c(u+v\sqrt2)^2$ for $c=1$ and $2+\sqrt2$.
For each prime $q$ dividing either signed candidate the
original progression gives $q\equiv1\bmod 8m$ and an
embedding of $\alpha$ with order $8m$. Now take a primitive
16th root z modulo q. The two values
$(z+z^{-1})^2$ and $(z^3+z^{-3})^2$ are $2\pm\sqrt2$,
so c is a square for either embedding. The order of
$\alpha$ then divides $(q-1)/2$, forcing
**$q\equiv1\bmod 2^{26}$**. This removes odd indices
from the existing progression $q=1+2^{25}j$.

Both embeddings of c exceed one half. Thus the root has
absolute embeddings below $\sqrt{2\cdot1087000}$, giving
$v^2<1087000$. Choose $u\ge0$, taking $v>0$ if $u=0$.
For each v the exact height interval for
$H=N(c)(u^2-2v^2)^2$ gives two intervals for $u^2$.
Intersect those with the nonnegative squares, check the
embedding and Hasse bounds and apply the original three
independent guards. The resulting coordinates are distinct.

| Multiplier c | Geometries | Signed before screen | At 36 bits | At 37 | At 38 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 22 | 44 | 37 | 37 | 37 |
| $2+\sqrt2$ | 38 | 76 | 57 | 57 | 55 |

For example $(68+680\sqrt2)^2=929424+92480\sqrt2$ and
$(2+\sqrt2)(868-224\sqrt2)^2=929824+76048\sqrt2$.
Both signs of both examples pass through 38 bits.
For all 60 geometries the direct norm and two separate
field embeddings agree at each of the 628 progression
primes, giving 75,360 signed comparisons. Every skipped
index passed, including on already eliminated signs.

## Cost of the observed windows

At 36 bits the [whole grid](gfn_family_four_sign_window.md)
had 5,026,918 signed survivors and 1,775,663 intact pairs.
Freeze those 3,251,255 distinct rows and share each lookup
between both signs. Of 461 later progression primes through
38 bits, 69 of 153 in the first window and 148 of 308 in
the second can be skipped on 59 qualifying rows. That saves
**12,803 of 1,498,828,555 row lookups**, or **0.0008542%**.
This comparison prices only lookups on the fixed entering
list. Grouped powers, selection overhead, early exits and
primality tests require separate timing. The 92 survivors
provide too little supply to pursue this rule for a full
campaign. Their eventual prime yield is unknown.

## Reproduction

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_sign_powers.py
~~~

The M4 replay used 1.22 CPU seconds, 1.26 wall seconds
and 77,955,072 bytes peak RSS. A separate pilot enumerated
primitive root directions and their common scalar using
integer fourth roots and reproduced both classes and all
three survival totals. All work used local CPU arithmetic.
