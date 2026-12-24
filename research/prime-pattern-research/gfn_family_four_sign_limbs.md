# Narrow level products in the quadratic carry

## Reduced-width check · December 23, 2026

Two level products can use signed 32-bit outputs in the
[rotated projection](gfn_family_four_sign_rotate.md). This is an
arithmetic alternative to the [resident host implementation](gfn_family_four_sign_resident.md),
which uses 52 fractional bits on both levels and residues.
The best saving in the wide-product comparison below is two
price units per position. The comparison covers the projection alone.

### Error bound

Let $M=2^{18}$, V the product of the six fixed fields and
$v_q=d/(((q-1)/M)(V/q))\bmod q$ centered. Take $\kappa_q=1$.
With $\ell=\operatorname{center}_{2M}(M(d\bmod2)+\sum v_q)$,
we have $Md=\ell V-\sum v_q V/q$. This follows first modulo
each q, then modulo $2M$ using $q\equiv1\bmod 2M$.
The bound $|d|<.995291V$ gives $|\ell|<.995291M+3<M$.

For multiplier $a=1,3$, put $\alpha=aAV/(MH^8)$ and
$\beta=aBV/(MH^8)$. Absorb the sign of the shifted row
into W. The reciprocal argument before the draw is

$$
\alpha\ell+\beta W\ell-\sum_q(\alpha v_q+\beta Wv_q)/q .
$$

Since $A/H^8=(v^{-8}+r^{-8})/2$ and
$B/H^8=(v^{-8}-r^{-8})/(2\sqrt2)$, their maxima are bounded
by taking $H=833544587590$ then $r=1087000$ and $v=H/r$.
Both expressions decrease in H at fixed r and increase
in r at fixed H for $r\ge\sqrt H$. Hence $\alpha<89$ and
$\beta<56$. Round the two level coefficients to L fractional
bits and the two sets of negative residue coefficients to
F and G. The total error, including the earlier reciprocal
tail, is below

$$
3M/2^{L+1}+\sum q\, (2^{-F-2}+2^{-G-1})+10^{-38}.
$$

| L / F / G | Error ceiling | Local dot bound | Shifted dot bound | Joined with draw |
| --- | ---: | ---: | ---: | ---: |
| 39 / 52 / 52 | $1.812\cdot10^{-6}$ | $1.203\cdot10^{18}$ | $1.514\cdot10^{18}$ | $2.721\cdot10^{18}$ |
| 38 / 54 / 53 | $1.888\cdot10^{-6}$ | $4.810\cdot10^{18}$ | $3.027\cdot10^{18}$ | $5.441\cdot10^{18}$ |

Both errors are below $2^{-19}$. The bounds sum absolute
products at $|v_q|\le(q-1)/2$ and $|Wv_q|\le q-1$. All
residue coefficients fit signed 32 bits. Shift the local
dot right by $F-G$ with floor before adding the shifted
dot and midpoint at G bits. Nested floors are exact here.

### Signed split

For the scaled integer levels X and Y use
$X=x+2^{14}(u+2^{32}p)$ and $Y=y+2^{13}(t+2^{32}q')$
with centered low limbs and signed 32-bit high limbs u and t.
Since $|\ell|<2^{18}$ and $|W\ell|<2^{19}$, the products
$x\ell$ and $yW\ell$ each fit signed 32 bits. Widen each
before adding. For L = 39, p and $q'$ lie in $\{0,1\}$.
For L = 38 both vanish. Let R be the joined dot with draw.
The exact floor of the quantized expression is

$$
2^{46-L}p\ell+2^{45-L}q'W\ell+
\left\lfloor
\frac{2u\ell+t W\ell+\left\lfloor
(x\ell+y W\ell+\lfloor R/2^{G-L}\rfloor)/2^{13}
\right\rfloor}{2^{L-13}}\right\rfloor .
$$

The [integer replay](gfn_family_four_sign_limbs.py) checked
192 extreme boxes, signed high-word transitions, and 19,168
projections per design across eight geometries, two signs and
both multipliers. Each matched its full integer quantized floor.
All ordinary examples also matched the ideal floor. Deliberately
straddling an integer changed 203 and 190 of 384 respective
ideal floors by one. These choices use the ambiguity allowance
of the [midpoint bound](gfn_family_four_sign_range.md).

### Arithmetic price

Use the [earlier prices](gfn_family_four_repack.md#arithmetic-comparison)
with wide products w, ordinary products one and operand adds .5.
For dense dots, apply W after the second dot and before both
shifted level products. Count 12 residue products, four level
products and eight additions outside the dot accumulators. These
are the two W operations, two joins with the draw, joining high
and low pairs separately and two joins across scales. Grant free
shifts and keep the 52-bit comparison on the same split schedule
with 29 and 28 low bits. Its cost is $16w+4$. The reduced
schedule costs $14w+6$ plus up to two correction adds for L = 39.

| w | 52-bit | L = 39 | L = 38 | Best saving / old packed-digit price |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 20 | 20–21 | 20 | 0% |
| 2 | 36 | 34–35 | 34 | .15521% |

The percentages use reference prices 1,162.0625 and 1,288.5625.
They omit scheduling, transfers, emissions and all hardware
measurements. Neither design has an elapsed-time credit.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_family_four_sign_limbs.py
~~~

One low-priority M4 thread used .17 CPU / .20 wall seconds and
19,464,192 bytes peak RSS.

The publication replay repeated all 19,168 ordinary
projections per design with zero differences from the
ideal floor. It used .20 CPU / .22 wall seconds.
