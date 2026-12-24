# How far can the quadratic unit weights extend?

## Outer limits · December 23, 2026

The [weighted range rule](gfn_family_four_sign_units.md) allows
at most **227,896,140 raw signed entries** over all nonnegative
integer weights. The 52-bit projection coefficients in the
[resident representation](gfn_family_four_sign_resident.md)
tighten this to **22,883,080** and force $k\le8$. Only the
first three weights have the existing census. Both upper bounds
relax some arithmetic tests and grant every new entry both signs.

### A finite limit from the predecessor term

Let $\eta=1+\sqrt2$, $n=2^{21}$, $Q$ the eleven-field product,
$U=.995Q$, $C=U/5413$, $r=x+y\sqrt2$, $v=|x-y\sqrt2|$ and
$H=rv$. Continue the independent sufficient rule as written,
with $R=A+2B$ for $\alpha^8=A+B\sqrt2$ and $L_k$ the absolute
row sum for $(\sqrt2-1)^k$. Since $R\ge r^8$ and $L_k\ge\eta^k$,
any passing entry satisfies

$$
r^{16}<\sqrt2 C\eta^k,\qquad
v^{16}<\sqrt2 C/\eta^k,\qquad
2n\eta^k r^8<U,\qquad H^8<C .
$$

The first and third imply $r^{24}<\sqrt2 CU/(2n)$, giving
$r<72000000$. The earlier [height proof](gfn_family_four_dual_norm.md#which-100-million-digit-inputs-fit)
still excludes $v<2$, since even $16(2\cdot72000000)^{2^{23}}$
has fewer than 100 million digits. Thus
$833544587590\le H\le905413926885$. The second and third
inequalities now yield

$$
\eta^{3k}<\frac{\sqrt2 C U^2}{4n^2 H^{16}},
$$

so $k\le78$. The coupled rule is stricter. These limits
retain the stated predecessor debit even when the leading
term is perfectly balanced.

### Counting by real embeddings

Write $\theta=\log_\eta(r/\sqrt H)$. The radius limit implies
$0\le\theta<5$. Multiplication by $\eta$ is an integral
unimodular map $(x,y)\mapsto(x+2y,x+y)$, preserving H, the
common gcd s and the parity of the primitive first coordinate.
It shifts the signed log ratio by one. Conjugation reverses
that ratio. Reduce to the nearest integer and choose signs
to get a nonnegative representative with $0\le\theta_0\le1/2$.
Each such representative supplies at most ten possible radii
in the original range, from $\theta\in\mathbb Z\pm\theta_0$.
A positive radius fixes the integral pair uniquely.

At the representative, the smaller divided by the larger
of $x,y\sqrt2$ is $(r-v)/(r+v)\le(\eta-1)/(\eta+1)<.415$.
The [integer count](gfn_family_four_sign_horizon.py) takes
both orientations, including the axes, giving 22,789,614
signed representatives under this relaxed slope. For each
primitive direction $(a,b)$ use $G=|a^2-2b^2|$, $H=s^2G$,
even $sa$, and the two-curve constraint $G<\delta^2s^2$,
with $\delta=2$ for even a and 1 otherwise. These reduce to
an interval of s with stride one or two. The maximum dominant
coordinate follows from $H\ge(1-.415^2)\max(x^2,2y^2)$.

### Limit imposed by the signed 32-bit column

Let V be the product of the six fixed fields and $q=1091043329$
the smallest. For bit multiplier three the direct projection
requires the nearest integer to

$$
-\frac{3V2^{52}}{2^{18}q}\frac{A}{H^8}
$$

strictly above $-2^{31}$. Since
$A/H^8=(v^{-8}+r^{-8})/2$, this forces $v>610161$.
Consequently $r<1483894$, the second embedding bound forces
$k\le8$, and $(H-v^2)/(H+v^2)<.418$. Counting directly
inside this cone without axes gives the resident ceiling.
Additional limits on carry magnitude, initial scaling and
terminal constants could narrow it further.

### Screening and prices

The [published 38-bit cut](gfn_family_four_sign_window.md)
left 4,772,712 of 7,064,788 signed inputs. Granting every
extra resident entry free passage gives at most 20,591,004
at that depth. For a hypothetical cutoff b, use the earlier
log-rate proxy of $85\cdot1540626/b$ jobs and later retention
$38/b$. Both scale inversely with b. Before integer rounding
the required shallow supply is 3,446,137.11 at every b.
The existing pool already exceeds it.

| Depth b | Projected resident ceiling | Required jobs | Maximum all-in premium over 85 bits |
| ---: | ---: | ---: | ---: |
| 86 | 9,098,350 | 1,522,712 | 1.17645% |
| 90 | 8,693,979 | 1,455,036 | 5.88233% |
| 96 | 8,150,605 | 1,364,096 | 12.94117% |

The premium is $1540626/\lceil85\cdot1540626/b\rceil-1$.
It must cover all extra work, including deeper screening.
The model supplies no optimal depth without a screening cost
curve. These are sensitivities for equal heights and independent
outcomes. No new screen, primality label or timing credit enters.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 /usr/bin/python3 -B gfn_family_four_sign_horizon.py
~~~

One low-priority M4 thread took .76 CPU / .78 wall seconds,
with 13,352,960 bytes peak RSS.

The publication replay reproduced both ceilings and
the cone count in .59 CPU / .60 wall seconds.
