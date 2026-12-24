# Candidate supply under a row-specific smooth-twist guard

## Protocol before the field and phase checks · December 23, 2026

The [first lift bound](gfn_discovery_twist_capacity.md) charged
$D^2$ for every row. Try the exact sum of absolute contributions
with any deterministic phase and the sharper second bound from
the [original smooth twist](gfn_discovery_smooth_twist.md#integer-square-and-field-checks).
Keep the same prime ceiling, strict word budget, field congruences,
height strip, $k\ge19$, $s\le k$, integral radices and positive
prime exponents. Allow any proof witness and full survival.

* At an output divisible by r, test the geometric mean of the
  absolute summands. Predict a factor
  $\prod_{p\mid D}p^{1-\gcd(e_p,r)/r}$ multiplying the uniform
  row, even for exponents sharing factors with r. Grant exact
  parity, the full odd product Q, and just $15/64$ in place of
  the usual $(9/16)^2$. Prove when this also covers rounded-down
  half digits. Check direct signed integer sums, both wrap cases,
  a reversed sign and dropped factors on short rings with
  $r=3,5,7,9,15,21$, $h=1,2,4$, and one to three support primes.
* For $r\le636$, test every length and field count that can meet
  the relaxed guard. Check the top compatible prime products by
  trial division and deterministic modular powers. Bound D from
  the factor $D^{2/3}$ and count bases allowing arbitrary common
  factors with their integral power. Check $r=1$ separately.
* For $r>636$ only the integral factor one is possible. Use the
  second lower bound $D/2^{636/r}$ and test every possible length
  admitting $D\ge60$. Prune by the continuous field ceiling and
  by sieving possible field primes with small divisors. Check
  remaining banks with the deterministic prime test and verify
  the largest surviving products independently. Bound the union
  over r by the largest D, with a floor of 59 for this diagnostic.
  If necessary report the support threshold at which four primes
  become possible. Compare the resulting raw count with
  1,548,532 and 1,582,313 jobs. No campaign timing credit.
* Independently check the counting method on small exhaustive
  strips. Use one offline low-priority CPU thread throughout,
  without candidate outcomes, device or holdout work.

## Result

Even with rounded-down half digits, free parity, the full odd
field product and every raw choice surviving the screen, at most
**678,955** choices fit. The exact deterministic row sum at the
original digit and guard allowances gives **477,649**. Both fall
below the [fourth-power](gfn_family_four_roots.md) and
[binary](gfn_family_four_height_floor.md) diagnostic lists.

| Row allowance | Integral factor one | Integral factor at least two | All $k\ge19$ | Only $k\ge20$ |
| --- | ---: | ---: | ---: | ---: |
| Rounded-down half digits, full Q | 675,790 | 3,165 | 678,955 | 96,861 |
| $9/16$ digits, $.99Q$ | 475,736 | 1,913 | 477,649 | 68,523 |

### An aligned output for every deterministic phase

Use $N=M+1$, $M=B^{2^k}$, $B=\prod p^{e_p}$ even, and
$m=rh$ with r odd, $h=2^s$, $0\le s\le k$. Put

$$
b_p=e_p2^{k-s},\quad g_p=\gcd(e_p,r)=\gcd(b_p,r),\quad
D=\prod_{p:g_p<r}p,\qquad R=M^{1/m}.
$$

The integer weights are $W_i=\prod p^{\lceil b_pi/r\rceil}$,
with $W_m=M$ and local radices $R_i=W_{i+1}/W_i$.
Choose output $\ell=r$ if h is even and $\ell=0$ if $h=1$.
For $j=(\ell-i)\bmod m$, define $u=(i+j-\ell)/m$. The
unscaled row contains $(-1)^u\delta_{ij}x_i x_j$, where
$\delta_{ij}=W_iW_j/(W_\ell M^u)$. Since $r\mid\ell$, the
fractional parts of $b_pi/r$ and $b_pj/r$ are opposite.
Each nonintegral pair contributes exactly one factor p to
$\delta_{ij}$. Exactly $hg_p$ values of i have $r\mid b_pi$.
Also $\prod_i R_iR_j=M^2$, so

$$
\left(\prod_i \delta_{ij} R_i R_j\right)^{1/m}
= R^2 A,\qquad
A=\prod_{p\mid D}p^{1-g_p/r}.
$$

AM–GM now bounds the sum of the absolute row weights from
below by $mR^2 A$. This is a lower bound for either
[smooth-twist envelope](gfn_discovery_smooth_twist.md#integer-square-and-field-checks)
and for the exact row sum. No independence between prime
phases is needed. For $h>1$ the output is odd, so no index is
paired with itself. For $h=1$ only index zero pairs with itself
and its wrap sign is positive. The two terms of each unordered
pair have the same sign. Choose signs on that pair to make
both positive after wrap. Thus a uniform guarantee covering
all digit vectors must also cover this aligned row.

For the published real row envelope require
$(9/16)^2mR^2A\le .99Q$. For a more generous comparison set
$|x_i|=\lfloor R_i/2\rfloor$ with the aligned signs. When
$\min R_i\ge32$ each magnitude is at least
$(31/32)R_i/2$ and $(31/32)^2/4>15/64$. The
[predecessor carry](gfn_discovery_odd_twist.md#simultaneous-carries)
uses the stronger condition $\min R_i>16(mD+2)$. Grant the
whole centered interval with free parity and require just
$(15/64)mR^2A\le Q$. This last test also relaxes a real
half-radix row envelope without the minimum-radix assumption.

Write $\lambda=704/225$ for the first comparison or
$\lambda=64/15$ for the second. From
$L=332192806<\log_2 M<H=333192839$ we need

$$
\lambda Q>m\,2^{2L/m} A,\qquad
A\ge\max\left(D^{2/3},\ D/B^{1/r}\right).
$$

Indeed every divisor $g_p<r$ of the odd r is at most $r/3$.
Also $g_p\le e_p$, giving the second inequality. These are
necessary tests only. Nonzero scales, exact carry arithmetic
and a usable proof witness still need separate verification.

### Field products and short orders

Keep $f\le22$, $fm<W=11\cdot2^{21}$ and
$q\le q_*=1103626241$, with each distinct prime field
$q\equiv-1\bmod r$ and $q\equiv1\bmod 2h$. As in the
[volume proof](gfn_discovery_twist_capacity.md#field-volume),
$m2^{2L/m}$ decreases throughout the budget. At $m=10^6$
even 22 ceiling fields fail the more generous test for $A=1$.
Take the largest allowed f at every remaining length.

Write $B=d^r\prod_{p\mid D}p^{u_p}$ with $1\le u_p<r$.
For $d\ge2$, $2^r\le B<2^{636}$, so granting every
$r\le636$ suffices. When $D=1$ and $r>1$ the candidate
has the proper divisor $d^{2^k}+1$. No length with $r=1$
passes even at the field ceiling. For $D\ge2$ use the cube
of the $D^{2/3}$ test. Thirty lengths pass at $q_*^f$.
The largest compatible products leave these upper bounds
on D, taking the union over s.

| Odd order r | Rounded-down half digits | Original allowance |
| ---: | ---: | ---: |
| 255 | 19 | 12 |
| 509 | 2 | No support |
| 511 | 14 | 8 |

Every other order up to 636 fails. The [previous count](gfn_discovery_twist_capacity.md#counting-the-possible-bases)
on each permitted support, omitting its $d=1$ term, gives the
integral-factor column. It allows primes of d to occur in D.

### Large orders and pooled bases

For $r>636$ necessarily $d=1$. The second lower bound gives

$$
\lambda Q>mD\,2^{(2L-636h)/m}.
$$

To cover $D\ge60$, visit the lengths in descending order at
each maximal f. Since $2^{636/r}<2$, stop as soon as
$(64/15)q_*^f\le30m\,2^{\lfloor2L/m\rfloor}$. Monotonicity
of the unrounded bound justifies this stop. For each remaining
length replace $(2L-636h)/m$ by its lower half-bit endpoint
and test the ceiling fields again.

The [replay](gfn_discovery_twist_phase.py) checked 12,373
remaining lengths. The two field congruences give one progression
modulo $2m$. Keep the largest f terms coprime to all primes
through 113. Every term is at least $r-1>113$, so this cannot
discard any eligible field. Even with a further rounding down
to whole bits, just 3,192 lengths remained. Taking actual
prime products left 28 banks at $D\ge60$ on the more generous
test. The replay checked these 28 and the 30 small-order banks
by independent trial division and modular powers.

Both support ceilings are witnessed by
$m=1048200$, $h=8$, $r=131025$, $f=22$.
The integer comparisons allow 117 and reject 118 for the
half-digit relaxation, and allow 86 and reject 87 for the
original allowance. A floating-point estimate only proposes
the endpoints. The lower endpoint passes at the displayed
length and the upper fails at every remaining bank. These
are ceilings for D, which must also be squarefree.

The ceilings exceed all small-order bounds, so pool $d=1$
over every r. Here D is even and below $2\cdot3\cdot5\cdot7$.
The odd part of B therefore has at most two prime divisors.
For each k put $C=\lceil H/2^k\rceil$. Allow odd part one,
each positive power of an odd prime p with $2p\le D_{\max}$,
and every $p^v q^w\le2^C$ with $p<q$ odd primes,
$v,w\ge1$ and $2pq\le D_{\max}$. Restrict single powers
to the same ceiling. The width of the strip permits at most
$\lceil(H-L)/2^k\rceil$ powers of two per odd part. Sum over
$k=19,\ldots,28$. Duplicate presentations only raise the bound.

### Checks and scope

The integer replay aligned 432 signed rows. Omitting the
wrap sign changed every one, and dropping the product weights
changed all 360 rows with nonempty support. All direct
products matched the geometric-mean formula. A direct count
through 4,095 gave 107 and 86 odd parts respectively, and
every small-strip group met its width allowance.

Run `nice -n 19 python3 -B gfn_discovery_twist_phase.py`.
One Apple M4 thread with Python 3.14.6 used 1.39 CPU seconds,
1.42 elapsed seconds and 22,331,392 bytes peak resident memory.

This comparison covers universal deterministic centered lifts
with the stated digit weights, field congruences and budget.
A fallback that handles exceptional rows separately, a proof
restricted to reachable states, different field roots, a wider
height strip, other digit weights or smaller k would require
a separate count. The existing campaign estimate receives
no speedup from these upper bounds.
