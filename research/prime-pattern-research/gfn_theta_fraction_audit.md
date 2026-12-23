# Independent arithmetic audit of the fractional join

## Protocol fixed before running, December 21, 2026

Test the [fractional join](gfn_theta_fraction.md) with a full
diagonal-two accumulator. Predict correct two-probe matching at
26 bits with bias 3, at 27 bits with a four-way sign-bit test,
and at 28 and 29 bits with one packed low product using three
or six high bits per digit. Require 15 products per preweight,
then six, six, seven or seven products respectively per output.
Reject each formula on any exact phase-bound failure, overflow
of a stated word, or missed true hit. As adverse controls,
drop either probe or reuse the 26-bit formula unchanged at 27.

Use the two 84-bit fixtures from the
[signed join](gfn_theta_unit_screen.md#offline-checks-and-cost)
and new moduli \(q=2^w-2^{24}+1\) for w = 40, 52, 64, 78 and 84.
At each modulus use 512 complementary pairs of raw products
from Random(202612213107), alternating a sign change and a
fresh unit decomposition. Include the scales 0, 1 and q−1.
Check the limb algorithm against full products with explicit
tail removal and the exact rational phase, without importing
either earlier implementation. Report exact counts and
cost bounds. These are synthetic arithmetic identities at
fixed search exponent, with no ranking, training, new labels
or extrapolation from measured hit rates.

## Extension fixed after the first run

At 28 bits, replace the packed cross product by two XOR sign
tests. Keep the earlier implementation as an exact-phase control.
Use only new moduli \(2^w-3\cdot2^{24}+1\) for w = 43, 59, 81
and 84, 256 pairs each, Random(202612213108), with the same
generation method and rejection criteria. Record the effect of
using this correction unchanged for a 29-bit tag as a stress test.

## Exact error certificate

Set \(b=2^{29},\ 0<X,Y<q<b^3/8,\ 0\le S<q\), with the
same S on both sides. Index digits from the low end. Write
\(P=\lfloor b^7S/q\rfloor\) and compute
\[
 F=\sum_{2\le i+j\le6}x_i p_j b^{i+j-3},\qquad
 v=(\lfloor F\rfloor+2)\bmod b^4,\qquad
 R=\sum_{2\le i+j\le3}v_i y_j b^{i+j-3}.
\]
The first sum uses 15 digit products, the second three full
products and three low products. Higher diagonals vanish modulo
\(b^4,b\) respectively. Either omitted low tail has the form
\[
 e(a,c)={a_0c_0\over b^3}+{a_0c_1+a_1c_0\over b^2}
 \le {(b-1)^2(1+2b)\over b^3}<2.
\]
Thus \(b^4SX/q\equiv v+\alpha\bmod b^4\) where
\(\alpha=\{F\}+e(x,p)+X\{b^7S/q\}/b^3-2\) lies in
\([-2,9/8)\). The final phase satisfies
\[
 U=bSXY/q\equiv R+E\bmod b,\quad
 E=e(v,y)+\alpha Y/b^3,\quad -1/4<\alpha Y/b^3<9/64.
\]
Here congruence of real numbers denotes an exact integer
multiple of the specified modulus.

Use \(D=2^k,\ W=b/D\) and
\(t=\lfloor(R+\beta)/W\rfloor\bmod D\).
It suffices that \(0<\delta=\beta-E<W/2\). For a true hit
\(q\mid X_\ell Y_\ell+X_rY_r\) the two U values sum to a
multiple of b. After bias, their normalized sum exceeds a
multiple of D by strictly less than one. Flooring the individual
values gives \(t_\ell+t_r\equiv0,-1\bmod D\). This proof also
allows composite q and nonunit S. Verify each match by the
original exact test before striking any candidate.

### Biases for the full diagonal-two accumulator

* **26 bits.** Take \(\beta=3\). Then
  \(55/64<\delta<13/4<4\).
* **27 bits.** Take \(\beta=7/4+I/2\), where I is one when
  all four high bits of \(v_0,v_1,y_0,y_1\) are set, zero
  otherwise. If I is one, \(1/2\le e(v,y)<2\). Otherwise
  at least one factor is at most \(b/2-1\), so the cross terms
  sum to at most \(((b/2-1)(b-1)+(b-1)^2)/b^2\), and the
  remaining term is below \(1/b\). Thus \(e(v,y)<3/2\)
  in this case. Either branch gives \(7/64<\delta<2\).
* **28 or 29 bits with one additional low product.** For
  \(r=3,6\) respectively, let \(a_i,c_i\) denote the r high
  bits of \(v_i,y_i\). Put \(h'=a_0 c_1+a_1 c_0,\ H=h'/2^{2r}\).
  With \(s=2r+1\), bits s through \(2s-1\) of the low
  32 bits of \((a_0+2^sa_1)(c_0+2^sc_1)\) give exactly
  \(h'\). The lower product cannot carry into this field,
  and the upper product starts at bit \(2s\).
  The omitted amount \(e(v,y)-H\) is nonnegative and below
  \(2(2^{r+1}-1)/2^{2r}+1/b\) by bounding each digit in its
  interval. For 28 bits use \(\beta=3/4+H\), giving
  \(9/64-1/b<\delta<1\). For 29 use \(\beta=1/4+H\),
  giving \(194/4096-1/b<\delta<1/2\).
* **28 bits with two XORs and no additional product.**
  For digit fractions a and c, write
  \(ac=(a+c)/2-1/4+(a-1/2)(c-1/2)\).
  If the two top bits differ, the final term lies in
  \([-1/4,0]\), and otherwise it lies in \([0,1/4]\).
  Approximate by the corresponding midpoint. Let m count
  differing top bits in the two crossed pairs
  \((v_0,y_1),(v_1,y_0)\). Use
  \[
    \beta={\lfloor(v_0+v_1+y_0+y_1)/2\rfloor\over b}
             +{1-m\over4}.
  \]
  This is the midpoint estimate of the cross terms plus
  \(1/2\), with less than \(1/b\) lost to flooring.
  The two midpoint errors sum to at most \(1/4\) in absolute
  value. Including \(v_0y_0/b^3\) gives
  \(7/64-2/b<\delta<1\).

For implementation, keep the exact integer \(bR\bmod b^2\)
as the full diagonal-two sum plus b times the low 29 bits
of diagonal three, delaying the final reduction. The sum with
\(b\beta\) fits in 61 bits. Summing the low products modulo
\(2^{32}\) preserves the low 29 bits. The preweight uses
one carried accumulator per diagonal, each below \(2^{60}\).

## Bounds for the two-probe walk

For a nonhit let \(g=\gcd(q,X_\ell Y_\ell+X_rY_r)\),
\(h=q/g>1\). Under a uniform common S,
\(u=(U_\ell+U_r)/W\bmod D\) is uniform on the h-point grid
of spacing \(D/h\). Put \(z=t_\ell+t_r\bmod D\).
The two floor losses lie in \([0,2)\) in total, and the two
normalized biases sum to a number in \((0,1)\). Thus
\(z\in(u-2,u+1)\bmod D\). A false confirmation requires
z or \(z+1\) to vanish, so u must be within two of zero on
the circle. The probability is at most \(1/h+4/D\).

Use the usual high 11 bits for the head and let \(A=D/2048\).
Add a common uniform rotation, independent of S, to the stored
tag and each of its two possible probes. Given S, the chance
of visiting this link is
\[
 \left(1-{\min(\|z\|,\|z+1\|)\over A}\right)_+,
\]
where the norm is distance to zero modulo D. Indeed, the
two probes are adjacent, so for any stored tag distinct from
both, the nearer probe lies between it and the farther one
whenever the latter shares its bucket. If the stored tag equals
either, it is visited with certainty. Count each bucket once.
Since both z and \(z+1\) lie within two of u, the expression
is at most \((1-(\|u\|-2)_+/A)_+\). Each superlevel set at
height \(0<t<1\) is a circular interval of length
\(4+2A(1-t)\). Grid counts and integration in t give a walk
probability at most \(1/h+(A+4)/D\).

For the actual [shift-four keys](gfn_theta_unit_screen.md#randomization-and-accidental-matches),
the unit multipliers imply \(g=\gcd(q,(16xy)^L+1)\).
The order argument there gives \(h\ge 2^{24}+1\) for any
nonhit. At 28 bits the resulting bounds over 5,760,000 pairs
are below .430 expected false confirmations and 2,812.930
expected nonhit links, plus true hits. At 29 bits these fall
below .387 and 2,812.887. For prime \(q>2^{72}\) the respective
false bounds are .086 and .043. Crossing a head costs an
expected \(2400/A\) extra bucket probes per join. These are
expectations over scale and rotation, with no independence
assumed between pairs and no tail guarantee.

## Offline results and cost

The [integer reference](gfn_theta_fraction_audit.py) checked
the phase error by multiplying through by \(qb\), independently
of all tail and carry calculations. All first-panel formulas
passed. Both complementary probes were necessary.

| Tag bits | Sum 0 | Sum −1 | Missed true pairs |
| ---: | ---: | ---: | ---: |
| 26 | 2,306 | 1,278 | 0 |
| 27 | 2,462 | 1,122 | 0 |
| 28 packed | 2,389 | 1,195 | 0 |
| 29 packed | 1,871 | 1,713 | 0 |

Using bias 3 at 27 bits lost 1,046 of the same 3,584 pairs.
The 28-bit XOR extension had 537 zero and 487 minus-one sums
on its 1,024 fresh pairs, with no phase or hit failures.
The 28-bit packed control also retained all 1,024. Reusing
the XOR bias at 29 bits lost 54. The script prints the first
counterexample of each failed rule. Synthetic inputs cover
arithmetic boundaries independently of the search data. They
do not estimate enrichment or on-device performance.

Using the [existing cache plan](gfn_theta_unit_screen.md#offline-checks-and-cost)
with 504 designated inputs and 4,800 outputs gives
**36,360** digit products for the six-product versions and
**41,160** for the packed variants. These are 68.44% and
64.27% below 115,200 for terminal work, or 25.24% and
23.70% of the 312,381-product passing join saved. The earlier
signed design uses 52,272. The counts exclude scale and P
setup, carries, masks, shifts, packing, synchronization,
occupancy, walking, exact confirmations and all other stages.
The sieve has the same exact hits in theory. No learned
features, training or inference enter either arm.

Under the [screen tariff](gfn_wave.md), a measured fractional
saving f on the whole variable high screen and additional
campaign setup C would change cost by \(C-1429.158890f\)
T4-years. With no device timing the credited reduction is zero.
The [campaign references](gfn_wave_prefix_law.md) including
proof and independent replay remain 112,729.032848 and
113,852.375993 T4-years at modeled 50% odds. A paired full
screen with independently implemented device arithmetic and
setup is needed to measure f.

The M4 first panel used .11 user and .01 system CPU seconds,
.13 elapsed and 17,219,584 bytes peak RSS. The final replay
including the extension used .13 user and .01 system CPU
seconds, .16 elapsed and 17,399,808 bytes peak RSS. No GPU
or cloud. Reproduce from the project root with assertions enabled.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_fraction_audit.py
~~~
