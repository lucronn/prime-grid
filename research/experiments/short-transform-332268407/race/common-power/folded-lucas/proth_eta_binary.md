# One binary coefficient per eligible input

The result of the complete screen would fit in **678,701 bytes**. The
[replay](proth_eta_binary.py) builds and checks the schedule, computes
four small screens and verifies contributions from a full interval of
actual divisors. A fast way to generate the selected coefficients over
the entire inverse graph is still missing.

## Population and proof

Use \(W=2^m,\ m=332192807,\ Y=2^{30},\ A=2^{166096418},\ T=2^{26}\).
Write \(h=2+3t,\ 0\le t<T,\ n_t=1+Wh\). The [first interval](proth_eta_erasure.md)
left 5,429,740 eligible labels. [Smooth orders](proth_eta_smooth.md)
removed 24. Recomputing that interval through the full label range,
including the previously clipped margin, removed another **110**.
This leaves 61,678,774 proven composites, 484 unresolved special cases
and **5,429,606 eligible**. The updated bitmap has SHA-256
00afd2defdd2abaa1b6cadc65de72c13dd4d0f24a998178473a0166b13064674.

For odd \(Y<a<A\) take \(b=a^{-1}\bmod W\) in \([1,W)\).
Keep \(b>Y,\ ab=2\bmod3\) and either \(b\ge A\) or \(a=1\bmod3\).
On an eligible input every unordered proper factor pair occurs exactly
once. Both factors exceed \(Y\), both are below \(W\) since \(h<Y\),
and at least one is below \(A>\sqrt{n_t}\). When both are below \(A\)
the residues orient the pair. The graph may include products that fail
the sieve. Only the positions queried at the end need the sieve mask.

For an eligible label the parity of its pairs is
\[
                  \big(\tau(n_t)/2-1\big)\bmod2.
\]
The number is 2 modulo 3 and hence nonsquare. A prime always gives
zero. A composite gives zero exactly when one prime exponent is 1
modulo 4 and every other exponent is even. Thus every composite zero
has a repeated factor. A selected zero still needs the base-three
Proth proof \(3^{(n_t-1)/2}=-1\bmod n_t\) and independent verification.
See the [proof and density model](proth_eta.md).

## Extracting an individual bit

Use the [normalized integer squarings](proth_eta_prefix.md).
For \(L=2^d,\ i=\lfloor\log_2 x\rfloor\), write
\(C(x)=Li+J_d(\operatorname{top}_r x)\), normalizing the leading
\(r\) bits to a state with \(P\) fractional bits. Keep all bits when
the input is shorter. Form the polynomial over \(\mathbf F_2\)
\[
 F(z)=\sum_{a,b}z^{C(a)+C(b)-mL}.
\]
For an edge write \(H=(ab-1)/W,\ q=C(a)+C(b)-mL,\ X_H=L\log_2 H\).
Here \(H=2\bmod3,\ H\ge2\). The multiplier below lets a single
coefficient collect the whole possible interval of indices for a label.

**Prefix schedule.** Take \(d=27,\ r=P=31\). For each requested \(h\),
compute \(D_h\) with depth 31 on the exact short integer \(h\), using
the same precision. Read coefficient \(e=\lfloor(D_h+4)/16\rfloor\)
of \((1+z+z^2)F\). The prefix bounds give
\[
 0<X_H-q<2+3/(8\log 2)<2.542,\qquad 0\le16X_h-D_h<2.45.
\]
Thus \(e-X_h\le1/4,\ X_h-e<(15-4+2.45)/16<0.841\).
When \(h=H\), the integer \(q\) lies between \(e-2\) and \(e\).
For any distinct allowed \(h,H\) with \(h<3T\), the logarithms
differ by more than 2.88 on this scale. A smaller \(H\) has
\(q<e-2\), a larger one has \(q>e\). This proves isolation even
from products beyond the schedule.

**Two-bin schedules.** Use \(P=63,\ r=64\) and depth 27 or 26.
Now \(0<X_H-q<2+4L2^{-63}/\log 2\). Initial truncation of \(b\)
loses at least one integer unit, so the strict lower bound holds.
Read coefficient \(s=\lfloor X_h\rfloor\) of \((1+z)F\).
The [native calculation](proth_eta_binary.cpp) computes lower bounds
for \(2^{58}\log_2(h)\) and both neighbors with error below 2 units.
In those units the excess beyond two bins is less than 0.37.
A center margin of at least 3 certifies \(s\) and forces \(q=s-1\)
or \(s\) for the matching product. The checks also certify
\(X_{h-3}<s-1\) and \(X_{h+3}>s+2\) with the required margins.
Monotonicity of the true logarithm covers every more distant product.
The neighboring labels count even if sieved out.

At depth 27 the minimum observed center margin was 148 and the
full list passed. At depth 26 it was 437. The compact version
omitted 466,646 labels on the left test and 468,226 on the right
with 12,177 in both. Its largest selected index is 1,847,379,537.
An independent 59-bit Taylor calculation with interval checks
matched both selection masks. The compact mask has SHA-256
8e78a91a2ee2e8bcb37c7ae0e89ffb7ab39afd47aef96846d984be3b30d48134.

## Conditional cost

Use the [joint assumptions](proth_eta.md) with the
[30-bit sieve](proth_eta_band.md) and marginal range 160–162 parts
per billion. The upper estimate still fits after multiplying by
\(\exp((1612818+198531+28612)/(Y-1))\) for the added trial primes.
For \(K\) selected labels put \(\mu=162K/10^9\).
Bonferroni through degree 12 gives a modeled presence floor
\[
 1-(1-160/10^9)^K-\frac{\mu^{13}}{13!}
 -\sum_{j=2}^{12}\frac{\mu^j\binom j2}{j!(Y-j-1)} .
\]
If there is a prime, fix one before taking a uniform random order
of the zeros. Any composite zero has probability one half to precede
it. The modeled square-divisibility bound gives at most \(K/(7Y)\)
expected aliases, so subtract \(K/(14Y)\) for the first zero.
All probabilities depend on these assumptions for the fixed inputs.

| Schedule | Labels | Modeled presence floor | Modeled first-zero floor | Allowed seconds per bit |
|---|---:|---:|---:|---:|
| Compact | 4,506,911 | 51.3785% | 51.3485% | 5.99590 |
| Full or prefix | 5,429,606 | 58.0518% | 58.0157% | 4.97697 |

The budget reserves 1,000 seconds and two [proof runs](proth_root_budget.md)
of 2,256,001 seconds each. Actual generation must average within
the allowance across the entire divisor range to fit that year.

## Checks and interface

The small complete graphs gave 972 matches against factorizations on
343 eligible inputs including 267 primes. The deliberate composite
zero \(796917761=127^2\cdot49409\) illustrates the repeated-factor case.
The [first 7,920 records](proth_eta_erasure.u32le) and
[110 additional records](proth_eta_binary.u32le) gave 8,020 single
hits and five double hits. Both full schedules agreed with every
direct parity and adjacent label, including cancellation of the
double hits. The new file stores pairs of little-endian unsigned
32-bit integers \(a,t\). Its SHA-256 is
37e4302dd49e23f0c67d43f6819e8ea5933b453abe22196ab8496a119ae4d17b.

Run in this directory. The native portion took 7.19 seconds on a
low-priority Mac run for the three schedules alone.
Omit the two flags for the smaller replay using archived records.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_binary.py --rebuild --grids
~~~

Use --method prefix, full or compact. The optional --schedule PATH
writes one little-endian uint32 position per selected label in
increasing label order. The full prefix schedule is 21,718,424 bytes.
The optional --values PATH consumes one low-first bit **per selected
label**, with zero padding in the last byte. It reports the zero count
and one uniform original label if any zeros exist. The file interface
was checked with a synthetic single zero at label 9.
