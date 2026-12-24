# Fifteen-term squares using scalar and quadratic evaluations

## Protocol before testing the maps · December 21, 2026

The [quadratic inventory](gfn_discovery_odd_check.md) found
a 12-field, 15-term alternative with a product allowance of
7.25 / 9.4444 ordinary products per field word at the two
wide prices. That comparison gave both linear maps for free.
Price a signed \(3\times5\) transform in the 15-term algebra.

A design pilot found that the largest twelve narrow fields
with \(p=-1\bmod 15\) have only 357.2774 product bits,
below the ideal minimum 357.7642. Admit also \(p=11\bmod15\)
when two is a fifth power. Freeze the largest twelve at
\(p\le1103626241,\ p=1\bmod 2^{18}\). The pilot found
358.3845 bits. Require verified roots, all mixed quadratic
coordinates, the guard inventory and a separate supply check.

* Test all 15 unit and 105 pair vectors per field, the two
  signed extremes, 15 cyclic shifts of a mixed extreme and
  32 random vectors with Random(202612220419). Compare the
  encoded square to multiplication modulo \(z^{15}-2\)
  and every forward evaluation to a separate direct sum.
  Check the inverse and root scaling, and reject a missing
  twist, cubic sign and fifth-root sign. Count all constant
  products for both directions, including each sine map.
* Price these maps and the quadratic squares against the
  [common product tariff](gfn_discovery_odd_price.md) at both
  wide prices. Charge unfused twists, a separate fused carry
  estimate if available, and the screen penalties at the
  qualifying exponent. Quantify remaining range corrections
  and additions. Treat the product proxy as a gate for
  further analysis only. Use one low-priority M4 thread,
  no device work and no target primality labels.

## Follow-up after the modular replay

All twelve fields passed the 169-vector panel. The fused
result could save 2.73% / 4.43% in the product model.
Challenge the gain before further device development.

* At k = 19 use the [strip sensitivity](gfn_discovery_odd_price.md#equal-odds-sensitivity)
  at both densities and prices. Grant the entire compatible
  fraction \(8/15\) as the per-position cost. Compare with
  the actual seed-work ratio \(23856/15364\) times that
  fraction and with twice as fast compatible positions.
  Check the threshold for any gain at either fixed or
  optimized depth, and a per-word break-even penalty at
  the nominal compatible fee. Keep these extrapolations
  conditional on the stated laws.
* Check whether the same product count can use centered
  signed words in every terminal operation. Bound input
  additions, subtractions, fixed multiplies, the exceptional
  triple and the two wide products per quadratic. Compute
  the addition work for a concrete, always-recentered path.
  Compare with the old terminal as a sensitivity. Include
  the cost of inserting and removing the twist at both
  boundaries. An unpriced conversion, infeasible screen
  or failed arithmetic check prevents a time credit.

## Transform and scale · December 24, 2026

The [direct replay](gfn_discovery_odd_fifteen.py) verified
twelve primes with \(\log_2 Q=358.3844940936\). Eight are
14 modulo 15 and four are 11. In each field choose
\(t^{15}=2\) and weight coordinate i by \(t^i\). This maps
the square modulo \(z^{15}-2\) to a cyclic square since the
wrap contributes exactly \(t^{15}\). In the quadratic
extension write \(\theta^2=-3,\ \omega=(-1+\theta)/2\).
The Chinese remainder indexing \(n=10i+6j\bmod15\) reduces
to i modulo three and j modulo five. Evaluation at
\(\omega^a\eta^b\) for a primitive fifth root \(\eta\)
therefore separates into length three and length five.

At fixed j take three inputs x,y,z. The cubic outputs,
scaled by two, are \(2(x+y+z)\), \(2x-y-z+\theta(y-z)\)
and its conjugate. For each of the resulting three scalar
rows write \(S=x_1+x_4,\ T=x_2+x_3,\ U=x_1-x_4,\ V=x_2-x_3\).
Set \(C=\eta-\eta^{-1},\ D=\eta^2-\eta^{-2}\) in the split
case. In the nonsplit case divide both by \(\theta\) and
restore that factor on the odd part of each output. The
even terms at frequencies one and two, scaled by four, are

\[
 4x_0-(S+T)\ \pm\
 (\eta+\eta^{-1}-\eta^2-\eta^{-2})(S-T).
\]

The coefficient in parentheses squares to five. The odd
terms are \(2(CU+DV)\) and \(2(DU-CV)\), obtained with
\(C(U+V),(D-C)V,(C+D)U\). Frequencies four and three
negate the odd terms. Frequency zero gives \(4(x_0+S+T)\).
The inverse changes the signs and reconstructs the missing
conjugates. This costs four fixed products per row in each
direction, 24 in all. Frobenius leaves one scalar and seven
pairs for class 14, five scalars and five pairs for class 11.
A quadratic square uses \(uv\) and \((u+v)(u-3v)\).
Adding \(2uv\) to the second gives the real part, and
\(2uv\) is the coefficient of \(\theta\).

The forward scale is eight and the inverse scale is four
times the ordinary unnormalized inverse. A round trip gives
480 and a square gives **3,840**. With binary length h,
two input factors of \(B^{-2}\) and one point reduction
by \(B=2^{32}\), prepare recovery with
\(\rho=3840hB^{-5}\). Relative to the [isolated carry
fixture](gfn_discovery_odd_fifteen_carry.md#weighted-rows)
this adds a factor of 256 to the input scale. The
[independent recurrence and connected check](gfn_discovery_odd_fifteen_review.md)
verified 3,120 trace identities and 2,520 first CRT words.
The isolated scale and the omitted input twist each changed
all 2,520 words when used at the connected boundary.

All 2,028 vectors passed direct evaluation, inverse and
integer weighted convolution. Per field, dropping the output
unweighting changed 168 of 169 vectors, the wrong cubic sign
154 and the wrong fifth-root sign 163.

## Signed operations and work

The [centered replay](gfn_discovery_odd_fifteen_cost.py)
checked 30,420 scalar output words. With \(J=\lfloor p/2\rfloor\),
each sum or difference has magnitude at most \(2J<p<2^{31}\).
Recenter after every operation, including each doubling for
multiplication by two, three and four. For a fixed centered w
use \(q=\operatorname{round}(wB/p)\). Then
\(\lvert xw-p\operatorname{round}(xq/B)\rvert\le
p(1/2+J/(2B))<p\), and the rounded coefficient fits signed
32 bits. The largest unreduced point numerator has magnitude
at most \(3J^2<Bp/2\). Subtracting a centered Montgomery
correction keeps the numerator below \(Bp<2^{63}\) and the
quotient strictly inside \((-p,p)\).

| p modulo 15 | Forward sums | Point sums | Inverse sums | Fixed products |
| ---: | ---: | ---: | ---: | ---: |
| 14 | 107 | 28 | 124 | 24 |
| 11 | 107 | 20 | 112 | 24 |

The mean is 16.82222 modular sums per field word, plus
recentering, raw wide sums, reductions and movement. For
perspective, two eight-term schoolbook squares accumulate
72 products into 16 outputs with 56 additions and up to
14 reused input doublings. These partial counts alone give
no timing ratio.

| Twist handling | Product saving at w = 1 | Product saving at w = 2 |
| --- | ---: | ---: |
| Both explicit | −3.6381% | −.9458% |
| Only inverse folded into recovery | −.4042% | 1.8257% |
| Both fused with paired carry | 2.7334% | 4.4322% |

These compare to the [full paired control](gfn_discovery_odd_price.md#products-with-a-full-paired-carry).
The fused method adds a wide product per position and supports
the whole grid under the .9988Q guard, with upper bound
.998369670Q. The [word audit](gfn_discovery_odd_words.md)
also found unsafe raw rows in the competing 17- and 19-field
paths and a valid nine-field strip. Grouping four columns at
a time repaired all 3,060 adversarial cases.

## Cost after screening

The [supply replay](gfn_discovery_odd_fifteen_supply.md)
found 5,108,711 distinct survivors through 32 bits from
7,840,000 products at \(k=19,\ u=2\). All 2,800 diagonal
checks agreed. The conditional diagnostic gives 1,757,827
jobs at the original depth. The progression expands sixteenfold.
Even allowing a free compatibility gate and a fraction \(8/15\)
of positions, the counted seed work gives a variable fee
of \(16(8/15)(23856/15364)=13.24988\) times the reference.

Under the historical December 21 model the optimized break-even
per-position fractions at nominal yield were .305631 and .819764
for the two wide prices, versus .164250 and .227489 at fixed
depth. At .99 yield the optimized values were .305801 and
.820352. With the seed fee .828118, optimizing depth still
adds 1,985.10 / 20.19 nominal T4-years and 2,003.34 / 18.95
at .99 yield. At fee \(8/15\) the nominal changes are
+1,100.39 / −849.59 years, leaving −.8301 / +.7477 ordinary
products of margin per word. Halving that fee gives
−266.35 / −2,193.27 years. These sensitivities concern
the old control and assume proportional throughput.

The December 24 [independent repricing](gfn_discovery_odd_fifteen_review.md#conditional-comparison-at-the-december-24-prices)
replaces the 113-wide carry comparator with a 71-wide
direct rotation. The estimated product savings become
+.328753% / −1.412149%. Even granting full transfer to
arithmetic and optimizing depth, the counted seed fee gives
97,175.327 / 98,779.686 T4-years. Both exceed the conditional
93,490.705158 T4-year search and proof estimate by 3.94–5.66%.
Retire this design. Reopen only with a lower measured join
cost or a cheaper complete arithmetic path. No target labels
or device savings enter this comparison.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_discovery_odd_fifteen.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with numpy==2.5.5 --with gmpy2==2.3.2 --with python-flint==0.9.0 --python 3.12 python -B -u gfn_discovery_odd_fifteen_cost.py
~~~

The final M4 single-threaded runs took .19 CPU / .20 elapsed
seconds with peak RSS 20,561,920 bytes and .38 / .72 seconds
with peak RSS 44,646,400 bytes. Earlier map and word runs used
.20 / .21 and .34 / .35 seconds and two inventory pilots took
.02 / .04 seconds each. The linked studies report their costs
separately. No target search, cloud or GPU allocation.
