# Pricing odd terminal lengths in a generalized Fermat square

## Protocol before enumerating layouts · December 21, 2026

The [packing bound](gfn_packing_floor.md) covered divisors of
a power of two. The [weighted square](gfn_discovery_odd_twist.md)
instead uses an odd terminal length r and a binary transform
of length \(h=2^s\). A rough bit-count pilot suggested 15
fields on \(3\cdot2^{19}\) digits and 13 on \(7\cdot2^{18}\).
The number of input words grows, but the terminal wrap is a
shift and the new carry might admit a deterministic guard.
Test this before considering any physical computation.

* Derive the smallest possible worst row in the weighted
  deterministic guard over the phase of the power of two.
  Allow parity at zero cost. Test direct products for every
  small phase, a damaged weight and a wrong sign. Use the
  exact candidate bit floor and every odd r and binary length
  allowed by the price bound, including candidate families
  without any demonstrated supply. Check the actual stock of
  transform primes independently. No prime labels or fitting.
* Use [the common product tariff](gfn_skip_scale_split.md#product-accounting)
  for the original 11 fields, the paired full carry and both
  prices of a wide product. Charge the r-term schoolbook
  square one wide product per unordered pair. Grant free
  doubling, signs, interleaving, terminal centering and
  parity. Use the same alternating external layers even
  for fields outside their proven range. Check the narrow
  field cap, rounded-root cap and a hypothetical 31-bit
  implementation. Report all costs as arithmetic counts.
  A lower count must survive a comparison with at least
  the original candidate screen and a full proof budget.
* For the narrow cap, relax the terminal to \(2r-1\) wide
  products by granting free evaluation and interpolation.
  Also check a split into r scalar squares with free odd
  transforms when all fields admit the required distinct
  roots. Keep both diagnostics on the same finite search
  region. An improvement in these relaxations alone gives
  no timing credit. Report the carry savings needed to
  reopen the closest practical alternative. Use one offline
  low-priority thread and no GPU.

## Follow-up before pricing candidate supply

Four narrow schoolbook layouts improve the one-unit count.
None improve the two-unit count. With a hypothetical 31-bit
butterfly, three improve both. For every apparent schoolbook
winner, combine the actual phase, capacity, candidate strip
and a single-accumulator test. Collapse \(B=2^u v^r\) with
\(1\le u<r,\ (u,r)=1\) and v unrestricted. Grant every base
free shallow and deep survival. Find the largest k furnishing
at least the incumbent primary count in the target strip.
Allow a constant offset in a 64-bit terminal numerator and
compare with exact signed accumulation. Report every surviving
layout that beats both prices.

Use the [funded nominal and stress charges](gfn_discovery_survival.md#joint-support-and-revised-50-price)
as a matched sensitivity. Transfer the entire product saving
to **all** spending except variable high screening. This
overcredits savings on transfers, overhead, retries, proof
and independent audit. Scale the variable charge by the
number of progression positions at the same depth. Test
per-position factors 1, 1/2 and 1/4. Also allow shallower
common depths down to 70 bits with all nonscreen costs
inversely proportional to depth. Minimize this expression
analytically or by bracketing. Grant free additional supply
in this second test. A new density, phase price, different
screening method or narrower cost assignment needs a new
comparison. No reprojection as an achieved discovery budget.

## Sharp phase bound and field count

Use the [odd-square notation](gfn_discovery_odd_twist.md#exact-deterministic-lift).
Let \(R=(N-1)^{1/m}\) and \(t=2b\bmod r\) in 1 through
\(r-1\). Put \(e=e_{j+2}\), so \(e_j=(e+t)\bmod r\).
Then \(R_jR_{j+1}=R^2 2^{-t/r+\mathbf1_{e\ge r-t}}\).
For \(\beta=1/2\), the deterministic row maximum is

\[
 C_*=\frac{hR^2}4 2^{-t/r}\max(2r-1,2(r+t-1))
     =\frac{h R^2}2 (r+t-1)2^{-t/r}.
\]

Indeed the two pieces decrease in e and attain their maxima
at 0 and \(r-t\). The latter wins. Concavity gives
\(\log_2(1+x)\ge x\) at \(x=(t-1)/r\). Hence the best
phase is \(t=1\) and \(C_*\ge mR^2 2^{-1-1/r}\).
The half-radix row is sharp on even radices. Use the same
threshold as a relaxation of the proposed redundant carry
certificate, which permits rounding up even at odd radices.

For \(H=332192806<\log_2(N-1)\), f primes of product Q
must therefore meet

\[
  2Q/m>2^{(2H-h)/m},\qquad mf>2H/31
\]

under this guard with free parity. The [enumeration](gfn_discovery_odd_price.py)
compares integer powers with both adjacent binary shifts,
increasing precision only on overlap. The prime inventory
uses the sieve in [structure.py](structure.py) and a separate
deterministic modular-power check of every \(1\bmod 65536\)
position. At s = 15, 18, 19 and 20 the narrow cap permits
1,678, 225, 115 and 59 primes. For \(s<15\) first grant
every field the full 31 bits. This relaxation already rejects
all schoolbook wins in those lengths.

The integer control checked 4,608 odd rows from 212 small
phases. Dropping the factor changed 4,396 absolute sums and
dropping the sign changed 4,608 aligned sums. The
[independent audit](gfn_discovery_odd_check.md) reproduced
7,278 phase maxima, the inventory and both price controls.

## Products with a full paired carry

Charge w = 1 or 2 per wide product. Per digit across f fields
use the [existing paired matrix](gfn_skip_scale_split.md#product-accounting)
with \(\lceil f/2\rceil\) shared pairs, that many early
projection products, \(f+2\) rows of \(\lceil(f+1)/2\rceil\),
one scalar projection, \(2f\) emission products and \(4f+1\)
ordinary products. Denote this price by P. It gives
\(P(11)=113w+45\). Charge each field word \((7s+3)/2\)
for the external layers, including the old weighted recovery.
At s = 18 this equals \((504+528)/16\). Two more ordinary
products reduce the terminal. With T wide products per group
the modeled count is

\[
 mP(f)+hf\{r[(7s+3)/2+2]+wT\}.
\]

The 11-field reference uses the actual octet price
\((83+72w)/16\) after the external layers. In units of
\(2^{20}\) this gives 1,948.125 / 2,273.125. For schoolbook
\(T=r(r+1)/2\). Its terminal price alone exceeds both
references for \(r\ge191\) by the bound on mf. Even a
single field at \(s\ge29\) costs more. The count is
increasing in f. The finite region therefore covers every
possible schoolbook improvement with these prices.

| Field ceiling | Wide cost | Winning (r,s) | Best (r,s,f) | Count / \(2^{20}\) | Change in count |
| ---: | ---: | ---: | --- | ---: | ---: |
| 1,103,626,241 | 1 | 4 | 11,17,16 | 1,897.5 | −2.59865% |
| 1,103,626,241 | 2 | 0 | 7,18,13 | 2,298.625 | +1.12180% |
| 1,227,133,513 | 1 | 5 | 11,17,16 | 1,897.5 | −2.59865% |
| 1,227,133,513 | 2 | 0 | 9,18,10 | 2,277 | +.17047% |
| 2,147,483,647 | 1 | 19 | 9,17,19 | 1,842.75 | −5.40905% |
| 2,147,483,647 | 2 | 3 | 5,18,17 | 2,186.875 | −3.79434% |

At the narrow cap \(r=3,s=19,f=15\) needs to save more
than 25.25 / 21.5833 products per digit out of 244 / 427.
For \(r=7,s=18,f=13\) the gaps are 2.28571 / 14.57143
out of 199 / 345. A changed carry could reopen either case.
The larger caps receive the same correction prices even
though their working ranges and [compiled instructions](gfn_discovery_wide_grid.md#arithmetic-and-candidate-counts)
differ. Terminal inputs and signs, memory, corrections,
registers and practical carry accuracy can increase costs.

## Single-accumulator and supply test

Let \(J=\lfloor p/2\rfloor\) for an odd field. For arbitrary
centered inputs, the constant coefficient of the terminal
square before reduction ranges from \(-(2r-2)J^2\) to
\((2r-1)J^2\). The zero coordinate can be set to zero or J,
and each other pair contributes \(\pm4J^2\) independently.
Thus even an optimally offset single 64-bit exact integer
sum requires \((4r-3)J^2<2^{64}\). The signed comparison
uses \((2r-1)J^2<2^{63}\). This test concerns a raw interval
in a single accumulator. Partial reductions, a separate
carry word and different evaluation algorithms need their
own prices. The [strip check](gfn_discovery_odd_strip.py)
tests both corners on either side of each threshold.

For \(B=2^u v^r\), the same formula for \(C_*\) reduces to
\[
 C_*=(r+t-1)\,2^{s+\lfloor2b/r\rfloor-1}
 v^{2^{k-s+1}},\qquad b=u2^{k-s}.
\]
Compute the last v with \(C_*<Q\) using repeated integer
square roots, and intersect with the two Arb-certified
endpoints for the digit floor and \(N<2^{333192839}\).
Each u is a reduced residue in 1 through \(r-1\). Moving
multiples of r from a into v allows even v, with one
representation per B at a given k. Count all v, including
proper powers and nonunits. These are upper counts on
usable supply. Enumerate larger field counts as long as
either product count wins. Test one exponent at a time.

Of the three 31-bit rows winning at both prices, (5,18,17)
and (9,17,19) fail the offset cap. The only remaining
row is **(5,19,9)**. It admits 673,230,779 raw bases at
k = 21. The signed cap also admits enough. The nominal
product reductions are only .16041% / 2.22711%. For a
direct comparison of k and key supply see the
[separate candidate study](gfn_discovery_odd_supply.md#local-factors-and-conditional-survival).

## Equal-odds sensitivity

Write \(C=112524.691365\) or \(113642.000729\) for the
control at nominal / .99 density, \(E=1858.074102\) for
[variable high screening](gfn_discovery_sieve_joint.md#cost-and-next-test),
\(b_0=80+\log_2 13\), x for the product-count ratio and
g for the per-position fee ratio. The deliberately favorable
transfer at depth b costs, in T4-years,

\[
 (C-E)x\, b_0/b + E g\, 2^{23-k+b-b_0}.
\]

The second term just scales the whole high region without
adjusting the lower cutoff. The first assumes inverse-depth
job counts, identical density calibration, free additional
survivors and proportional changes even on independent
verification and audit. It uses no new observation of prime
rates or hardware. The derivative is increasing, so bisect
on \([70,b_0]\), including boundary solutions.

| Best relevant layout and price | g | Extra nominal years at \(b_0\) | Best depth | Extra nominal years at best depth |
| --- | ---: | ---: | ---: | ---: |
| Narrow (11,17,16), w=1, k=20 | 1 | 10,130.68 | 80.8020 | 1,126.23 |
| Same | .5 | 2,698.38 | 81.7677 | −239.32 |
| Same | .25 | −1,017.77 | 82.7338 | −1,572.98 |
| Wide (5,19,9), w=2, k=21 | 1 | 3,109.55 | 81.7730 | 181.56 |
| Same | .5 | −606.59 | 82.7391 | −1,157.01 |
| Same | .25 | −2,464.67 | 83.7004 | −2,464.67 |

At full per-position prices the last layout at w = 1 adds
5,396.70 years at the current depth. Its w = 2 optimized
gap is 182.33 years at .99 density. The best 31-bit w = 1
row alone, (3,18,28), would save 21.46 nominal years after
optimizing depth, but costs 4.16% more products at w = 2.
These sensitivities do not justify a schoolbook device run.

## Relaxing the terminal

In the same finite region, granting free linear maps and
\(2r-1\) wide products permits numerous gains. Requiring
r pure scalar squares forces a full split of \(z^r-2\).
No cheaper narrow row survives that stock test, including
the short lengths checked independently. Allowing unequal
multiplicands permits quadratic components and changes this
result. See the [rank and inventory proof](gfn_discovery_odd_check.md)
and [explicit length-15 maps](gfn_discovery_odd_fifteen.md).
The cutoff r = 189 is specific to the schoolbook bound.
Larger r are open for other algorithms.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_discovery_odd_price.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --with google-colab-cli==0.8.1 --python 3.12 python -B -u gfn_discovery_odd_strip.py
~~~

One M4 thread. The first replay used .92 CPU / .93 elapsed
seconds, peak 20,922,368 bytes. The first strip run and
the repeat allowing additional fields used 1.11 CPU / 1.14
elapsed seconds combined, peak 45,711,360 bytes. No device
or cloud work. The funded model retains the original screen,
1,562,267 / 1,578,064 primaries, retry caps, recovery, proof,
independent replay and audit. No campaign savings credited.
