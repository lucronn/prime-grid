# Can precomputed powers close the remaining screening gap?

## Protocol before rerunning the selection · December 24, 2026

With equal job costs and nominal yield the [selected graph](gfn_family_four_sign_closure.md)
still exceeds the scalar budget. Before designing a device implementation,
test how much of the difference can disappear by starting each repeated
square at a larger, precomputed integer.

* Use the same 38-bit inputs, three demand bounds, dependency graph,
  batch inversion, overlap rule and price scenario. For every split
  generator and rational basis take the largest exact prefix whose
  coordinates are below the three-limb radix $R=2^{87}$. Require a
  canonical reduction step from this range. Count one conversion for
  each regular rational basis and two for each split pair, including
  the product with the square root of two. Use free common constants.
  Reoptimize the inventory. Independently count remaining squares,
  products, savings and parity ceilings. Check all starting values
  against direct powers at three synthetic primes near the bottom,
  middle and top of the late range, with a residue class that
  excludes them as divisors. Include both embeddings.
* Give the same selection problem free conversions and free intermediate
  rational products in a second run. This grants the full possible
  benefit of absorbing the scale offset into the scale tree under a
  two-product final tag cost. Test whether the **lower bound** for
  the buffered demand still exceeds the break-even allowance at equal
  job costs. Price the two smaller demands separately. A failure to
  exclude parity leaves the cheaper schedule open.
* One low-priority thread and public outcomes only. Use the bound to
  decide whether to build a faster join. The model grants free root
  selection, matching, memory and verification and perfect utilization.

### Follow-up before charging conversions alone

The first charged lower bound at the smallest demand was
5,386,485, only 513 units short of excluding the scalar price.
Give each price schedule three additional dual probes at 296, 313
and 323 to test the smaller demands. The free relaxation let the
buffered price fit. Keep its intermediate scale products free
and restore the two conversions per split and one per separate
rational entry. Test whether **that** bound leaves any room
in the nominal budget.

## Result

Precomputing the first few squares cuts the estimated list
cost. Under the specified charges the **nominal** demand of
3,438,353 signs still needs at least **5,395,404** units.
At equal job prices the [scalar comparison](gfn_family_four_sign_margin.md#deployment-frontier)
allows at most **5,386,998** units. Even giving away the
entire fixed inversion allowance of 3,273 leaves a gap of
5,133 units. A faster join by itself cannot make this
particular schedule competitive. A change to how the
lists are generated or a change in relative job prices
could reverse the comparison.

### Starting at an exact integer power

For each split basis generate an integer pair $(A,B)$
by repeated application of
$(x,y)\mapsto(x^2+2y^2,2xy)$ beginning at its generator.
Stop at the last pair with both entries below R. For a
rational basis start at $(p,0)$. After j applications,
projecting the pair gives the desired power $2^j$ in either
embedding. All subsequent squarings are ordinary modular
operations. With p equal to two stop the forward ladder at
$2^{21}$, keep the half exponent inverse for the stripped
offset, and square once more for the regular inverse.

For each q keep the common constants $Y=R^2\bmod q$
and $Z=\rho R^2\bmod q$. Apply the reduction

$$
\operatorname{red}(t)=
\frac{t+((-tq^{-1})\bmod R)q}{R}\bmod q .
$$

Both $AY$ and $BZ$ are below $Rq$ even if A or B exceeds q.
The quotient before canonical correction is below $2q<R$.
One subtraction thus suffices. Canonically add or subtract
the two reduced outputs to obtain
$(A\pm B\rho)R\bmod q$. A rational input needs only the
first reduction. Use canonical corrections throughout.
The [earlier lazy square](gfn_family_four_roots.md#thirteen-short-groups)
used $4q<R$, which fails near the new upper endpoint.

With one conversion costing c the [driver](gfn_family_four_sign_heads.py)
charges $36(22-j)+2c$ for the split pair and
$18(22-j)+c+63$ for an unshared rational prime. The shared
rational price stays at 84. Decrease the extra arc charge
accordingly. Recompute all node charges before selection
and independently count the final squares and products.
Root construction, common constants, carry and correction
instructions, traffic and joins are still outside this tariff.

### Bounds and selected panels

Each row uses the same three demand levels and the
[cut certificate](gfn_family_four_sign_closure.md#why-the-flow-bounds-all-selections).
Columns headed by demands are **lower bounds**. The final
column is the actual price of the sufficient buffered cut
in that row's accounting. A zero intermediate price grants
every unscaled rational product for free. A zero conversion
price grants both split inputs, including multiplication
by the radical, and the separate rational inputs for free.

| Conversion | Intermediate scale product | 3,438,353 | 3,473,085 | 3,507,821 | Buffered cut |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 21 | 21 | 5,395,404 | 5,569,842 | 5,750,187 | 5,811,678 |
| 0 | 0 | 4,932,894 | 5,093,841 | 5,259,126 | 5,260,452 |
| 21 | 0 | 5,093,250 | 5,263,110 | 5,437,407 | 5,446,545 |

For example, the full price at tick 313 returned a flow
of 762,750,603, covering 3,424,005 signs. The dual gives

$$
3273+3\left\lceil
\frac{762750603-313(4772712-3438353)}{192}
\right\rceil=5395404 .
$$

The scalar schedule leaves 2,610.307368 conditional T4-years
at nominal yield, 1,530,394 jobs and per-job parity. With
the specified minimum progression count and both reserves,
the 5,395,404-unit lower bound prices at 2,614.379441 years.
With .99 relative yield, the 1,545,853 jobs leave 1,706.222637
years or at most 3,521,202 units. The optimistic row with
both charges zero also misses this latter allowance.

The row with free intermediates and paid conversions still
misses the **buffered** nominal allowance by at least 50,409
units. Its nominal unbuffered bound leaves room. Only the
fully relaxed row leaves room at buffered nominal demand.
These are arithmetic comparisons under the chosen service
assumptions. They do not exclude different tag schedules,
a different product graph, different retention or a lower
cost against the separate 93,490.705158-year working model.

### Checks

The fully charged cut at tick 337 supplied 3,519,522
shallow signs. Its 4,305 split bases skipped three squares
per side in 4,229 cases, four in 73, five in two and six
in one. Of the 922 rational bases, 559 were shared.
The separate bases skipped two, three, four, five or six
squares in 215, 139, 6, 2 and 1 cases respectively. The
same inventory cost 6,197,436 under the original tariff.
The new 170,614 squares and 130,506 products cost 5,811,678,
saving 385,758 units on this selection.

All 8,610 split and 922 rational outputs agreed with direct
modular exponentiation at each of the three control primes.
They are all 9 modulo 16, outside the divisor progression
of either signed candidate.

~~~text
9444732965739290428921
604462909807314587353193
50169050288532603954789737
~~~

This checks the integer starts at late widths without
observing any late candidate outcomes. The synthetic primes
check the selected bases in the fully charged row. The
two free-price rows are cost sensitivities.

## Reproduction

Use the [one-thread environment](gfn_family_four_flags.md#reproduction)
with the [optional census cache](gfn_family_four_sign_generators.md#reproduction).
The first two schedules took 6.97 CPU / 7.36 elapsed seconds.
The three-schedule run with the extra bounds took 10.89 CPU /
11.69 elapsed seconds and 633,798,656 peak resident bytes
with the cache. No device measurements enter these prices.

~~~sh
probe gfn_family_four_sign_heads.py
~~~
