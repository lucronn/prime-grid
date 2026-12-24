# How much can a residue ranking add after sorting by height?

## Protocol before checking the integer ceilings · December 23, 2026

Fix the 85-bit screen for $P=(4z^4)^{2^{21}}+1$ and compare
lists on **the same eligible survivors**. Take the shortest
$K$ first as the control. Use both [published quota sizes](gfn_family_four_depth.md#a-more-accessible-price-target),
1,539,276 and 1,554,825. A preliminary calculation at the
first quota suggests at most 30, 1,962 and 12,145 tests saved
at fixed residue orders 2, 120 and 840 respectively.

* Use the [prior log error bounds](gfn_family_four_profile.md#product-and-selection-bounds)
rounded up by one unit in the last printed place. Bound both
equal-size mean lift and tests omitted at equal gross discovery
probability. Allow free ranking. Count available replacements
using the shallow inventory as a ceiling. Repeat with just
10,000 extra survivors as an illustration and check zero excess.
* Check the integer limits with Decimal exponentials and
independent rational bounds. Enumerate every quota and subset
of up to five toy rows with sorted base weights in $\{1,2\}$
and all perturbation multipliers in $\{1,2\}$. Use probabilities
equal to their products divided by 16. Count misses exactly,
including ties, omitted tests and exhausted pools.

Run [the control](gfn_family_four_swaps.py) on one low-priority
CPU thread using the standard library and published constants.

## Ceiling at the two published quotas

At order 2 the extra information can save at most **30 tests**
relative to shortest-first under the model, even with free ranking.
The table allows all 4,093,353 shallow candidates to survive in
its first two test columns. The final column needs only the
hypothetical excess $M-K=10{,}000$ and applies to either quota.

| Fixed order | Log error allowed, ppm | Mean lift ceiling, ppm¹ | Tests saved at 1,539,276 | Tests saved at 1,554,825 | Tests saved with 10,000 extra |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 9.889 | 19.779 | 30 | 30 | 0 |
| 120 | 637.848 | 1,276.511 | 1,962 | 1,982 | 12 |
| 840 | 3,960.697 | 7,952.852 | 12,145 | 12,267 | 79 |

¹ At equal list size with enough replacements, rounded up.

Let $M$ be the actual number of eligible 85-bit survivors.
The [40-bit census](gfn_family_four_even_census.md#conditional-supply-and-price-ordering)
gives $M\le4{,}093{,}353$. Its 1,844,326 is a conditional
lower bound on the **mean** supply at 85 bits. If $M<K$ the
control cannot fill its quota. If $M=K$ there are no swaps.

### Derivation

Assume the fixed-order coset model, Dedekind GRH for the fields
in the [product calculation](gfn_family_four_profile.md#one-field-for-all-the-observed-powers),
and a common terminal multiplier. After screening, assume each
conditional prime probability is
$p_i=a\exp(\eta_i)/\log P_i$, with $a>0$ common and
$|\eta_i|\le\epsilon$. This is stronger than the
[inverse-height floor](gfn_family_four_height_floor.md#lower-bounds-used-in-the-replay).
For the test-count result also require independent outcomes and
$p_i\le u=10^{-6}$. Even the unthinned product estimate
$170\exp(\epsilon)/332192806$ is below this ceiling.

Let $B$ be the shortest $K$, and let $A$ pick $K-d$ eligible
rows. Write $r=|A\setminus B|\le\min(K-d,M-K)$ and
$h=\min_{i\in B}a\exp(-\epsilon)/\log P_i$. Every row in $B$
has probability at least $h$. Each replacement from outside
$B$ has probability at most $h\exp(2\epsilon)$. For $d=0$
the relative gain in expected hits is therefore at most
$(\exp(2\epsilon)-1)r/K$. This uses no independence.

For equal or better gross discovery odds, compare sums of
$-\ln(1-p_i)$. Each of the $d$ additional omitted rows loses
at least $h$ from this sum. Each swap gains at most
$h(\exp(2\epsilon)-1)/(1-u)$ by the derivative bound. Thus

$$
 \delta=\frac{\exp(2\epsilon)-1}{1-u},\qquad
 d\le\delta r\le\delta\min(K-d,M-K),\qquad
 d\le\left\lfloor\min\left(\frac{K\delta}{1+\delta},
                              (M-K)\delta\right)\right\rfloor .
$$

The quotas set the comparison sizes. The funded order also
uses per-job prices. These ceilings compare gross odds against
shortest-first and give no price credit for screening, ranking,
proof or recovery. Terminal calibration remains open.

### Arithmetic checks

The 60-digit calculation agreed with rational bounds from six
Taylor terms and a geometric tail starting at term seven. The
bounds certified each integer and excluded its successor.
Of 25,772 finite comparisons, 4,693 matched or beat the control,
including 3,588 ties and 208 matches with fewer tests. All passed.
The M4 replay took 0.018 CPU and 0.020 wall seconds.

~~~sh
rtk proxy nice -n 19 python3 -B gfn_family_four_swaps.py
~~~
