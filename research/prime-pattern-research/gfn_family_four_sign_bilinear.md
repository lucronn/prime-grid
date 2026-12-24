# Sharing the shifted carry product across fields

## Protocol · December 23, 2026

For the [quadratic rotated carry](gfn_family_four_sign_rotate.md)
check whether the apparent eleven extra products in the
emission step can be reduced by the
[shared-pair identity](gfn_aligned_carry.py). Retain all
eleven primes and both signs. Test both Euler multipliers,
both norm orientations and every host label. Use random
and boundary operands, verify directly against ordinary
modular arithmetic and test omitted corrections.

Compare the old scalar-radix and new quadratic rows under
the [same carry tariff](gfn_family_four_repack_price.py).
Charge one shared product per input pair and one product
plus two operand additions per participating row. Price
both wide products at one or two and operand additions
at zero or one half. Check three treatments of scaling.

* Keep the predecessor coefficient equal to one on every
  output. Give the old scalar rows the best sharing available
  across common and field-specific columns.
* Charge every output coefficient as in the previously
  priced carry. Permit sharing across both field banks.
* Grant an independently chosen unit coefficient per
  output row by free scaling and let both designs optimize
  which coefficient to remove. Check whether exchanging
  one unit coefficient for another saves any work.

Also test whether a linear identity across the four
quarter positions lowers the shared product count. Compare
the effect of charging the six transfer products where
the inputs already vary by field. Report the scope of
each bound separately from implementation timing.

Use one low-priority thread offline and the existing
public examples. Keep arithmetic on small vectors.

## Result

The common correction reduces eleven two-term output
products from 22 wide multiplications to **11.75 per
slot**, averaged over four quarters. This isolated count
omits operand additions. The old scalar output also admits
sharing. At add cost .5, the best matched comparison below
still exceeds the entire **1.17645%** proportional allowance
before charging the new reciprocal row.

## The common product

Write $t=Wh$ and $\Delta=A+B'W$ with $B'=-\sigma B$.
For each field q let $a_q,b_q$ be the centered reductions
of A and $B'$. At a slot, the local and shifted contributions
to the carry are

$$
a_qh+b_qt=(h+b_q)(t+a_q)-ht-a_qb_q .
$$

Precompute $a_qb_q$ in the row bias. Compute $ht$ once
for all eleven rows. In a canonical emission with bit
multiplier c and incoming digit d, the result is

$$
cd+(Jh+ht)+a_qb_q-(h+b_q)(t+a_q)\pmod q .
$$

The parenthesis $Jh+ht$ is common. More generally any
two common inputs x and y can share the product xy,
with two operand additions and one row-dependent product
per row. The constant bias may change for each field and
bit. If either coefficient varies with the current data,
its product with the other coefficient also needs a price.

The four positions with equal index modulo $n/4$ have
$t=(h_1-h_3,h_0+h_2,h_1+h_3,h_2-h_0)$. Put $c_i=h_it_i$.
Then

$$
c_0+c_2=c_1+c_3.
$$

Compute three of the four corrections and recover the
fourth by two additions. These four quadratic forms have
rank three over the rationals, since the first three are
independent by inspection of their cross terms. This
accounts for the .75 shared product under linear recovery.
The transfer terms $K_q(WK_q)$ satisfy the same identity
within each field. Their K inputs differ across the six
fields, so these corrections are field-specific.

The [rotated bounds](gfn_family_four_sign_rotate.md#small-lift-and-one-reciprocal)
give $|h|<2^{27}$ and $|t|<2^{28}$. Even on a transfer
with centered $|K_q|\le q/2$, both operands of the paired
product have absolute value at most $3q/2<2^{31}$.
The correction sum fits signed 64 bits. The tests use
centered residue inputs, a signed 18-bit-magnitude level,
and $q<1.104\cdot10^9$. A seven-term dot with six centered
residues costs at most
$6(552000000)^2+2^{18}\cdot552000000$ in absolute value.
The displayed emission with its carry corrections also
fits signed 64 bits. Wider lazy representatives require
their own bounds.

## Matched comparison

The formula applies to ordinary scalar dot columns too.
Let w price a wide product and f each operand addition.
Relative to dense evaluation, a fixed input pair appearing
in r rows saves $r(w-2f)-w$. This grant assumes the
row-specific constant product is precomputed and permits
the shared correction to be combined with the accumulator.
Data movement, extra reduction and bias handling can cost
more. A shared sum of corrections can be accumulated once
for a block of rows that uses exactly the same pairs.

The [enumeration](gfn_family_four_sign_bilinear.py) uses
these shared inputs.

* The five U rows each contain all six fixed residues
  $v_j$, the short level $\ell$, and h. The six V rows
  each contain h and just their own $v_j$.
* The quadratic arm also contains t in every row.
  The canonical arm adds Jh at unit coefficient. The
  charged arm treats Jh as a general column. The free
  scaling arm begins with charged rows and allows one
  arbitrary column per row to have unit coefficient.
* The comparison with the historical model permits
  a further projection row over all six residues to
  share the same pair products. The test also reports
  emissions alone. This grants the old projection tariff
  to the new split reciprocal even where the weights
  would need more precision. The actual second row,
  split products and shifts would need separate charges.

Free row scaling can normalize the W coefficient in an
output, at the cost of changing the predecessor's
coefficient. For example multiplying by $(B')^{-1}$ for
$B'\ne0\bmod q$ makes the W term a unit and gives Jh
the coefficient $(B')^{-1}$. The next inverse needs to
undo the square of that scale. The free model grants that
compensation to both arms. It also lets the scalar control
normalize $\ell$ on U and $v_j$ on V, so the same h and
Jh product serves all eleven rows.

### Why the enumeration suffices

Count only pairings of unmodified columns within each
row. Once a set of common products is available, all five
U rows have identical choices of pairs. Repeat the best
matching on all five. At the tested prices either no
pair saves anything or $5(w-2f)>w$, so any two remaining
columns can be paired profitably. In the free model an
unused column can take the unit coefficient. Enumerate
all maximum-cardinality matchings on U.

An additional pair outside this matching can contribute
to at most one other row unless both inputs are common
to all V rows. In fact only residue-residue pairs can
enter the further projection, and each V row sees only
one residue. One use outside the U matching earns at
most the setup product. Enumerate all subsets of the
extra global pairs. At each V row at most three columns
are global. A second disjoint pair must use that row's
residue. The replay checks both possibilities. This
optimizes the stated pairing class. Other linear changes
of coordinates and hardware instructions remain open.

| Scaling | Scalar shared pairs / uses | Quadratic shared pairs / uses |
| --- | ---: | ---: |
| Canonical | 4 / 23 | 4 / 29 |
| Charged | 4 / 29 | 5 / 34 |
| Free | 4 / 29 | 4 / 29 |

The table includes the projection and applies at the
three prices with profitable pairing. For example the
canonical scalar arm pairs $(h,\ell)$ across U plus three
residue pairs across U and the projection. The quadratic
arm pairs $(h,t)$ across all eleven rows plus the same
three residue pairs. At $w=2,f=.5$ this costs 16 extra
units in the output and projection rows, before the
quarter identity, plus 12 for the six transfers.

### Effect on the old per-digit tariff

Keep degree eight, the same eleven fields, and the
[original model](gfn_family_four_repack.md#arithmetic-comparison).
Let X be the optimized output and projection charge.
The matched scalar reference is

$$
11\left(18(3.5+2f)+5.5+3/16+9w/2\right)
+53+2\min(12w,7w+12f)+6w+7w+X.
$$

The middle terms charge two column pairs and a singleton
in the five-to-six transfer, then the six existing radix
products and level multiplier. With charged Jh this
reproduces the historical reference at every price.

Add $6w$ for the direct new transfer terms. The last
column optimistically saves $(w-2f)/4$ for the quarter
identity when the quadratic pair is used. For each new
transfer compare dense with the two-term rewrite itself.
Three corrections for four slots save at most $w/4$
per slot against dense, with two operand additions per
slot and two further additions per quartet. Give these
wide additions the same price as operand additions.
Grant all omitted costs for free in both columns.

| Scaling | w | f | Scalar reference | Margin | Extra paired | With quarter identity |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Canonical | 1 | .5 | 1,151.0625 | 13.542 | 17 | 17 |
| Canonical | 2 | .5 | 1,272.5625 | 14.971 | 28 | 27.75 |
| Canonical | 1 | 0 | 924.0625 | 10.871 | 11 | 9.25 |
| Canonical | 2 | 0 | 1,039.5625 | 12.230 | 22 | 18.5 |
| Charged | 1 | .5 | 1,162.0625 | 13.671 | 17 | 17 |
| Charged | 2 | .5 | 1,288.5625 | 15.159 | 31 | 30.75 |
| Charged | 1 | 0 | 929.0625 | 10.930 | 13 | 11.25 |
| Charged | 2 | 0 | 1,049.5625 | 12.348 | 26 | 22.5 |
| Free | 1 | .5 | 1,151.0625 | 13.542 | 17 | 17 |
| Free | 2 | .5 | 1,266.5625 | 14.901 | 34 | 33.75 |
| Free | 1 | 0 | 918.0625 | 10.801 | 17 | 15.25 |
| Free | 2 | 0 | 1,027.5625 | 12.089 | 34 | 30.5 |

Only the canonical case with free additions and unit wide
products leaves room, just 1.621 units per digit. Free row
scaling removes that advantage by improving the control.
The margin applies the [85-to-86-bit proxy](gfn_family_four_sign_units.md#price-and-retention-sensitivity)
proportionally to one square. The candidate mix,
projection cost, memory traffic, setup and verification
remain outside this comparison.

## Checks and reproduction

Across all eight public geometries, both signs and both
bit choices, the replay verified 50,688 field emissions,
23,040 scalar dot pairs and 12,288 transfer terms.
Removing the common product changed 47,520 emissions.
The remaining controls had zero correction modulo q.
These are independent arithmetic identities on synthetic
inputs. The [connected test](gfn_family_four_sign_resident.md)
has a separate timing protocol.

Use the [one-thread environment](gfn_family_four_flags.md#reproduction).

~~~sh
probe gfn_family_four_sign_bilinear.py
~~~

The replay used .98 CPU / 1.00 wall seconds on one
low-priority M4 thread, peak RSS 77,742,080 bytes.

The publication replay reproduced all three check
counts and the 47,520 changes when the shared correction
was omitted. It used 1.11 CPU / 1.22 wall seconds.
