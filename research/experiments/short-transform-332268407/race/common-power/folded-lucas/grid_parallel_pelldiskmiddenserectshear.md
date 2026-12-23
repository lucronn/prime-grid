# Testing diagonal compression through 268,435,456

The complete sieve removed **205,611** positions from the
[previous full screen](grid_parallel_pelldiskmiddenserectbalance.md). The
[deep patch](grid_parallel_pelldiskmiddenserectspot.md) and
[archived Mersenne divisors](grid_parallel_pelldiskmiddenserectinherit.md)
added another **7,173** after accounting for overlaps.
Of the original 67,108,864 labels, **61,545,574 are proven composite
and 5,563,290 remain unresolved**. This is 212,754 fewer unresolved
positions than at the last checkpoint.

The diagonal method reduced the number of table entries by **19.55%**.
It took 15.73 CPU seconds against 11.96 for the earlier algorithm
in this experiment. The two passes agreed at every position.

[Verification and combined loader](grid_parallel_pelldiskmiddenserectshear.py) ·
[Native comparison](grid_parallel_pelldiskmiddenserectshear.cpp) ·
[205,611 divisor witnesses](grid_parallel_pelldiskmiddenserectshear.gz)

## Which coordinates repeat?

Write \(n=1+2^a3^b,\ a=166096406+4i,\ b=104795165+4j\), with
\(0\le i,j<8192\). At a potential divisor p the match is
\(4^{a/2}=(-3)^{-b}\bmod p\). Use
\(d=\operatorname{ord}_p4,\ e=\operatorname{ord}_p(-3)\),
\(g=\gcd(d,e),\ m_x=d/g,\ m_y=e/g\). By the
[forced multipliers](grid_parallel_pelldiskmiddenserectmore.md#which-axes-need-to-be-scanned)
a hit requires \(m_x\mid a/2,\ m_y\mid b\). For eligible primes
the multipliers are odd. Starting the progressions at the first
allowed indices gives
\[
  a/2=m_x(u+2s),\qquad b=m_y(v+4t).
\]
With \(U=4^{m_x},\ V=(-3)^{-m_y}\), the two bases have order g
and a hit requires \(U^{u+2s}=V^{v+4t}\).
Both methods apply the [earlier 24 rules](grid_parallel_pelldiskmiddenserectwheel.md)
and retain the restrictions on which exponent can be divisible
by three.

Take a prime q from 5 through 47 dividing g. Test the eight signed
slopes \(c=\pm1,\ldots,\pm4\) for
\[
             (U^{2c})^{g/q}=(V^4)^{g/q}\bmod p.
\]
The common projected column step \(U^{2g/q}\) has order q.
Raising a match to \(g/q\) gives
\[
            4(u+2s)\equiv2c(v+4t)\pmod q .
\]
Consequently \(z=s-ct\) must lie in one class modulo q. Tabulate
\(U^{u+2z}\) only on that class. Compare against the progression
\(V^v(V^4/U^{2c})^t\). A match gives \(s=z+ct\). Check
the original bounds and live mask at that address and substitute
the original exponents to verify divisibility. The row restrictions
are retained. Dropping a restriction on s while building the table
only adds potential matches to check.

For an original rectangle of w by h progression indices the
enclosing interval for z has \(w+|c|(h-1)\) integers. The table
therefore needs at most
\(\lceil(w+|c|(h-1))/q\rceil\) entries. The transposed version
exchanges U and V, u and v, and their step sizes. This avoids
covering all pairs of allowed axis entries in the
[earlier balancing estimate](grid_parallel_pelldiskmiddenserectbalance.md).
The implementation tries both directions on lists of length at
least 360, keeping a change when its predicted saving exceeds
256 entries. Table sizes also adjust to the shorter lists.

## Actual bands and timings

At \(p=143762191\) the entire band is
\[
        j=5t,\qquad i=14689-2430t\bmod18941 .
\]
Since \(13\mid18941\), it follows that \(i-t=-1\bmod13\).
Here \(0\le t\le1638\). There are only 756 possible class members
in \([-1638,8191]\), compared with 8,192 raw columns.
All 47 live hits at this prime were fresh.

The largest batch came from \(p=175042501\). Its rule is
\[
                     i=22420+5856j\bmod70017.
\]
Of 961 raw hits, 146 remained at the previous cutoff and three
had already been removed in this pass. The replay checks both
bands by direct modular powers over all columns and rows, verifies
their starting positions and translations, then compares them with
the saved witnesses.

| Measurement | Count |
|---|---:|
| Trial primes reaching the axes | 1,283,943 |
| Removed entirely by the earlier rules | 46,475 |
| Using compressed coordinates | 524,929 |
| Entries in the reference pass | 10,221,443,676 |
| Entries in the new pass | 8,223,533,660 |
| Removals on compressed progressions | 83,195 |
| Distinct primes giving new removals | 172,307 |
| Primes giving at least two new removals | 22,117 |
| Positions removed by those 22,117 primes | 55,421 |

The common catalog took 5.85 CPU seconds. The two matching loops
ran in sequence on one low-priority thread. The new pass also wrote
its explicit witness list. These timings cover the small-divisor
screen and exclude compilation. The saved list records each fresh
position exactly once, in increasing divisor order.

## Combining the evidence

| Cumulative screen | Newly excluded | Remaining |
|---|---:|---:|
| Complete through \(2^{27}\) | | 5,776,074 |
| Complete through \(2^{28}\) | 205,611 | 5,570,463 |
| 70 by 54 patch through \(2^{30}\) | 26 | 5,570,437 |
| Archived divisors above \(2^{28}\) | 7,147 | 5,563,290 |

The new interval overlaps four of the 30 patch witnesses and
272 of the 7,419 archive positions. The patch and archive removals
were disjoint. The combined mask has 3,052,899 survivors with
\(3\mid a\) and 2,510,391 with \(3\mid b\). The patch retains
277 candidates.

The Python replay proves the small divisors prime with FLINT and
checks each new exclusion by integer modular powers. A separate
byte-level reconstruction used \(4^{a/2}(-3)^b=1\bmod p\) and
deterministic small-prime checks at bases 2, 7 and 61. It agreed on
every intersection count and the final SHA-256. Below are the
digests of the uncompressed witness lines, the complete \(2^{28}\)
mask and the combined mask. Each witness line is column, row and
divisor in decimal. Rows increase from zero, column zero first in
the low bit.

~~~text
6bd2596ed90d964d018da8c87f6304f9d07da29e6154367aeb772386185fb774
ce29b73b229bbc68c43966283100d61c5e8a70c71100ecf4b1fecca2a66b2f65
4e1078b6ec8c694a0dc5ba84e2cc7960efc086c4dc80e3a38dca0c29464f0ee9
~~~

## Revised one-year threshold

Using the [same midpoint and independent model](grid_parallel_pelldiskmiddenserectrate.md)
the product \(\prod_{p\le 2^{28}}p/(p-1)\) over 14,630,843 primes
is 34.56737963. This gives \(r=1.50105086\cdot10^{-7}\) per
ordinary position. Assign \(r'=1.60826641\cdot10^{-7}\) to the
277 deeper survivors. The selective archive screen receives no
extra probability credit. Starting with the deeper positions gives
\[
  277+\left\lceil
  \frac{\log(1/2)-277\log(1-r')}{\log(1-r)}
  \right\rceil=4{,}617{,}727 .
\]
This is **3.57% fewer tests** than 4,788,741. A year of 365.25 days
allows **6.83 seconds per full test** on one device, including
overheads. Fourteen attempts in the patch give a modeled 0.000225%
chance. The entire remaining grid gives 56.62% in the model,
or 48.73% with a 20% reduction in both prime rates. Sieve attrition
does not establish the actual prime count.

At the new threshold the [shared-modulus bound](grid_parallel_pelldiskmiddenserecttraffic.md)
still requires over 191 TB per full residue. For that dense chain,
even charging one full write per 4,096 steps exceeds 1.53 years
at 320 GB/s. This calculation concerns explicit full-width residues.

Call **survivors()** to verify and load the combined row integers.
Append **--rebuild** to rerun the two native methods on the new
interval and compare their mask and witnesses against the saved data.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectshear.py
~~~
