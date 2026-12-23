# Can different generalized Fermat tests share a binary exponent prefix?

## Protocol · December 21, 2026

The [common multiple](gfn_common_multiple.md) changes the exponent
for a whole group. Here keep each exponent exactly as in the
[replicated order calculation](gfn_ring_sustained.md#what-the-inputs-establish).
Start the same binary power at three and combine any subset of
lanes until the next exponent bit differs. Permit branching,
arbitrary subset selection and no cost for a combined step or
subsequent residue extraction. This deliberately favors sharing.

Before the census, predict fewer than 56 common leading bits
on any two distinct products of the entire shift-four grid.
Require the nominal saving to be below .02 T4-year even at
the more expensive phase price. Reject the prediction if any
distinct products are assigned the same fixed-point code, if
roundoff leaves room for 56 shared bits or if the price exceeds
this threshold. No candidate labels or fit enter this comparison.

The pilot found 5,360,223 distinct codes and a minimum gap of
2,269,405 ticks. Before the second pass, add a bound on the
number of possible shared steps at each prefix depth using all
consecutive gaps. Verify on smaller powers with exact integer
exponents, a direct binary trie and modular residues. Include a
negative control where using the wrong branch changes the result.
Use the same cost treatment at the .99 prime-density stress.

## Bounding all selected sublists

Take \(D=xy\) on the [entire raw grid](gfn_shift_four.md#inventory-and-the-shared-calculation)
and \(N=(16D)^L+1,\ L=2^{23}\). Apply the
[side omission policy](gfn_order_remainders.md#how-many-powers-remain).
For each distinct odd prime p dividing D, take the least p-power
\(w_p\ge2^{37}\). Order the primes by their whole prime powers in
D. At odd support size 2–4, 5–7, 8, 9 omit respectively 0, 1, 2,
3 smallest such powers. Put \(W=\prod_{\rm retained}w_p\).
The order proof starts by computing \(3^E\bmod N\) for
\(E=(N-1)/(2W)\). Keep all subsequent checks. The
[fixed prime-power test](gfn_order_remainders.md#a-deterministic-order-bound)
explains why the chosen exponents are exact integers and which
terminal tests accompany each main power.

An ordinary binary computation starts at three for the leading
one. For each subsequent bit b it replaces the state z by
\(3^b z^2\bmod N\). At a shared prefix with exponent e, one
could compute \(3^e\) modulo a product of candidate moduli,
then project separately before taking different branches.
The projection is valid even if the moduli share a factor.
A prefix of t bits shares at most \(t-1\) such squarings.
The bounds charge neither storage nor extraction for this
proposal. A bound across all distinct D applies after any
choice of sieve depth, ranking, or subsequent selection.

### Certified separation

For \(S=2^{64}\) compute the following unsigned 64-bit code.
Only 305 prime axes including two occur on the grid.
\[
 C(D)=\sum_{\substack{p^e\parallel D\\p\ {\rm odd}}}
       e\lfloor SL\log_2 p\rfloor
      -\sum_{\rm retained}\lfloor S\log_2 w_p\rfloor
      \pmod S.
\]
At 160-bit Arb precision every required floor was unique.
Powers of two contribute integers to the unscaled logarithm
and disappear. Since \(D<5^{16}\), all odd prime axes are
at least five and at most six are retained, the exact
\(S\log_2 E\) equals the code up to a multiple of S and
an error strictly between −6 and 15. Allow 22 ticks for the
difference between two errors.

The [checker](gfn_shared_head.py) uses the two axis lists
separately, adding back one duplicate adjustment for every
shared odd prime. It combines the whole powers on common
supports before deciding which adjustments to omit. Every
omitted individual power is below 256. The first pass rebuilt
the axes by independently sorting composite keys by largest
prime and then value. The second used the project routines and
checked 2,400 whole-input logarithms, one at right index
\(137i\bmod2400\) per left index i starting at zero. Both
passes obtained the same sorted 5,760,000 raw codes, including
repeated products. Their SHA-256 as little-endian uint64 is

~~~text
7ce0f8a3a0ccefe84648ea25225679653eca9443d13c3e73c594d2149e942574
~~~

There are **5,360,223** distinct codes, exactly the number
of distinct D in the measured inventory. Equal D give
equal codes, so there is no unexamined collision between
distinct products. The smallest code is 5,774,886,430,009
and the largest is 3,104,740,272,508 below S. Thus the
error intervals preserve the endpoints of the order.
The smallest positive consecutive gap is 2,269,405 ticks,
and the wrap gap is 8,879,626,702,517. In particular all
the distinct code intervals are disjoint.

Write \(y=2^{\{\log_2 E\}}\) for the mantissa in \([1,2)\).
Since the derivative of \(2^z\) is above .69 on \([0,1]\),
two different D give
\[
  |y_1-y_2| > .69(2269405-22)/S > 2^{-44}.
\]
Identical first t bits require \(|y_1-y_2|<2^{1-t}\).
Thus no two different inputs can share 45 leading bits.
Even a completely free combined step can remove at most
**43** initial squarings per job.

The spacing also limits signed edits to a common exponent.
Suppose the first t bits as integers both differ from some
G by less than \(2^b\), b a nonnegative integer. Including
the fractional tails, their normalized distance is below
\(2^{b+2-t}\). Therefore \(t\le b+45\). This is a size
condition on the edits. An implementation could have an
unusual way to apply a large correction.

### Bound by depth

For a sharper comparison charge one ordinary step per
combined node, regardless of group size. If a group has
k different D with t shared leading bits, it saves at most
\(k-1\) steps at depth t. Every intervening D in mantissa
order has the same t-bit prefix. Thus for the whole selected
list the saving at this depth is at most the number \(G_t\)
of positive consecutive gaps of the full sorted grid with
\[
   \text{gap}\le\left\lfloor
       \frac{100S}{69\cdot2^{t-1}}\right\rfloor+22 .
\]
Intervals for different prefixes are disjoint. This argument
allows unused grid points between the selected ones. The counts
at depths 24, 25, 26, 30, 36, 40 and 44 are 3,237,966,
1,986,421, 1,107,904, 78,113, 1,279, 67 and 5 respectively.
With n initial jobs, sum \(\min(n-1,G_t)\) over t from
2 to 44. Charge every potential saved step at the more
expensive 6.519932732 ms per square. The actual prefix
occurs in the mixed phase, priced at 6.480088699 ms.
These are extrapolated unit prices.

| Density | Initial jobs | Free combined steps, maximum T4-years saved | One lane per node, steps saved at most | One lane per node, maximum T4-years saved |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1,570,382 | .013952 | 39,996,126 | .008264 |
| .99 | 1,586,320 | .014093 | 40,378,638 | .008343 |

At the [matched discovery odds](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
the one-lane bound is less than **.00000730%** saved,
or below 1.000000073×, on either full schedule. Both schedules
include the full screening, setup, checks, retries, proof,
audit and independent replay charges. There is no evidence of an implemented
speed gain or new candidate enrichment. The underlying deep
supply, prime odds, reliability and price transfer still require
their prior assumptions. This calculation covers identical
leading exponent bits on the fixed order schedule. Reordered
chains, other witness choices and sharing work inside arithmetic
kernels require separate tests. Retire the identical-prefix
proposal for this grid.

## Reduced control and reproduction

For \(53\le D\le100,\ 3\nmid D\), use \(L=4,8,16\)
and W the odd radical of D so every small exponent is
integral. The 96 exponents gave 381 shared steps. Direct
prefix grouping obeyed the gap count at every tested depth.
All 517 product-modulus projections matched individual powers,
and flipping the last prefix bit changed every checked residue.
The initial reduced run gave an ambiguous logarithmic floor
at the exact power of two D = 64. The replay handles this
endpoint by integer bit length. Another trial assumed at least
one 45-bit exponent per panel. The L = 4 panel is shorter,
so the checker tests the mantissa separation directly instead.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_shared_head.py
~~~

On one low-priority M4 thread the first physical pass used
.78 CPU / .84 wall seconds, peak RSS 98,140,160 bytes.
The two preliminary reduced checks used .57 / .68 and
.56 / .58 seconds. The integrated replay took 1.23 / 1.30
seconds, peak 123,863,040 bytes, for a combined 3.14 CPU /
3.40 wall seconds. No device allocation or target primality
test. No choices were fitted to labels.
