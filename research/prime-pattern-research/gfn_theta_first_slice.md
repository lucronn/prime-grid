# Interpolating the first reply of an odd-sided rectangle

## Protocol before the new checks · December 21, 2026

Replace the 2,048 by 2,048 first rectangle of the
[compact rule](gfn_theta_compact_mass.md) by an odd
height a and odd width b. Take \(b=2047\) and try
a equal to 2,047 and 1,867. Allow other independently
certified odd sizes that fit the same envelope,
\(1743\le a\le2047,\ 2037\le b\le2047\).
Use 1,743 only if the actual joint capacity permits
it. The first measurement is always requested.
Both input multipliers therefore have identical empty
histories. Test a low binary Newton degree for the
whole scalar, permitting arbitrary cancellations.
Use only the original 32-bit model and the independently
reproduced [stride-24 witness](gfn_theta_slice_power.md#full-check-of-the-stronger-stride).

* Require a changed first reply on at least .017 of
  all first masks within the permitted width if any
  physical ordinary mark exists. Check every weight
  by the normalized Krawtchouk recurrence, including
  the shortened population when one boundary row
  or column is forbidden. Require the worst positive
  bias to be at the penultimate weight, in contrast
  with the even-sized mask's all-ones failure.
* For the detection price credit the exact pair
  guarantee with fair transpose, the separate first
  rectangle guarantee through four marks, and every
  odd support. Use the [third moment bound](gfn_theta_compact_mass.md#charging-the-missing-mass)
  to charge even counts from six upwards. Require
  the .99 net to clear .500087571661 in 23 replies.
  Check actual depth for both proper and implicit
  arms. Bound visits separately from replies, allowing
  a new interleaved schedule only with a certificate.
* Check small boards by exhaustive support changes,
  both kinds of deleted line, direct pair separation
  with and without transpose, and every character at
  small sizes against brute-force subset enumeration.
  Require a missed change with even size and a full
  input where changing one bit does not change a
  fixed first reply. No physical labels, accelerator
  or cloud. Allow one local CPU second.

### Additional interleaving before computation

A parallel construction proposed a different cut
\((1743,2193),(1023,1742),(1743,573),(1023,1024)\)
in width and height order. Check this rule as well,
with nested row prefixes in the two column blocks.
For a common column average the row separation chances
according to which column block contains it. A common
row uses the column split. For the in-width probability
average both orientations for a **single fixed** changed
cell, multiplier and deleted physical line. Also test
an orientation-specific version of the .017 threshold.
Require an independent certificate for the budget
of 7,650,755 visits if claimed.

## Both calculations ask the same first question

Use the [two interleaved policies](gfn_theta_odd_root.md).
Independently permute both axes and choose a fair
transpose before any answers. In the first design
split the columns into 1,743 and 1,023. Use the top
2,193 rows of the wide block, the top 1,742 rows
of the narrow one, then the wide bottom. The remaining
1,023 by 1,024 is implicit. The second design asks
1,847 by 2,069, then 919 by 2,069 and leaves
2,766 by 697 implicit. Its transpose is equivalent
to splitting the columns at 2,069 and the rows of
the first strip at 1,847. The earlier 2,047-wide
controls use the same three-piece rule.

For an n-coordinate axis and an s-subset define
\(C_w=E(-1)^{|S\cap W|}\) at a fixed support of size w.
Use the [slice recurrence](gfn_theta_compact_mass.md#conditional-detection-for-a-fixed-support)
or the signed integer coefficients \(u_w=\binom nw C_w\)
with \(u_{-1}=0,\ u_0=1\),
\[
 (w+1)u_{w+1}=(n-2s)u_w-(n-w+1)u_{w-1}.
\]
The [integer checks](gfn_theta_first_slice.py) through
the full weight give
\[
 \min_{1\le w\le n}(1-C_w)/2=(n-s)/n
\]
for \(n=2766,2765\) and every odd s used on either
first axis in the table below. The minimum occurs
at \(w=n-1\). Checking only weights one through four
at \(n=2766\) gives \(d_s=2s(n-s)/(n(n-1))\),
the chance of separating two indices. In contrast an
even size gives zero at full weight. Selecting all
of a shortened axis can also make a nonzero row pair
invisible. Each actual s is strictly below 2,765.

Suppose any physical ordinary entry is one. Choose a
witness from the [complete stride-24 cover](gfn_theta_slice_power.md#full-check-of-the-stronger-stride)
before choosing the masks. It gives a changed entry
at \(K\ne K_0=2^{44},\ K\equiv K_0\bmod 2^{24}\)
and a boundary line whose absence keeps every
remaining position within the width on both inputs.
The entry is outside that line. For first dimensions
a by b let \(n=2766\). When a column is forbidden,
the unconditional chance of a valid, changed answer
is at least
\[
       \frac{n-a}{n}\frac{n-1-a}{n-1}\frac{n-b}{n}.
\]
The first factor pays for excluding the chosen column.
The other two come from applying the two axis bounds
to the nonzero difference matrix, first taking a
nonzero vector then intersecting the resulting nonzero
parity vector. If the forbidden line is a row, exchange
a and b. The transpose averages the two for the very
same K. The first question has identical empty history
in both computations. Neither total oddness nor a
sparse alternative matrix is required.

| First width by height | Column excluded | Row excluded | With transpose |
| --- | ---: | ---: | ---: |
| 2,047 by 2,047 | .01754618636 | .01754618636 | .01754618636 |
| 2,047 by 1,867 | .02193883385 | .02743882005 | .02468882695 |
| 1,743 by 2,193 | .02831924457 | .01584990988 | .02208457723 |
| 2,069 by 1,847 | .02107453699 | .02779658758 | .02443556228 |

The orientation-specific bound for the 2,193 side
falls short of .017. All transposed guarantees clear
it. Thus for the main interleaved geometry at least
**2.20845% of mandatory first questions** must have
Newton degree at least \(2^{24}\) in K, \(2^{23}\)
in K/2 or \(2^{100663296}\) in the raw \(K^L\) index
on their in-width domains, assuming any physical
positive. This applies to a proposed representation
across multipliers, with no claim about a calculation
specific to one multiplier.

## Detection and cost

For a vertical partition at width a with top heights
b and c, use \(c=0\) for an undivided right strip.
A pair on a common row separates with probability
\(d_a\). In a common column this is
\([a d_b+(n-a)d_c]/n\). For different rows and
different columns the separation probability is
\[
 d_a+\frac{a(a-1)d_b+(n-a)(n-a-1)d_c}{n(n-1)} .
\]
Take the minimum of this and the transpose average
of the first two cases, denoted by r. A separated
pair guarantees a successful descent. On exactly
four marks, the first rectangle alone has detection
probability at least \(f=d_a d_b\). The successive
row and column supports have weight at most four.
Every odd support succeeds. Give zero credit to
even counts of six or more. With the [same conditional
32-bit gate, square and execution law](gfn_theta_balanced.md#conditional-price-and-checks)
the net is bounded below by
\[
 P+r(G-P)-(r-f)H_3/24-fH_3/120-B.
\]
Here \(H_3\) bounds the third factorial moment.
The two subtractions charge counts of at least
four and at least six respectively.

| First dimensions | r | f | Nominal floor | .99 floor |
| --- | ---: | ---: | ---: | ---: |
| 2,047 by 2,047 | .33485987249 | .14813539320 | .506209571934 | .504197269400 |
| 2,047 by 1,867 | .35485539460 | .16893362885 | .510596079353 | .508534039821 |
| 1,743 by 2,193 | .42294367213 | .15322571019 | .520545730805 | .518314328028 |
| 2,069 by 1,847 | .35457193343 | .16739444588 | .510462176852 | .508400842403 |

These prices count separation on the outer cuts only.
For both controls the compact depth test allows 23
calls and at most \(2^{23}-1\) visits. For the
1,743 by 2,193 design, halve width once then height
seven times on its first piece, and width once then
height six times on its third. Resolve the resulting
blocks with the compact solver. Ordinary binary cuts
suffice for the other two pieces. A separate walk
gives worst visits by branch of 7,644,807, 7,386,530,
7,601,952 and 7,650,755 respectively, with 23 calls
maximum. The [explicit tree](gfn_theta_odd_root.md)
also attains 7,650,755 and extends it to the second
design. Under entirely linear marginal pricing this
permits 3.408126 seconds per visit on the slower
schedule after the proof, retries, replay and fixed
charges. The generic reply-capacity limit would permit
only 3.108351 seconds per visit. No real throughput
was measured. Credit 0% saved and 1.0000× against the
[124,636.58 T4-year matched model](gfn_rectangle.md#matched-cost-results).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B -u gfn_theta_first_slice.py
~~~

The 139,260 support cases include both boundary choices
and adverse all-row selection. All 1,890 small pair
placements agreed after correcting a test that compared
a lower bound with an exact probability. A second run
caught a transposed width in the geometry checker.
With both corrections the full script passed. Three
M4 runs used .67 CPU and .71 elapsed seconds, peak
23,281,664 bytes. No new labels, GPU or cloud.

## Independent full-path comparison

Counting pairs separated on later pieces and checking
the stronger slice floor through weight 2,764 gives
[additional conditional credit](gfn_theta_odd_root.md#full-path-detection).
The 1,743 by 2,193 first rectangle then achieves
.525449565271 nominal and .523176098218 at .99 density.
The 1,847 by 2,069 design gives .524835278534 and
.522587322335. The first-reply interpolation restriction
holds for these same policies, including the additional
credit. Fixed-multiplier evaluation remains unresolved.
