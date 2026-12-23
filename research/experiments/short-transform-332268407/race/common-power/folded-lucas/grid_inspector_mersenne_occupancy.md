# How narrow must a prime-grid pattern be?

In the 2,328,329-candidate cohort, even a perfect choice of a
period-2,310 residue class gives at most **0.329%** modeled success
in 14 tests under the deliberately favorable model below. A perfect
choice of a column gives at most **20.065%**. Any nonnegative
combination of the tested periodic masks through period 65,536 is
bounded by **26.041%**. These ceilings assume that the whole cohort's
chance of a discovery can be concentrated in whichever group helps
most. No such concentration was observed.

[Offline replay](grid_inspector_mersenne_occupancy.py) · [Grid coordinates](grid_census_diagonal.md) · [Historical prediction experiment](grid_inspector_mersenne_ranking.md)

## A necessary size bound

Use the [December 20 candidates](grid_inspector.md) below 450 million
and the [baseline probabilities](grid_inspector_mersenne_budget.md).
Write \(h_i=-\log(1-u_i)\), \(H=\sum h_i=0.779988920629\), and
\(h(B)=\sum_{i\in B} h_i\). This gives a 54.1589% chance that
the cohort contains a hit under independence.

Suppose a pattern changes the hazard of each member of a group B
by the same multiplier. Allow overlapping groups and nonnegative
sums of such indicators, with the total hazard preserved. The new
hazard of any fixed set T can be written
\[
 h'(T)=H\sum_B \alpha_B\,\frac{h(T\cap B)}{h(B)},\qquad
 \alpha_B\ge0,\qquad \sum_B\alpha_B=1 .
\]
Indeed, normalize each raw indicator weight multiplied by its group's
baseline hazard. Discard empty or zero-weight groups. For k tests,
the selected fraction cannot exceed the largest share of a group's
hazard carried by its k highest-hazard members. This holds even if
the pattern designer can choose every weight after viewing the
entire candidate list. With independent outcomes and binary tests,
the path on which all tests fail determines the k members that matter
for the first success.

To reach 50% requires share \(t=\log(2)/H=0.888662854341\).
Across the cohort the largest baseline hazard is less than 1.552
times the smallest. For any group containing \(m>k\) distinct
exponents, the top k share therefore cannot exceed
\[
 \frac{1.552 k}{1.552 k+m-k}.
\]
At \(k=14,m=17\) this is 0.878681 or less. At \(k=9,m=11\)
it is below 0.874750. At least one positive-weight group must
therefore have **at most 16 survivors for 14 tests**, or **at most
10 for nine tests**. The nine-test plan allows an independent repeat
and [scoring overhead](grid_inspector_mersenne_validation.md).
Group size is a necessary condition. An intersection of two mask
families creates a new group that may be small enough to pass it.

A separate bound allows arbitrary dependence between hit events.
Apply the same mixture rule to marginal probabilities \(u_i\),
preserving the expected count 0.779988788948. Their maximum to
minimum ratio is also below 1.552. By the union bound, at least
0.64103485 of this expectation must lie in the chosen set.
At \(k=14,m=27\) the share is at most 0.625663. At \(k=9,m=17\)
it is below 0.635834. The corresponding necessary group sizes are
at most 26 and 16. A test that yields additional information about
other candidates requires a separate analysis.

## Exhaustive counts on the observed grid

The replay sorts the cohort once by baseline hazard, groups it
stably, and takes each group's first 9 and 14 members. It checks
the extremal 14-member fraction again by direct summation. The last
column counts groups whose share in 14 tests reaches t. All figures
in this table use the independent, preserved-hazard model.

| Grouping | Smallest populated group | Best share in 14 tests | Upper bound on chance, rounded | Groups reaching t |
|---|---:|---:|---:|---:|
| Residue modulo 24 | 266,242 | 0.00699% | 0.00545% | 0 |
| Residue modulo 2,310 | 4,169 | 0.42246% | 0.32897% | 0 |
| Residue modulo 30,030 | 306 | 5.34721% | 4.08499% | 0 |
| Residue modulo 32,766 | 158 | 10.18474% | 7.63664% | 0 |
| Residue modulo 32,767 | 54 | 28.71230% | 20.06471% | 0 |
| Residue modulo 32,768 | 101 | 15.77704% | 11.57887% | 0 |
| Residue modulo 60,060 | 127 | 12.80830% | 9.50751% | 0 |
| Residue modulo 65,535 | 43 | 36.59842% | 24.83343% | 0 |
| Residue modulo 65,536 | 40 | 38.67326% | 26.04010% | 0 |
| Residue modulo 131,072 | 14 | 100% | 54.15889% | 6 |
| Both mirrored columns together | 60 | 26.45962% | 18.64778% | 0 |
| Row | 15 | 93.35826% | 51.72151% | 1 |
| Mirrored falling diagonal | 1 | 100% | 54.15889% | 189 |
| Mirrored rising diagonal | 1 | 100% | 54.15889% | 118 |

Write \(p-1=32767r+x\) with \(-16383\le x\le16383\).
On a single half the column is equivalent to a residue modulo
32,767. The paired grid uses \(|x|, r, |x-r|, |x+r|\).
A signed diagonal clipped to the square can be much shorter than
an entire residue class modulo 32,766 or 32,768. The sole row
that clears the threshold is the partial first row at offset
10,139. The six groups clearing it modulo 131,072 contain only
91 candidates in total. None clears it in nine tests.
A small bin can identify a tiny set without providing any evidence
that its members have higher primality probabilities. The earlier
[shift experiment](grid_census_diagonal.md) used neighboring primes,
a different feature from membership in a residue class.

## Fifteen-bit windows and refinements

For windows of 15 consecutive exponent bits starting at positions
0 through 10, the best share is 0.43053221 at offset 10, giving
28.52414% success. Including offset 11 increases the best share to
0.87500029 and the chance to 49.46432%. The width of the observed
exponent interval matters. Offsets 12 and 13 permit 12 and one
group respectively with sufficient share. Offset 14 permits none.

If a further positive score inside each group varies by at most a
factor R, a best share s can increase to at most \(Rs/(1-s+Rs)\).
Thus reaching t requires \(R\ge t(1-s)/((1-t)s)\), at least 10.55
for the windows at offsets 0 through 10. This is a requirement on
the extra within-group weighting. A filter assigning zeros creates
a smaller support and must be evaluated on that support.
