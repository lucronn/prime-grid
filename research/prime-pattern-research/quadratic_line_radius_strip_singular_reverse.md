# Reverse support at the one-pole terminal

## Protocol · 2026-12-19

For the [new pure centers](quadratic_line_radius_strip_singular_port.md)
count the distinct predecessors with nonzero coefficient
after one, two and, if cheap, three reverse ternary
steps. Count cancellations in the entire production
cone, including variations of the center over the
prescribed open interval. Predict substantial branching
at the second step even with the single terminal pole.
Check whether a list of at most one million terms still
suffices there. Use a parity automaton on the Lucas
digits and compare against independent series expansion
through degree 1023. Check all short prefixes by direct
evaluation and the two extreme production cutoffs by
exact integer counting. Reject on any disagreement.
Use less than two CPU seconds and no target powers.

After the depth-three count took .18 CPU seconds,
extend the same exact count to fresh depth four.
Also compare the pre-cancellation path totals with
direct addition of the integer Lucas transitions
through degree 1023. Predict more than one hundred
billion surviving terms at the lower endpoint.

## Exact counts

Let \(m=3^h\), \(n=2^{18}\), \(B=3^{209590315}\),
\(X_0=3^{209590328}\) and \(A=B(2n-1)^2+U\) with
\(X_0/2<U<X_0\). Let \(b=M+1\equiv1\bmod 2^{48}\)
be the selected terminal pole of the
[polar transfer](quadratic_line_radius_strip_singular_section.md).
After \(h\) reverse steps the predecessors in the required
cone have orders \(mb+8j\), with
\[
 0\le j\le J_h=\left\lfloor\frac{m(A-B-5)}{8B}\right\rfloor .
\]
Here are the exact extrema as the center varies over
the specified CRT progression. The two count columns
include \(j=0\).

| Depth | \(J_h\) | Positions after cancellation | Paths before cancellation |
| ---: | ---: | ---: | ---: |
| 1 | 103,079,120,823 | 20 | 20 |
| 1 | 103,079,419,759 | 20 | 20 |
| 2 | 309,237,362,470 | 18,646,985 | 65,632,911 |
| 2 | 309,238,259,277 | 18,654,200 | 65,640,126 |
| 3 | 927,712,087,412 | 14,268,080,772 | 293,062,969,932,872 |
| 3 | 927,714,777,832 | 14,268,315,684 | 293,063,285,282,046 |
| 4 | 2,783,136,262,236 | 584,886,310,443 | 4,833,477,107,258,506,054,897 |
| 4 | 2,783,144,333,496 | 584,889,070,838 | 4,833,478,858,045,711,687,486 |

Indeed \(X_0/B=3^{13}\), so the lower and upper
floors are
\[
  m\,n(n-1)/2+\lfloor m3^{13}/d\rfloor,\qquad d=16,8.
\]
The endpoint fractions are at least \(1/16\) away
from an integer. For \(h\le4\), shifting each endpoint
inward by at most one CRT step and subtracting five
changes the quantity inside the floor by less than
\(1/16\). For example the step
\(2^{48}3^{69863447}P_{19}\) is smaller than
\(2^{121000000}\) even using
\(P_{19}<(2^{19})^{2^{19}}\), while \(B>2^{332000000}\).
Both extrema are attained. Support is monotone in
the cutoff because every \(j\) has a fixed coefficient
throughout the allowed range.

### Reduction to a binary counting problem

In the series coordinate \(X\), put \(x=X^8\) and
\(Y_h(x)=\phi_{3^h}(X)/X^m\). The coefficient at
predecessor \(mb+8j\) is \([x^j]Y_h(x)^b\).
Since \(J_h<2^{48}\) and \(Y_h(0)=1\), Frobenius
reduces this to \([x^j]Y_h(x)\). Even the integer
number of contributing paths is preserved on replacing
the initial \(b\) by 1. In each step \(a=3b+8u\)
the Lucas condition is \(u\mathbin{\&}(b+3u)=0\).
All the nonnegative \(u\)'s are bounded by the final
\(j\), their sum with positive powers-of-three weights.
The lower 48 bits of every intermediate order are
therefore sufficient for each mask. The final bound
also implies every earlier cone bound by monotonicity
of the recurrence for the accumulated \(j\).

Write \(v=b+3u\). Then
\[
        (a,b)=(3v-u,v-3u),\qquad u\mathbin{\&}v=0 .
\]
Consequently each bit of an edge contributes the
signed digit pair \((0,0),(3,1)\) or \((-1,-3)\),
times the binary place. At depth \(h\), choose all
\(h\) digit pairs \((p_i,q_i)\) independently.
The joint vector of bottom endpoint, interior
discrepancies and top endpoint has digit
\[
             d=(q_1,q_2-p_1,\ldots,q_h-p_{h-1},p_h).
\]
The target vector is \((1,0,\ldots,0,a)\).
Start the carry at \(c=(1,0,\ldots,0)\). On reading
the next low bit \(z\) of the top endpoint move to
\((c+z e_{\rm last}-d)/2\) whenever integral.
A zero final carry enforces every link. All intermediate
orders are positive by induction from the bottom.
The variables \(u,v\) on any valid path are smaller
than the associated upper endpoint, so no additional
digit positions are needed after the top bits run out.

For a fixed top prefix, keep a bitset of carries
with odd multiplicity and XOR their successors.
For the number of endpoints up to a bound \(T\),
sum the counts at both child bitsets with remaining
bounds \(\lfloor(T-z)/2\rfloor\). At \(T=0\)
read the zero-carry bit. Cache by bitset and bound.
For uncancelled paths, sum ordinary integer counts
over successors from a single carry. Run both counts
at \(T=m+8J_h\). Every admitted top endpoint is
automatically \(m\bmod8\).

## Cost and controls

Run `/usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_reverse.py`.
The [counter](quadratic_line_radius_strip_singular_reverse.py)
agreed with the separate normalized series expansion
at all 32,860 small top endpoints across depths one
through four and on all 4,096 cumulative prefixes
through degree 1023. The toy support sizes were
6, 116, 404 and 481. Direct integer Lucas addition
gave the same pre-cancellation counts of 6, 342,
6,178 and 96,185. The fresh fourth level exceeded
the predicted threshold. The two-step list exceeds
one million terms at every production center.

Across the toy checks and both production bounds,
the cache used 12, 30, 124 and 4,152 distinct
parity bitset transitions at the four depths.
The final M4 run took .56 CPU seconds, .59 wall
seconds and 47,316,992 bytes peak RSS. All three
runs together took 1.32 CPU seconds, 1.40 wall
seconds and 48,922,624 bytes peak per process.
No fitted predictor, GPU, cloud or primality testing.

At the lower cutoff depth three uses 66.44 GiB
for a packed list of 40-bit indices. By depth four
over 21% of all positions survive, and a dense bit
per position takes about 324 GiB. The compact count
shows why these storage figures apply specifically
to explicit output. Computing the scalar row answer
would require contracting these coefficients with
the forward block. The experiment prices only
counting. The production count has an exact finite
recurrence with separate small controls and no
independent full-scale replay. The next test is to
contract against the forward coefficients without
materializing either support.

