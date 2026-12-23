# How narrow must a forced odd answer become?

## Protocol · 2026-12-19

Compare the full [powered rows](quadratic_line_radius_strip_singular_grid_single.md)
with an idealized odd answer on a short, proof-ready
list. Keep the same prior test cost for a candidate
with or without the parity observation.

* Under independent private labels conditional on
  public inputs and all other label data, give an
  adaptive decoder the complete finest parity
  transcript, including shared labels. Predict
  negligible change in discovery chance even
  conditional on an arbitrarily prescribed
  transcript. Give an explicit relative bound.
  Test a small overlapping pair of cells on all
  four parity choices with an adaptive decision.
  Then use a different number of private labels
  and unequal probabilities. Include false marks
  and a joint-dependence counterexample.
* Compute exact odd-list enrichment thresholds
  at 10, 100, 1,000, 10,000 and 111,000 times
  the starting probability. Use the original
  provisional prior as a control and the TF25
  and TF21 wheel-density sensitivities at both
  endpoints of the powered center ranges. Count
  the largest whole number of candidates that
  one T4 could test in a year, charging reserve,
  the ideal matrix traffic, one proof and
  independent verification. Give all other
  parity costs for free when bounding the
  tolerable list length. Compare repeated
  independent lists with exact direct reads
  on **the same list**. Include a false-mark
  sensitivity and check boundaries with a second
  formula. No claim of random prime labels in
  a constructed arithmetic row.
* As a separate check of the preceding arithmetic,
  use the published mod-two Hecke structure for
  the square series to bound actual chain lengths
  at inert primes congruent to 17 modulo 24.
  Compare the order obtained by restarting
  after each valuation bit with the additive
  bound and the single-power method. No stock
  construction or full-scale primality tests.

## Adaptive parity information under an independent-label model

The [geometric obstruction](quadratic_line_radius_strip_singular_grid_overlap.md)
is unconditional for deductions from the supplied
bits and parity constraints. The following
probabilistic statement adds a distributional
assumption. It measures how much the parities
themselves can change a ranking when that
assumption holds.

Fix one of the finite center families in that
proof. Conditional on public inputs, allow all
other label data to have an arbitrary joint law
\(H\). For each finest cell, reserve at least
\(2^{2074947}\) private positions. Conditional
on \(H\), the reserved label records are independent
across all such positions. A record may contain
both its mark and whether it is a true prime, as
well as the result of a direct test. Each mark's
conditional probability lies in
\([2^{-64},1-2^{-64}]\). The record's other
entries can depend on its mark. This assumption
is on a reference law before imposing the parity
information. It is not established for the
arithmetic labels.

Allow the algorithm to see the complete finest
parity table or any functions of it. Give it up
to \(2^{2074944}\) adaptive direct reads and
one guess. Even after conditioning the reference
law on **any one prescribed table**, the chance
that the algorithm finds a prime differs by a
relative factor less than \(2^{-1000}\) from
that of the same algorithm fed the prescribed
table as a constant on an unconditioned draw.
Here the latter algorithm can use the table to
choose positions, but the value it was handed
has no information about the draw. A version
with a random table can instead be compared
with independent fair cell parities, taking all
coarser XORs consistently.

Fix the coins, the observed table, a possible
leaf of the decision tree and the true status
of the final guess. Conditional on \(H\) and
these fixed **direct records** at their specified
addresses, every cell has more than \(2^{2074946}\)
independent unread private bits. Adaptive address
choice adds no constraint once the replies
describing the leaf have been fixed. By the
product of sign expectations, the parity bias
in each cell is at most
\[
       (1-2^{-63})^{2^{2074946}}
       \le\exp(-2^{2074883})=\delta .
\]
The shared positions are fixed by \(H\). The
remaining sources for the cells are disjoint,
so the likelihood ratio of that particular
table to its fair probability lies between
\((1-\delta)^C\) and \((1+\delta)^C\), where
\(C\le2^{141074944}\) bounds the number of
cells in either plan. Integrating the other
records and summing the relevant leaves preserves
the bound. The same interval applies to the
normalizing probability of the table. Thus the
conditional success ratio is at most
\[
 \left(\frac{1+\delta}{1-\delta}\right)^C
             \le \exp(4C\delta)<1+2^{-1000}
\]
and at least its reciprocal. Zero-probability
events remain zero. A prime-researcher independently
audited this leaf argument. The estimate also
applies to the success of a fully specified
one-year testing schedule in that model.

Joint conditioning matters. With independent fair
private bits \(u,v\) and another fair bit \(z\),
add two always-marked targets with truths
\(u\oplus v\oplus z\) and its complement.
Either target's truth is independent of the pair
\((u,v)\) in isolation. Yet the parity of all
five marks identifies the correct choice with
certainty. The extra bit \(z\) and target truths
jointly disclose the private XOR. This violates
the required conditional product law. Additional
arithmetic correlations, if proved and made
computable, can change the conclusion.

## Required size of a genuinely short answer

Consider \(n\) identically and independently
distributed labels, each a genuine prime with
probability \(p\), an extra composite mark with
probability \(c\), and unmarked otherwise.
Give a correct odd parity for the entire list,
and let \(z=1-2(p+c)\) with \(0<z<1\).
The chance of a genuine prime at a fixed position
conditional on odd parity is
\[
        p\,R(n),\qquad R(n)=\frac{1+z^{n-1}}{1-z^n}.
\]
Indeed a true prime marks its position and
the other positions must have even parity. A
target enrichment \(r>1\) therefore permits at
most
\[
   1+\left\lfloor\frac{\log((r-1)/(1+rz))}{\log z}
       \right\rfloor
\]
positions whenever even the singleton can reach
the target. The computation checks the two
neighboring integer endpoints directly.

For the powered rows use the sieve sensitivity
\(p=e^\gamma k/H\) at trial bound \(2^k\) and
bit height \(H\), from the random integer density
\(1/(H\log 2)\) divided by the Mertens survival
approximation. This includes conditioning on the
allowed residues at two and three. The engineered
centers have correlated values, and the rates
are illustrative. They do not establish prime
densities in a single center. For \(c=0\) the
largest list sizes are as follows.

| Trial range and height | \(10\times\) | \(100\times\) | \(1000\times\) | \(10000\times\) | \(111000\times\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Provisional \(p=1/2231746\) | 223,923 | 22,318 | 2,231 | 223 | 20 |
| TF25, 332,192,807 | 748,553 | 74,607 | 7,460 | 746 | 67 |
| TF25, 416,078,889 | 937,579 | 93,447 | 9,344 | 934 | 84 |
| TF21, 332,192,807 | 891,134 | 88,818 | 8,881 | 888 | 80 |
| TF21, 352,143,029 | 944,652 | 94,152 | 9,414 | 941 | 84 |

The conditional odds depend on how the attempts
are made. Taking one position from each of \(t\)
independent odd lists gives \(1-(1-pR(n))^t\).
For \(t\le n\) distinct positions of the same
odd list the exact success probability is
\[
       1-\frac{(1-p)^t-(1-p-2c)^t z^{n-t}}{1-z^n}.
\]
Subtract the no-prime event while retaining its
signed parity expectation. The formula is
decreasing in \(n\), since with \(x=z^{n-t}\)
the success expression is increasing in \(x\)
by \(1-p-2c>(1-p)z\). A repeated list need
only be inspected through all its \(n\) positions.

Take the [two powered cost models](quadratic_line_radius_strip_singular_grid_single.md)
with 75 days reserve and 14.348 or .00636
ideal matrix days. Charge \(t-1\) primary
attempts and the final proof plus independent
replay at the respective **upper** bit height.
Each primary uses \((2p'+z')\) squares and
\(4p'+2z'\) linear operations, at
\(p'=H-a-1,\ z'=a-2\). Give all other acquisition
and selection for free, including the availability
of each needed odd list. All primary attempts
are charged even if an early failure would be
cheap. At either endpoint density the largest
\(n\) attaining half under these assumptions is
given below. Each table entry for \(c\) gives
the same-list and independent-list caps in order.

| Plan | Linear cost | Trials | Spare days after trials | \(c=0\) | \(c=p/10\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| TF25 | 0 | 4 | 7.29 | 8, 6 | 7, 5 |
| TF25 | 1 ms | 2 | 68.11 | 4, 3 | 3, 3 |
| TF21 | 0 | 5 | 17.39 | 10, 7 | 9, 7 |
| TF21 | 1 ms | 3 | 55.28 | 6, 4 | 5, 4 |

These are targets for a list-producing method,
with proof-ready labels already in the size band.
The actual odd rows cover more than
\(2^{166096404-s}\) labels even before considering
the labels outside that band. The earlier grid
decoder uses successive smaller subsets, so the
one-list thresholds alone do not price that
decoder. Its coefficient acquisition is still open.

## Independent comparison using the level-three Hecke algebra

The square series \(U\bmod2\) is exactly \(D\)
in [Monsky, Definition 1.1](https://arxiv.org/pdf/1508.07523v2#page=2).
For odd exponents prime to six split into
\(W^1,W^5\) by the exponent modulo six. Put
\(X=T_7,\ Y=T_{13}\) in this paragraph. On
\(W^5\) the height index of \(D^{5+6j}\) is
\(a+b\), where \(j=g(a)+2g(b)\), with \(g\)
replacing each binary digit weight \(2^i\)
by \(4^i\). Both \(X\) and \(Y\) lower this
filtration by at least one by [Definition 2.23,
Lemma 4.8 and Theorem 4.9](https://arxiv.org/pdf/1508.07523v2#page=14).
The triangular bijection \(T_5:W^5\to W^1\)
lifts \(D^{6j+1}\) back into the span with indices
at most \(j\) by Theorem 4.20. Even exponents
are handled by squaring the odd-part calculation.

For every prime \(l=17\bmod24\), Theorem 5.5
gives \(T_l=T_5 u_l(X,Y)\). The constant term
of \(u_l\) is zero. Apply this equation to
\(D^5\), which \(X,Y\) annihilate. The left
side has degree at most five and support
\(17\cdot5=13\bmod24\), hence vanishes, whereas
\(T_5D^5=D\). Also \(T_5^2=\lambda^2\) for
\(\lambda\in(X,Y)\) on both spaces by
[Corollary 4.21 and Theorem 5.5](https://arxiv.org/pdf/1508.07523v2#page=19).
Thus a product of \(n\) such prime operators
for even \(n\) has order at least \(2n\) in
\((X,Y)\), including repeated primes.

For cap \(h=2^{s-4}\), maximize the digit sum
\(a+b\) over \(j\le\lfloor(h-1)/6\rfloor\).
Each base-four digit contributes its bit count
times the corresponding binary place. Consider
the endpoint and each possibility for the first
smaller digit, then set all lower digits to
three. The contribution is nondecreasing in
the digit. A block with twice its length strictly
above the maximum gives one valuation bit.

| Depth | Maximum \(a+b\) | Sufficient even block | Repeating the block \(4d\) times |
| ---: | ---: | ---: | ---: |
| 15 | 31 | 16 | 262,080 |
| 16 | 46 | 24 | 786,336 |
| 17 | 63 | 32 | 2,097,024 |
| 18 | 94 | 48 | 6,291,264 |
| 24 | 766 | 384 | 3,221,223,936 |

This answers the prior question about a uniform
improvement over the support-only chain. The
[additive estimate](quadratic_line_radius_strip_singular_grid_carry.md)
at 24 bits needs 1,770,928 operators. It preserves
the level reached when an extra valuation bit
appears. The [power of five](quadratic_line_radius_strip_singular_grid_single.md)
also avoids purchasing separate primes. The
restarting approach is retired for these rows.

## Controls

The [replay](quadratic_line_radius_strip_singular_grid_information.py)
enumerated 2,187 and 19,683 three-state assignments
of two overlapping cells, including an adaptive
second read and shared position. For every table
it checked both success and failure against the
relative likelihood bound. The largest absolute
relative changes were .293925 and .028034 rounded
up. The joint-dependence control gave 16 hits
against eight with a fair reply. All 56 same-list
formula checks agreed with full enumeration.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_information.py
~~~

One M4 run used .05 CPU and .07 wall seconds,
peak 16,580,608 bytes. The direct comparison
remains 252,934–253,125 T4-years for half odds.
The next useful acquisition must deliver a small
set of positions or additional arithmetic about
the individual labels.
