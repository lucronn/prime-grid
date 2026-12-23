# Which rows determine a deep signed cell?

## Protocol · 2026-12-19

Grant every coefficient of the unsigned scalar in the
[short shift](quadratic_line_radius_strip_singular_grid_transient.md)
and use the sharper [signed error](quadratic_line_radius_strip_singular_grid_critical_check.md).
Given all raw rows through \(J\), predict that the remaining
dimension at \(k>J\), dyadic width \(Q\), one physical sign,
is \(\max(0,Q-k-2j+1)\), where \(j\ge2\) is the latest
supplied height congruent to \(k\) modulo four. This is the
model of all scalar comparisons at displacements divisible
by four, including those through later heights. Require an
explicit ambiguity for every individual coordinate when
the dimension is positive. Check by binary elimination
at widths 16, 32, then fresh 64, keeping all forward
equations in a finite interval. Include a deliberately
optimistic one-bit extension of the guaranteed precision.

At the [sparse addresses](quadratic_line_radius_strip_singular_grid_sparseproof.md)
with \(d=k-1024\), ask if the sparse subset parity follows
from *all* signed, three-color parities through depth
\(k-1\) and the common sieve through \(2^{45}\). Predict
two opposite assignments via the partner \(9\cdot2^{k-2}-w\).
For the uncolored sign try \(3\cdot2^k-w\) and the
stronger depth \(k+1\), keeping the coarse color parities.
Prove simultaneous survival by splitting the trial primes
at 4096 and using orders 11 and 17 for the lower
inclusion-exclusion polynomials. Require at least
\(2^{990}\) pairs per tag from the upper half of the
1024-bit interval. Check the pairing algebra on all
odd nine-bit prefixes in that half at \(k=37,\ldots,39\)
and fresh \(40,\ldots,42\), before and after trial
screening through 31. No fitted model or large powers.
Limit tests to one local CPU second at low priority.

After the two separate paired bounds passed, require
one switch preserving both sets of masks simultaneously.
Use the four signed representatives
\(w+t\cdot3\cdot2^{k-2}\), \(t=0,-4,3,-1\).
Test the residues on the same toy prefixes, including
the exceptional prime seven. Predict more than
\(2^{980}\) switches per tag with all four labels
screened through \(2^{25}\), using lower orders
19, 13, 17 at the cuts \(2^8,2^{16},2^{25}\).
Keep the two-label TF45 results separate.

## Exact information in the short law

Let \(U_t\) be the uncolored raw parity word at \(n=2t+1\)
for one physical sign, with coordinates \(Y^i\) where
\(9^i=w^2\) in the dyadic units. Write \(Y=1+z\).
The [signed leading order](quadratic_line_radius_strip_singular_grid_fiber.md)
allows \(V_t=z^{1-t}U_t\). At any \(t\ge2\) and displacement
\(s>0\) divisible by four, the [complementary error
estimate](quadratic_line_radius_strip_singular_grid_critical_check.md)
gives, before approximating the ordinary scalar,
\[
               V_{t+s}=\eta^{s/2}V_t\bmod z^{2t}.             \tag{1}
\]
Indeed the projected part agrees exactly, the earlier signed
error starts at \(3t-1\), and the shift restores a factor
\(z^s\). The dual derivative vanishes because \(s/2\) is even.
Grant all coefficients of the unit \(\eta\), every comparison
(1), arbitrary combinations of these equations, and every
full input row through \(J\). For \(k>J\), let \(j\ge2\)
be the largest supplied index congruent to \(k\) modulo four.
For a dyadic width \(Q\), the **exact remaining dimension**
of the word at \(k\) in this linear system is
\[
                         \max(0,Q-k-2j+1).                    \tag{2}
\]

For sufficiency, (1) computes the first \(2j\) coefficients
of \(V_k\) directly. For necessity, choose any
\(H\in z^{2j}\mathbb F_2[[z]]\). On every \(t>j\)
in this residue class add \(\eta^{(t-k)/2}H\) to \(V_t\).
Negative powers exist since \(\eta\) is a unit. At pairs
crossing \(j\) the earlier precision is at most \(2j\).
At pairs entirely above \(j\) the perturbations agree
exactly. This preserves the entire infinite family of
comparisons and realizes every missing coefficient in (2).
The comparison concerns only the information within (1).
The full transfer operators could supply further constraints.

Whenever (2) is positive, take \(H=z^{Q-k}\). Then
\(\Delta U_k=z^{Q-1}=\sum_{i=0}^{Q-1}Y^i\).
This flips every single target cell at once while preserving
all parent words of that height. It even preserves the
unsigned row if the same change is made for both signs.
More generally, a fixed coordinate can be extracted as
\[
        [Y^i]U_k=[z^{Q-1}]Y^{Q-1-i}U_k
                =[z^{Q-k}]Y^{Q-1-i}V_k.
\]
The first equality follows by cyclic rotation and from the
unit top diagonal of the binomial change of basis. Thus the
highest necessary lag \(Q-k\) enters *every* cell. Choosing
the zero index for the proof residue gives the same threshold.

When \(Q\ge k\) a direct source must satisfy
\(2j>Q-k\) in this congruence class. Its needed raw
precision is \(j+Q-k\), and the scalar computation may
need \(Q-k+1\) coefficients. At \(k=2^{29}-54\), the
[critical row](quadratic_line_radius_strip_singular_grid_critical.md)
at width \(2^{29}\) has lag only 54. At the next width
\(Q=2^{30}\), the lag is 536,870,966. The earliest
sufficient \(j\) is **268,435,486** and its raw precision
is 805,306,452, still requiring a dyadic table of width
\(2^{30}\) if evaluated by full cyclic words. All rows
through 256 leave at least 536 million free coefficients
in this model. Iterating the same equations cannot improve
the bound. No inference about the complexity of a different
algorithm follows from this rank.

For \(Q\ge3k\), even knowing every other height and the
exact projected contribution leaves freedom within the
signed error estimate at \(k\). A change of \(U_k\)
divisible by \(z^{3k-1}\) alone preserves every comparison,
including ones where \(k\) is the earlier index. This
applies far below the width \(2^{k-1027}\) corresponding
to the 1024-bit sparse proof family. The following
construction realizes the ambiguity using available
whole-label positions rather than unrestricted formal words.

## Simultaneous ambiguity on the sparse proof subset

Fix \(k\ge166096405,\ d=k-1024\) and a signed tag
\(x\in\{1,5,13,17,25,29\}\). Use the upper half
\(2^{1023}<b<2^{1024}\) of the odd prefixes and set
\[
  w=1+b2^{d-1},\qquad w\equiv x\bmod36,\qquad
  L_t=2^{2k+3}-x_t^2,\qquad x_t=w+3t2^{k-2}.
\]
The tag selects one \(b\bmod18\). Every \(x_t\) is one
modulo four, so its signed tag is \(x_t\bmod36\) even
when the positive position is \(|x_t|\). Its physical
sign is fixed by \(x_t\bmod3\). Each position denotes
the whole ordinary bit \(\tau(L_t)/2\bmod2\), including
all representations and any square cofactor.

Consider flipping the unknown bits on exactly
\[
                            t=0,-4,3,-1 .                    \tag{3}
\]
As \(2^{k-2}<w<2^{k-1}\), the positive positions at
\(0,-1\) lie between \(2^{k-2}\) and \(2^{k-1}\), with
residues one and three modulo four. The other two lie
between \((5/2)2^k\) and \((11/4)2^k\), again with
opposite residues. These four ranges with their residues
also prove disjointness for distinct prefixes. Every label
exceeds \((7/16)2^{2k}>2^{332192807}\). All four squares
are one modulo \(2^d\) and \(d>(2k+1)/3+1\), so the
[proper-lift exclusion](quadratic_line_radius_strip_singular_grid_order.md)
applies to all four. Only \(t=0\) belongs to the specified
positive sparse family \(1+b2^{d-1}\), \(0<b<2^{1024}\)
odd. In particular the minus sign at the other short
position matters.

For different indices \(t,u\) one has exactly
\[
                 v_2(x_t^2-x_u^2)=k-1+v_2(t-u)
\]
since \(x_t+x_u=2\bmod4\). Pairing \(0,-4\) and
\(3,-1\) preserves **every signed square cell through
depth \(k+1\)**. Pairing \(0,3\) and \(-4,-1\) instead
preserves **every signed color cell through \(k-1\)**
since each difference of indices is three. The same
four-bit change therefore preserves both sets of masks
simultaneously, and flips the sparse parity in tag \(x\).
It also preserves all shallower trial-screened masks if
the four labels survive the common trial screen.
Within each color the change has order at least
\(2^{k-4}\) in \(z\), since the width at depth \(k-1\)
is \(2^{k-4}\). This is beyond \(3k-1\), so the change
can be confined to this one height in (1), the cubic
comparisons of the [transient law](quadratic_line_radius_strip_singular_grid_transient.md)
and the projected equations from which they were obtained.

The endpoint precision is sharp for these raw masks.
At depth \(k+2\) equal signed cells force the signed
representatives to differ by a multiple of \(3\cdot2^{k+1}\).
This exceeds \(2\sqrt8\,2^k\), so every such cell is a
singleton or empty. At depth \(k\) equal signed color
cells force a multiple of \(9\cdot2^{k-1}\), already
too large when one member lies in the sparse family.
Access to those extra masks would give individual bits.

### Simultaneous trial sieve through \(2^{25}\)

Use the same bounds for all six tags. There are at least
\(J_0=\lfloor 2^{1023}/18\rfloor\) consecutive progression
indices. At a prime \(p\ge5\), the progression is invertible
modulo \(p\). A root is possible only at \(p=\pm1\bmod8\)
since the center is \(8\cdot 4^k\). At most eight classes
are forbidden by (3). At seven there are exactly six,
by substituting \(x_t/2^k=w/2^k+3t/4\) in \(X^2=8\).
No label is divisible by two or three.

Use three ranges split at \(2^8,2^{16},2^{25}\). Denote
by \(S_i\) the sum of the forbidden fractions and by
\(P_i\) the product of the allowed fractions in range \(i\).
The [replay](quadratic_line_radius_strip_singular_grid_depthroute.py)
uses integer rounding outwards at scale \(10^{10}\)
through \(2^{16}\). It obtains

| Range | Upper bound on \(S_i\) | Lower bound on \(P_i\) | Odd truncation \(m_i\) |
| --- | ---: | ---: | ---: |
| Through \(2^8\) | 3.4259998016 | .0075772933 | 19 |
| To \(2^{16}\) | 2.7116207166 | .0657949130 | 13 |
| To \(2^{25}\) | 3.8 | .0200000000 | 17 |

Write \(V(y)=\prod_{p\le y}(1-1/p)\).
The [Rosser–Schoenfeld product bound, Theorem 8](https://doi.org/10.1215/ijm/1255631807)
gives \(V(2^{25})>.032\), and the upper rounded product
gives \(V(2^{16})<.051\). Thus \(S_3<8\log(51/32)<3.8\).
Use \(1-8/p\ge(1-1/p)^8(1-29/p^2)\) for \(p>2^{16}\),
by the second-order binomial upper bound on \((1-1/p)^8\).
It gives \(P_3\ge(32/51)^8(1-29/65535)>.02\), even
allowing eight roots at every prime in this range.

Let \(B_i\) be the exact avoidance indicator, and \(A_i,L_i\)
the even and odd inclusion-exclusion polynomials of orders
\(m_i-1,m_i\). Since \(0\le B_i\le A_i\) and \(L_i\le B_i\),
a pointwise lower polynomial is
\[
           \prod_i A_i-\sum_i(A_i-L_i)\prod_{j\ne i}A_j .
\]
Indeed telescope \(\prod A_i-\prod B_i\). On replacing
each class by its CRT density, different ranges factor.
The mean of \(A_i-L_i\) is at most \(S_i^{m_i}/m_i!\).
The resulting lower density is at least
\[
 \prod_i P_i\left(1-\sum_i\frac{S_i^{m_i}}{m_i!\,P_i}\right)
                  >9.9502\cdot10^{-6}.
\]
Each class count differs from its density times \(J_0\)
by at most one. Over the four products the number of
terms is bounded by
\(4\prod_i\sum_{r=0}^{m_i}2^{(a_i+3)r}<2^{938}\)
with \(a_i=8,16,25\). Thus **more than \(2^{1002}\)**
disjoint switches per tag have all four labels surviving
trial division through \(2^{25}\). Even supplying arbitrary
individual bit readings on fewer than that many positions
leaves one entire switch unobserved. This statement is
about binary assignments consistent with the indicated
masks. The actual divisor function obeys other arithmetic
identities that could determine its value.

### Separate masks after the deeper sieve

When only the signed color masks through \(k-1\) are
supplied, pair \(w\) with \(9\cdot2^{k-2}-w\).
The other positive position lies between \((7/4)2^k\)
and \(2\cdot2^k\), and its signed representative
has the same tag. For just the uncolored signs through
\(k+1\), pair \(w\) with \(3\cdot2^k-w\). To keep
the coarse color equations too, use one such pair per
color of a fixed sign. Subtracting \(3\cdot2^k\) from
the signed representative cycles the three colors, and
all six squares agree modulo \(2^{d+1}\), since the prefix
is odd. This flips three sparse bits in the sign, one in
each color. Both separate constructions admit trial division
through \(2^{45}\).

For either pair allow four forbidden residues at every
split prime. Now use two ranges, split at 4096 and
\(2^{45}\). Direct rational sums and products on the 274
small split primes give \(S_1<2.8,\ P_1>.04\).
The [sparse supply bound](quadratic_line_radius_strip_singular_grid_sparseproof.md)
gives \(V(2^{45})>.0175\) and the finite product
\(V(4095)<.068\). Consequently
\[
 S_2<4\log(.068/.0175)<5.44,\qquad
 P_2\ge(.0175/.068)^4(1-7/4095)>.004
\]
using \(1-4/p\ge(1-1/p)^4(1-7/p^2)\) in this range.
At \(m_1=11,m_2=17\) write the same lower polynomial as
\(L_1L_2-(A_1-L_1)(A_2-L_2)\). The density mean of
\(L_i\) is at least \(P_i-S_i^{m_i+1}/(m_i+1)!>0\)
by the next even truncation. Thus a lower density is
\[
 \prod_{i=1}^2 \left(P_i-\frac{S_i^{m_i+1}}{(m_i+1)!}\right)
                 -\prod_{i=1}^2\frac{S_i^{m_i}}{m_i!}
                         >3.1917\cdot10^{-5}.
\]
For rounding use the three-term expansion
\(L_1 A_2+A_1 L_2-A_1 A_2\). It costs at most
\(3(\sum_{r=0}^{11}2^{14r})(\sum_{r=0}^{17}2^{47r})<2^{957}\).
The resulting count exceeds \(2^{1003}\) disjoint pairs
per tag in each of the two separate constructions.

## Checks, interpretation and cost

The binary elimination test uses the illustrative unit
\(1+z^2+z^4+z^7\). Equation (2) holds for every unit.
For \(Q/2\le k<Q\) take \(j=4+(k\bmod4)\) and
\(8+(k\bmod4)\) when \(j<k\). Use every pair of
heights in that progression from \(j\) through \(k+8\),
retaining lags through \(Q-k\). Compare the rank gain
of the target block with (2). In each positive case,
also test each individual cell by inserting its inverse
Pascal row. All 12, 32 and 64 cases agreed at widths
16, 32 and 64. Extending the guaranteed precision by
one would have predicted the wrong dimension on 1, 7
and 36 cases respectively.

The geometric test checks all 255 eligible nine-bit
prefixes on each three-height block. At \(k=37,38,39\),
63 and 64 pairs and seven four-label groups survived
the common screen through 31. At \(k=40,41,42\), the
corresponding numbers were 62, 60 and five. It checks
the exact depths and tags before the sieve on every
position. These are exhaustive finite checks. The
rank argument, mask switches and lower bounds are
deterministic. The small implementation is a single
replay, without an independent second sieve count.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_depthroute.py
~~~

Two runs used .19 M4 CPU seconds, .21 summed wall
seconds and 16,711,680 bytes peak RSS. The final run
used .10 CPU and .11 wall. No target powers, GPU,
cloud or training. These calculations supply neither
prime labels nor an enrichment factor. The [TF45 direct
projection](quadratic_line_radius_strip_singular_grid_sparseproof.md)
remains 202,320–232,562 T4-years for half odds at the
minimum proof height under its density, screening and
timing assumptions. An additional rule for the actual
mark must distinguish the members of (3) to extract
the sparse parity from the granted data.
