# Two small circles certify five more levels of every Proth query

At the actual exponent, I determined every two-square point whose
even coordinate is divisible by \(2^{83048199}\), across all
67,108,864 labels. This adds five complete levels to the
[previous high part](proth_diffusion_pascal.md). The 23 additional
points cancel 23 known square cases. The updated high contribution
is odd at 90 of the 191 possible queries.

The earlier range tests would admit 12,755,495,518,279 positions
on just those levels. Reusing one residue test across many positions
reduced the work to five one-dimensional bit sieves, followed by
a join of two small circles. The single-thread replay finished in
10.07 seconds including controls, compilation and checking the archive.
The same finite tests provably leave possibilities on every label
at 83,047,384 other levels. The first complete query remains open.

[Certificates and independent counts](proth_diffusion_pascalaligned.py) ·
[Circle join](proth_diffusion_pascaljoin.cpp) ·
[Shared decoder](proth_diffusion_pascalstrips.md)

## Scope of the coordinate test

Put \(k=166096403,\ J=2^k,\ N=1+2hJ^2,\ h=2+3i\),
\(0\le i<2^{26}\), \(H=201326591,\ R=\lfloor\sqrt{2H}\rfloor=20066\).
Consider either signed coordinate \(W\) of \(W^2+V^2=N\).
The test covers all the following expressions at once.

| \(W=aJ/2^t+c\) | Condition on \(a\) | Bound on \(\lvert c\rvert\) |
|---|---|---:|
| \(t=0\) | Any integer | 32,768 |
| \(1\le t\le4\) | Odd | 4,096 |
| \(5\le t\le6\) | \(1\) or \(-1\bmod 8\) | 256 |

No entry with \(t>0\) occurs. At \(t=0\), up to coordinate
order and signs, the complete point list in these bands is
\[
 \begin{array}{ll}
 (1,2uJ), & h=2u^2,\quad 1\le u\le10033,\quad 3\nmid u,\\
 (1-s^2J,s\sqrt{2J}), & h=s^4/2,\quad 2\le s\le141,\quad
                              2\mid s,\quad 3\nmid s .
 \end{array}
\]
Direct squaring verifies each formula since \(k\) is odd.
There are 6,689 points in the first line and 47 in the second.
Every label in the second line occurs in the first at \(u=s^2/2\).
The [eligible bitmap](proth_diffusion_cm.md) excludes every
label in these two lines. Other coordinates remain possible.

## Making a test depend on a single small integer

Use two sets of auxiliary primes, each including 3.

* For the first, take \(d\mid25308,\ 1\le b\le10000\) and retain
  primes \(q=bd+1\) for which \(2^{25308}=1\bmod q\).
  There are 45. Since \(k+1=6563\cdot25308\), each has \(J=1/2\bmod q\).
* For the second, take \(d\mid k-3,\ 1\le b\le400\) and retain
  primes \(q=bd+1\) for which \(2^{k-3}=1\bmod q\).
  There are 43 and each has \(J=8\bmod q\).

All limits and prime tests are reproduced in the script. In the
first group, writing \(D=2^t\), the integer
\[
 Z=D^2(2h+4)-(a+2Dc)^2
\]
must be a square residue at every prime, since it equals
\((2DV)^2\) there. Also \(Z=1\bmod3\) because \(2h+4=2\bmod3\)
and \(3\nmid D\). A simultaneous test on the possible **values**
of \(Z\) now works for every coordinate and every label giving that
value.

The size condition gives \(|a|\le D\sqrt{2h}\). Indeed if this
fails, \(a^2-2hD^2\ge1\) while
\(a^2\le D^2(\sqrt N+|c|)^2/J^2<2hD^2+1\) in the stated ranges.
Consequently
\[
 D^2(4-4|c|(\sqrt{2h}+|c|))\le Z\le D^2(2H+4).
\]
At \(t=0\) one can replace the square root in the lower bound
by \(R\) using the integer bound on \(a\). For \(t>0\), \(Z=7\bmod8\).
At \(t=5,6\) the specified \(a\)'s give \(Z=15\bmod16\).
The corresponding progressions in rows 2 and 3 of the table
below leave no survivors.

For \(t=0\) put \(A=a+2c,\ B=8a+c\). Row 1 forces
\(2h+4-A^2\) to be an integer square, so \(|A|\le20066\) and
\(|c|\le(|A|+|a|)/2\le20066\). The second group now tests
\[
 Z'=128h+1-B^2=128h+1-(8a+c)^2 .
\]
Again \(Z'=1\bmod3\). Its lower bound is \(1-20066(16R+20066)\).
An odd coordinate is \(\pm1\bmod8\), so \(16\mid Z'\) in
that case. Division by 16 preserves square status at the odd
primes. An even coordinate is divisible by four and gives
\(Z'=1\bmod16\). Rows 4 and 5 certify that \(Z'\) is an integer
square in either case.

| Test | Inclusive range | Progression | Values tested | Before last primes | Actual squares |
|---|---:|---:|---:|---:|---:|
| \(Z,\ t=0\) | −6,925,058,044 to 402,653,186 | 1 mod 3 | 2,442,570,410 | 15,223 | 13,378 |
| \(Z,\ t=1\ldots4\) | −137,438,953,472 to 103,079,215,616 | 7 mod 24 | 10,021,590,379 | 7,925 | 0 |
| \(Z,\ t=5,6\) | −137,438,953,472 to 1,649,267,449,856 | 31 mod 48 | 37,223,050,070 | 29,327 | 0 |
| \(Z'/16\) | −427,809,628 to 1,610,612,728 | 1 mod 3 | 679,474,119 | 30,307 | 26,755 |
| \(Z'\) | −6,844,954,051 to 25,769,803,649 | 1 mod 48 | 679,474,119 | 30,435 | 26,755 |

The 51,046,159,097 entries include overlapping tests across rows.
For each prime at most 30,000 the replay builds a periodic mask
by mapping the square residues back to progression indices. It
checks every bit of one period by the Jacobi symbol. Products of
short periods fit in blocks of 131,072 bits. Remaining primes
act on the surviving values. Every survivor has an integer square
root, and the independent count of actual squares in each range
agrees with the survivor count.

The number of primes matters. The first list at \(b\le6000\)
has 41 primes. The eligible label 67,008,015 has \(h=201024047\).
At \(t=6,\ a=-452999,\ c=1\) it gives the nonsquare
**1,441,464,931,279** passing all 41 tests. The added prime
73,055,761 rejects it.

### An exclusion for repeated blocks

In fact take any integral \(W=P(2^{25308})/2^{t+1}\) with
\(P\) an integer polynomial. If \(|P(1)|\le2^{18}\), the same
test excludes all odd \(P(1)\) for \(1\le t\le4\) and all
\(P(1)=\pm1\bmod8\) for \(t=5,6\). Indeed \(2^{t+1}W\) reduces
to \(P(1)\) at every first-group prime, so the projected integer
is \(4^t(2h+4)-P(1)^2\). It lies inside row 2 or 3. This works
even for large coefficients with cancellation at one.

For example, take \(t=1\), constant coefficient 4 or 16, and
6,562 further coefficients independently in \([0,31]\) with
odd sum. Each choice of constant excludes \(2^{32809}\)
distinct admissibly sized coordinates on every label, including
the appropriate parity and residue modulo eight. The bound follows
from \(31\cdot6562+16<2^{18}\) and
\((2^{25308})^{6563}=2J\). Arbitrary coordinates have much
larger folded sums.

## Joining the two lists

For each label generate the two small circles
\[
 A^2+y^2=6i+8,\qquad x^2+16w^2=384i+257.
\]
Store positive \(A,y\), then restore both signs of \(A\).
In the second circle take \(x=1\bmod8,\ w>0\).
For a fixed \(w\bmod8\) exactly one \(x\bmod64\) works by
the congruence modulo 128. Both norms are two modulo three,
so there are no zero coordinates. For odd \(W\) choose its
sign so \(B=x\), and for even \(W\) choose the sign so \(B=4w>0\).
The latter sign can differ from the sign making \(W>0\).

Join on the label in blocks of 262,144. Retain integer
\(a=(2B-A)/15,\ c=B-8a\) with \(a^2\le2h\).
The resulting 41,470,242 triples are tested at the original
exponent by requiring \(N-(aJ+c)^2\) to be square modulo every
prime from 5 through 313. All **13,425** survivors agree with
the exact formulas above. Both coordinates in the first line
give a triple. Only the odd coordinate in the second line gives
one, since \(s\sqrt{2J}\) lies strictly between 32,768 and
\(J/64-32768\). Hence the count is \(2\cdot6689+47\).

The two tables contain 70,276,292 and 70,276,225 records. An
independent count uses \(\chi_4\), the real character modulo four.
The record counts at a label are
\(\sum_{d\mid 3i+4}\chi_4(d)\) and
\(\frac12\sum_{d\mid384i+257}\chi_4(d)\) by the two-square
theorem and the symmetry conventions. To sum these without
listing the points, count divisors through the square root of the
largest norm and count larger ones by their small cofactors,
summing the character on each progression by period four.
The replay also compared every joined triple before the final
prime tests against a direct loop over \(A,a\) for 256 labels.
Both methods returned the same 185 triples.

## Consequences for the actual addresses

Let \(X>1\) denote the positive odd coordinate and \(d=v_2(Y)\)
for the even coordinate. By the [odd-root bound](proth_diffusion_swap.md),
\(2d<m=2k+1\), and one sign of \(X\) equals
\(1-b2^{2d-1}\) for odd \(b\). For \(d\ge83048199\) the
exponent \(e=2d-1-k\) is even and at least −6. Nonnegative
\(e\) falls into \(t=0\). At \(e=-2,-4,-6\) the normalized
odd square
\[
 (Y/2^d)^2=b+h2^{k-e}-b^2 2^{k+e-1}
\]
forces \(b=1\bmod8\), covered by \(t=-e\) and \(a=-b\).
The \(X=1\) points are already in the first line of the list.

For \(e=2,0,-2,-4,-6\), counting the earlier possible
\((b,h)\) pairs with \(b=1\bmod8,\ b\ne2\bmod3\) and the
magnitude and sign bounds gives 37,406,106,683, 149,624,577,848,
598,498,325,368, 2,393,993,301,907 and 9,575,973,206,473
respectively. The ratio of that total to the five sieve lengths
is 249.88. This compares position counts. The new work also
includes the two-circle join, and the prior computation did
not run all five of these scans.

Here are packed answers in the [original bit order](proth_diffusion_pascal.md).
The high part has 6,642 odd labels. Adding the disjoint
[rational rows](proth_diffusion_pascalrays.md) leaves 2,504
odd labels and 100 odd probes. Unrotated label differences and
the 65 summary words agree on both sets of 191 probes.

| Prefix | High only | With rational rows |
|---:|---:|---:|
| 55 | 22b7470 | 2a38243 |
| 63 | 0ca5073 | 18f436c |
| 15 | 187f3d3 | 10c34ac |
| 19 | 222229f | 27dd3e0 |
| 43 | 122d210 | 15377af |
| 20 | 2880493 | 09ee25f |
| 28 | 01f690f | 0161e7f |
| 22 | 00d61bc | 0000ae3 |

## Limit of repeating these same tests

There remain **83,048,197** levels with some unexamined positions.
For every \(h\), on every level \(3\le d\le83047386\), there
exists a coordinate that passes all the modular square tests.
Indeed the union of the two prime sets and the odd primes through
313 has 132 members and product \(M\) of 1,629 bits. Set
\(t=k+1-2d\ge1632\). At each prime \(q\) some \(x\) gives
\(N-x^2\) square modulo \(q\), since the squares and their
translates reflected around \(N\) each have \((q+1)/2\) elements.
Choose \(b=1\bmod8\) with \(1-b2^{k-t}=x\bmod q\) simultaneously.
The Chinese remainder theorem permits \(0<b<8M<2^t\), so
\(|1-b2^{k-t}|<J\). Its complementary square candidate has
valuation \(2d\) and odd part one modulo eight. The replay
constructed examples at \(t=1632\) for \(h=29,201024047,H\).

Thus the fixed tests alone cannot finish even one of those
levels by rejecting all positions. A method that cancels the
surviving contributions together would have to use additional
structure. The direct estimate remains 165,480 T4 GPU-years
before confirmation.

## Reproduction

The final offline single-thread Apple M4 run took 9.80 user CPU
seconds, 0.14 system seconds and 10.07 elapsed. The Python and
largest child peak resident sizes were 148,946,944 and 113,541,120
bytes respectively. Pilot and cross-check runs were additional.
There was no GPU or cloud compute use.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_pascalaligned.py
~~~
