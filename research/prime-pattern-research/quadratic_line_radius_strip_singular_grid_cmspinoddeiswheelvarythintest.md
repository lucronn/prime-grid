# How small can the wheel be for pure dilations?

## Protocol · 2026-12-19

For the [pure groups](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarypure.md) try smaller
wheels \(B=2^{20},2^{21},2^{22}\), with the \(2^{23}\)
schedule as control. Use the [smaller wheel proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarythin.md)
for admissible parameters. Every prime above \(B\) in
\(\delta=8(i-j)(2(i+j)+1)\) costs a local factor
\(p/(p-1)\) in the pair upper bound. There can be at
most one in each parenthesis. At exponent 22 the
first parenthesis has none, and at 23 neither has one.
Use even the common looser upper \((1+1/B)^2\) at
all smaller cutoffs. Allow .002 reader loss plus
.000002 auxiliary loss including the scaled false-mark
charge. Count the least passing number of groups through
the 23 possible levels, first at the integer exponents,
then at intermediate cutoffs if the crossing is between
them. The objective is a small wheel under the pair
certificate. This does not optimize the unknown reader
time. Check the local pair cancellation at miniature
moduli by direct enumeration and include failures when
the out-of-wheel factors are omitted.

## Results

The [pricing replay](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarythintest.py) used
\(.69314718055994530941<\log2<.69314718055994530942\).
These endpoints follow for example from the first
24 terms of \(2\sum_{j\ge0}(1/3)^{2j+1}/(2j+1)\)
with the tail bounded by the next term times \(9/8\).
For the survival product the rounding cost is at most
one unit per prime at scale \(2^{96}\). Separately
multiply lower and upper mantissas of the wheel from
five, shifting both by the same amount to leave a
96-bit lower mantissa. Round the upper one up at
every shift. Matching bit lengths prove the exact
length of \(M\) without building the wheel.
Round each rate outwards to \(10^{-14}\) absolutely
before computing the rational group price.

| Wheel cutoff | Primes through cutoff | Bits of \(M\) | Lower and upper mantissas in \(10^{-7}\) | Groups | First passing floor |
| ---: | ---: | ---: | --- | ---: | ---: |
| 1,048,576 | 82,025 | 1,510,925 | 1.0698334, 1.0698346 | — | — |
| 1,310,720 | 100,786 | 1,889,269 | 1.0870610, 1.0870620 | — | — |
| 1,376,256 | 105,407 | 1,983,340 | 1.0908072, 1.0908082 | 10 | .5000927096 |
| 2,097,152 | 155,611 | 3,023,361 | 1.1233142, 1.1233149 | 7 | .5028033938 |
| 4,194,304 | 295,947 | 6,048,103 | 1.1767884, 1.1767889 | 5 | .5002923177 |
| 8,388,608 | 564,163 | 12,097,363 | 1.2302618, 1.2302620 | 5 | .5078139256 |

On the grid starting at \(2^{20}\) with stride 65,536,
1,376,256 was the first passing cutoff. Even granting
all 23 group sizes to the numerical bound, the first
two displayed rows reach only .4965356214 and .4998341355.
The last size one in that numerical comparison needs
its own singleton rule. All passing schedules stop at
even lengths of at least 8,192. The comparison tests
these lower bounds and says nothing about an absolute
minimum wheel for a different plan.

For the miniature wheel through five, the program
enumerated local pairs at five external primes and
Ramanujan sums at three products over all 28 signed
gaps. All 224 checks passed. Omitting the factor above
the wheel changed eight single-prime counts. With the
actual gaps this factor never exceeds the displayed
allowance. The bound charges up to \(8\cdot10^{-7}\)
for ordinary false marks within the .000002 auxiliary
budget, in addition to the .002 reader budget. The
[improved arc calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryweyl.md) uses the
exact product lengths for its dyadic choices. The
[averaged variant](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryaverage.md) also needs the
simultaneous character bound. The actual price of
the coefficient remains open.

Run the linked program with \(\texttt{python3 -B}\)
on one low-priority M4 thread, Python 3.14.6. Initial
grid and local controls used .24 CPU and .27 wall
seconds, peak 58,572,800 bytes. Adding the exact
length enclosures and repeating used .34 CPU and
.36 wall seconds, peak 57,802,752 bytes.
