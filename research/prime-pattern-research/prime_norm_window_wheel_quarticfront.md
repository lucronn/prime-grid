# A joint frontier for deterministic transform lengths and CRT work

## Protocol · December 20, 2026

Consider 1 through 16 common 64-bit fields on the
[fixed native quartic panel](prime_norm_window_wheel_quartictriple.md).
Before another timing pilot enumerate all integral
inner lengths competitive with two 96-unit 21-addition
transforms. Require the same rectangular worst-case
test at every exponent through 84,096,777 on all
159 multipliers. Use the native triangle cap and
ordinary parity-free centering with a safety margin.
Use ideal and .999-of-ideal products separately.
These are sufficient arithmetic range models.
The earlier recoded 96-unit primary is the price
reference. Retain the deterministic independent
108-unit proof and all setup and traffic costs.

Derive the minimum allowed length by monotonicity.
Enumerate products of prime radices under the implied
addition budget. Check winners by an independent
integer factor-cost scan. For each field count record
direct additions, field storage, digit bytes with
32-bit plane packing, and the product count for
ordinary preweighted CRT multiplication. Test the
lower envelope as the price of a 64-by-64 product
varies relative to a charged addition. This is an
operation-count sensitivity. Do not extrapolate a
hardware saving without field coverage, reconstruction
and a time budget for the extra conversions.

On the five-field 36-unit alternative, require five
actual certified split fields for every row at order
\(9\cdot2^{33}\), using up to 12,000 consecutive
progression indices and 512 certified primes. Check
every endpoint twist, carry and input bound. Test
the proposed unclustered elementary-symmetric
reconstruction against integer CRT on actual fields,
including both signs and boundaries. Record when the
first five splits can be recentered at one field to
remove most high-degree products. Keep the same
physical TF17 labels and conditional odds. Report
the ideal full-calendar limit at .8 and 1 ns and
the incremental cost at which the three-field route
wins. Do not generate a new sieve or target powers.

### Additional theorem control before measurement

The agent proposes an actual-input lower bound on
site-local residue reads. Test its two-complementary-pair
construction at every site of an odd and even toy
length, every row and both carry phases when present.
Require a change in only one native row by four
times the product of the other fields, with identical
parity. Check the physical radix inequalities separately
for the triple and five fields. This does not lower-bound
the number of instructions for fixed multipliers.

## Result

Of the integer lengths examined, only 14, 11, five
and three fields can minimize the two-term cost
model over nonnegative product prices. All 159 rows
have actual five-field coverage. The ideal five-field
12-release projection gives 116,106 years, conditional
on a 4.84777 ms square. It has 323 microseconds per
square for additional conversion work before losing
to the corresponding three-field projection. The
[measured CPU result](prime_norm_window_wheel_quarticweighted.md)
already shows a conversion penalty moving from two
to three fields. No five-field runtime gain is credited.

### Enumerating all competitive lengths

Use \(r\) fields, length \(n\) per block and
\(u=2^{14}, w=n/u\). Among these native rows
the maximum absolute matrix entry sum is 722.
For \(2a=dn+z,\ 0\le z<n\), the height
\(H=(n+z)2^{d-1}\) is continuous and nonincreasing
in \(n\) up to \(2a\) by the expression
\((2a-(d-1)n)2^{d-1}\). Use the largest exponent
and find by integer bisection the first length
with \(722H\) below half the modeled field product
less \(2^{64(r-1)}\). This uniform rectangular
requirement is stronger than testing each row
only up to its original clipped endpoint. It
applies to this sufficient lift condition.

For \(A(n)=\sum_p \nu_p(n)(p-1)\), the bound
\(rnA(n)\le4032u\) forces \(A(n)\le24\) at
the respective minimum lengths. Enumeration of
nondecreasing factors gave 1,123 products. For
a second search, \(A(n)\ge\log_2 n\) bounds the
top of a consecutive interval. Divide its entries
by each small prime power using strided arrays,
accumulating exact costs. A remaining factor
exceeds the admissible budget. The two searches
agreed for every field count, at both modeled
capacities, and the minimizing geometries were
identical. One and two fields missed the price
gate under this deterministic certificate.

| Fields | Width | Direct \(rwA\) | Full products \(wr(r-1)\) |
|---:|---:|---:|---:|
| 3 | 64 | 3840 | 384 |
| 4 | 48 | 3840 | 576 |
| 5 | 36 | 3600 | 720 |
| 6 | 32 | 3648 | 960 |
| 7 | 27 | 3780 | 1134 |
| 8 | 24 | 3648 | 1344 |
| 9 | 20 | 3600 | 1440 |
| 10 | 18 | 3420 | 1620 |
| 11 | 16 | 3168 | 1760 |
| 12 | 16 | 3456 | 2112 |
| 13 | 13.5 | 3334.5 | 2106 |
| 14 | 12 | 3024 | 2184 |
| 15 | 12 | 3240 | 2520 |
| 16 | 12 | 3456 | 2880 |

Counts are normalized by \(4u\) sites. The last
column prices a simple preweighted CRT that multiplies
each 64-bit input by its entire \(r-1\) word
cofactor. For direct score plus \(\lambda\) times
this column, the exact lower envelope changes at
\(18/53,\ 27/65,\ 5/7\) from 14 fields to 11,
then five and three. Checking every candidate line
at each breakpoint includes shorter lengths that
might save CRT work while raising transform cost.
This operation model excludes additional stages,
wide additions, input reductions, carrying and
traffic. Coefficients admitting special products
can change the envelope.

### Why local reconstruction really needs all the residues

Here is a stronger version of the agent's simple
information argument for the three- and five-field
cases. At a given output site \(h\) and row \(j\),
omit field \(i\) and let \(M=Q/p_i\).
Set \(\beta=\lfloor a/n\rfloor,\ L=2^{\beta-3}\).
For three fields \(\beta\ge79\) gives \(M<2^{128}<L^2\).
For five, \(\beta\ge140\) gives \(M<2^{256}<L^2\).

Write \(M=m_0+L m_1\). Among the inner index pairs
summing to \(h\) or \(h+n\) choose the more numerous
class, with wrap bit \(b\), and two distinct unordered
nonfixed pairs there. Their indices are disjoint
under the complementary-index involution. On each
pair choose blocks summing to \(j+2-b\) in
\(\{1,\ldots,5\}\). With the corresponding individual
weights \(w_0,w_1\in\{1,2\}\) put digits
\((2/w_0,m_0)\) on the first pair and
\((2L/w_1,m_1)\) on the second. These are within
the balanced digit limits. Set all other digits
and the top trit to zero. Complementarity prevents
other products at the selected site. Only the raw
block \(C_{j+2}\) changes there, by exactly \(4M\).
The middle four columns of the native map form
the identity. Thus every other native row and
all parity bits at that site agree with all-zero
input, as do all residues except field \(i\) of
row \(j\).

Consequently even an adaptive exact decoder reading
only native post-interpolation residues and parity
at this site must read all \(4r\) words on its
all-zero path. The [replay](prime_norm_window_wheel_quarticfront.py)
checked 184 cases at every site and row of toy
lengths 11 and 12 with both physical digit minima.
Side information about other sites, the original
digits or reachable Euler states changes this
problem. No instruction-count lower bound follows.

### Five-field certificate and reconstruction

For \(n=9\cdot2^{16}\) the actual endpoint height
is \(683538\cdot2^{284}\) and \(722H<2^{313}\).
All radices have 140 through 143 bits. The top
correction is below \(2^{152}\). The carry bounds
\(2^{176},2^{44}\) follow from
\[
 6(2^{313}+2^{152})+2^{176}+2^{143}<2^{316},
 \qquad239\cdot2^{176}+2^{44}+2^{143}<2^{184}.
\]
The first 253 certified moduli of order
\(9\cdot2^{33}\) covered all rows with five
split fields apiece. Minimum product exceeded
\(.9999400\cdot2^{320}\). All 12,720 endpoint
twists were checked. The odd part nine divides
\(p+1\) and is coprime to \((p-1)/2\).

Write \(B=2^{64}-1-2^{34}\), \(p_i=B-9\cdot2^{33}j_i\).
For preweighted \(c_i\), let \(E_{ki}\) be the
elementary symmetric sum of degree \(k\) on the
four other indices and \(S_k=\sum_i c_i E_{ki}\).
The agent's expansion starts with \(R_0=S_0\) and
uses
\[
 R_k=B R_{k-1}+(-9)^k S_k\,2^{33k}
 \pmod{2^{320}},\quad 1\le k\le4.
\]
It gives the sum of the weighted cofactor products.
The rank \(\ell=\lfloor(S_0+2^{63})/2^{64}\rfloor\)
is exact because the total reciprocal replacement
error is below .000252 at \(j_i<12000\) and
the coefficient fraction is below .008. Interpret
\(R_4-\ell Q\) modulo \(2^{320}\) as signed.
The pre-subtraction sum can exceed 320 bits.
All 3,657 integer reconstructions passed.
The five \(S_k\) fit in 67, 82, 97, 109 and 121
bits respectively. The largest scaled term before
the shift needs up to 134 bits.

The cofactor constants for \(k=1,\ldots,4\)
fit in 16, 30, 43 and 55 bits. Splitting these
at 32 bits gives 30 short products per output,
against six in the three-field layout. Of the
first-five field sets, 132 have span at most 2,048,
but only 107 can center on a selected field with
radius 1,024. The largest observed \(j_i\) was
3,835. Recentring at a selected field zeros four
degree-four constants but can introduce an expensive
base multiplier. Uniform coverage for the cheapest
clustered variant was not established.

### Work and calendar

Field storage falls from 100,663,296 to 94,371,840
bytes. Packed digits fall from 50,331,648 to
47,185,920 bytes. Both save 6.25%. The specialized
short-product counts per \(4u\) sites rise from
384 to 1,080. In a model charging \(\alpha\)
per direct unit, \(\beta\) per field word,
\(\gamma\) per digit plane and \(\delta\) per
short product, the five-field path wins only if
\[
 696\delta+\Delta_{\rm other}
   <240\alpha+12(\beta+\gamma).
\]
Ignoring traffic and other changes implies
\(\delta/\alpha<10/29\). The component prices
would have to be measured consistently, including
input reduction of the 143-bit digits.

For the direct-only sensitivity the same
[12-release queue](prime_norm_window_wheel_quarticreserve.md)
at .8 ns changes from 123,842 to 116,106 years,
6.247% or 1.0666×. At 1 ns the uniform TF57
model changes from 129,074 to 122,162. The
19-release .8 ns schedule saves only .071%
because of CPU publication. All calendars keep
the original proof and setup charges, pay 2,000
more seconds than the triple for field preparation
and retain the same conditional probabilities.
The triple-to-five difference of 323.18 microseconds
per square is almost entirely available at .8 ns
on the 12-release schedule. A separate read and
write of 40-byte coefficients costs 589.824
microseconds at 320 GB/s. Prioritize shorter
field products and fused reconstruction before
crediting any real reduction.

## Reproduction

Use the original temporary six-panel histogram.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticfront.py
~~~

One M4 run used 1.33 CPU and 1.37 wall seconds,
peak RSS 56,016,896 bytes. No GPU, cloud or
qualifying prime.
