# A nine-point square for the five-field quartic transform

## Protocol · December 20, 2026

The [five-field range test](prime_norm_window_wheel_quarticfront.md)
prices direct radix additions. Reprice it with the
[scaled binary circuits](prime_norm_window_wheel_quarticscale.md)
and a concrete nine-point square. Require five
negative-twist fields per signed row, using the same
\(9\cdot2^{33}\) progression with at most 80,000
indices, and check both endpoints on the full panel.
Compute the actual coefficient margin and rounding
error for the chosen primes. Keep the 12 releases,
.8 and 1 ns prices, full proof, independent replay,
unchanged sieve and candidate assumptions.

At each binary frequency, split a cyclic square of
nine complex coefficients into three cubics modulo
\(Z^3=1,\omega,\omega^2\). Test interpolation at
\(0,1,-1,i,\infty\) to avoid ninth-root rotations
for the two twisted cubics. Compare a direct
six-square formula and the conventional ninth-root
rotation around the existing seven-, eight- and
ten-product centers. Count base-field products,
additions and halves. Try moving the factor of
three in the twisted branches to the outer inverse
or the forward square-root scale. Require complete
agreement on all quadratic coefficients over two
actual fields plus seeded dense and endpoint cases.
Compare small packed negacyclic squares with direct
ordered convolution, including a wrong-wrap control.

Report the lowest price among the compared circuits
at product costs of 1, 2, 3, 4, 5, 8 and 12 additions
with each half charged one addition. Reprice against
the two-field reference and three-field alternative
at each price. Include input/output weights and
test a matched four-by-four projection and inverse
as a sensitivity. Calculate the maximum extra time
for conversion relative to both other geometries.
Keep a candidate for implementation if its price
beats both by 1% or more at product price three.
No production-size power, GPU or cloud use. The
price comparison is conditional on the component
weights and omits unmeasured differences in CRT
and digit reduction, which must fit the margin.

## Results

The matched cost model with projection at three
additions per modular product gives **116,284 years**
at .8 ns per CPU phase for the five-field square,
10.814% below two fields and 10.215% below three.
The five-field price must include digit reduction,
CRT and any other incremental work within about
553 microseconds to beat both. A single extra
coefficient round trip would cost 589.824 microseconds
even at 320 GB/s. At 1 ns the 12-release queue
becomes CPU limited and the modeled saving over
three fields is only .688%. These are conditional
prices. No whole-square speedup has been measured.

### Field coverage and packing

The [replay](prime_norm_window_wheel_quarticnine.py)
used the [polynomial character test](prime_norm_window_wheel_quarticnegfields.md)
at \(p=2^{64}-1-(2+9j)2^{33}\). It examined
41,449 indices, 2,801 primes and 189,315 polynomial
tests. There were 932 distinct fields among 318
signed rows, each with five fields. Each prime has a
verified norm-one element of order \(9\cdot2^{33}\).
All 12,720 endpoint twists had negative character.
The minimum product exceeded \(.99941963\cdot2^{320}\)
and the maximum sum of the load \(722H/Q\) and
the error bound \(\sum(1-p_i/2^{64})\) was .007767
rounded up. Thus rounding the summed preweighted
residues works. The previous small-index CRT word
bounds need revision for these larger indices.

Write \(n=18R\) with \(R=2^{15}\). Pack the two
halves in \(X^{9R}=i\). The substitution \(X=YZ\)
with \(Y^R=i,\ Z^9=1\) works since \(i^9=i\)
and the index permutation is bijective. Each
binary frequency needs a cyclic square of nine
complex entries. The phase \(\rho^j\) in the
small direct check includes \(i^{\lfloor j/R\rfloor}\)
for \(\rho^R=i\). The hardware cost model uses
the scaled binary kernel with this signed
permutation and existing real weights.

### Nine-point identity

Group a polynomial by \(j=0,1,2\) into columns
\((a_j,a_{j+3},a_{j+6})\). Evaluate each column
at \(1,\omega,\omega^2\), with
\(\omega=-1/2+i\gamma,\ 4\gamma^2=3\).
This gives the input modulo each \(Z^3=1,\omega,\omega^2\).
Use a [scale-three ordinary square](prime_norm_window_wheel_quarticcenter.md)
for the first branch. The conventional control
pre-rotates coefficient \(j\) of branch \(k\)
by \(\zeta_9^{jk}\), squares cyclically and
undoes the rotation. Four nontrivial rotations
per direction each cost three base products and
three additions with precomputed constants.
All branches then have scale three.

Instead write \(P(z)=(x+yz+wz^2)^2=\sum c_jz^j\).
For \(s=\omega^{\pm1}\) the twisted result is
\[
 (c_0+s c_3,\ c_1+s c_4,\ c_2).
\]
Six complex squares suffice by evaluating the three
inputs and the three pair sums and subtracting
squares to obtain the cross terms. For a five-square
version take \(c_0=x^2,\ c_4=w^2\), and
\[
 E=(P(1)+P(-1))/2,\quad O=(P(1)-P(-1))/2,
 \quad c_2=E-c_0-c_4 .
\]
Then \(D=i(P(i)-c_0-c_4+c_2)=c_3-c_1\),
so \(c_1=(O-D)/2,\ c_3=O-c_1\).
All multiplications by \(i\) are swaps and signs.
The two complex products by \(s\) each require
two scalar products, two halves and two additions.

To recover the common scale three, either multiply
both twisted branches by three in the inverse
butterfly or multiply their inputs by \(2\gamma\).
The forward variant replaces the nonconstant
outputs of a three-point transform on \(x,y,z\) by
\[
 2\gamma(x-(y+z)/2)\ \pm\ i(3/2)(y-z).
\]
Form \(3u/2=u+u/2\). Squaring supplies exactly the
missing three. The inverse transform with opposite
sign returns nine times the cyclic square. In the
inverse-scale variant, both the zero-frequency sum
and the difference butterfly must use the rescaled
inputs. The first coefficient replay caught an
unscaled sum. The corrected circuits passed both
the reduced and full field checks.

### Measured checks and counted work

For each extreme field, the 18 coordinate vectors
and 153 two-coordinate sums determine every
coefficient of each quadratic identity. An
all-high vector and 20 seeded dense cases complete
192 inputs. All 15 circuits matched all cases on
both fields, 5,760 nine-point results. The packed
test at \(R=1,2,4,8,16\) matched all 1,116
negacyclic coefficients. Substituting the wrong
wrap in one branch failed all ten packed tests.
The agent separately derived the conventional
rotation counts for the seven- and eight-product
centers. They agreed exactly.

| Center and DC kernel | Products | Adds | Halves |
|---|---:|---:|---:|
| Rotations, 10 | 66 | 195 | 24 |
| Rotations, 8 | 60 | 216 | 12 |
| Rotations, 7 | 57 | 222 | 12 |
| Six squares forward, 7 | 51 | 212 | 26 |
| Five squares forward, 7 | 47 | 218 | 38 |

Moving the scale to the inverse trades six halves
for six additions in these direct methods.
The five-square path overtakes six above 4.5
additions per product at unit half cost. For six
squares with the seven-product DC kernel, all 20
channels together require 218,235,120 products,
661,914,080 additions and 17,039,360 halves.
These include nine forward and nine inverse
binary transforms per channel and two full real
weight passes. The projection sensitivity adds
three products for the nonconstant input powers,
four for dense weighted inverse interpolation and
six additions per real field word. It prices
12,582,912 words each for two and three fields,
11,796,480 for five.

### Calendar sensitivity

For each price, divide the cheapest five-field
arithmetic cost by the cheapest listed two-field
cost at that price. Apply the ratio to the entire
5.42950224 ms non-table budget. This optimistic
allocation leaves the incremental conversion costs
to be measured. The [12 releases](prime_norm_window_wheel_quarticreserve.md)
retain the same 2,267,204 slots, 15,993,105 TF17
survivors, deeper survival and conditional prime
assumptions, .002002 execution debit, setup and
handoff costs and independent 108-unit base-six
proof, with 3,000 seconds extra field setup versus
two fields and the threshold table removed.

| Product in adds | No projection, .8 ns years | With projection, ms | .8 ns years | 1 ns years |
|---:|---:|---:|---:|---:|
| 1 | 115,804 | 4.87084 | 116,658 | 129,028 |
| 2 | 115,275 | 4.85922 | 116,380 | 129,015 |
| 3 | 115,017 | 4.85520 | 116,284 | 129,011 |
| 4 | 114,832 | 4.85243 | 116,218 | 129,008 |
| 5 | 114,609 | 4.84757 | 116,102 | 129,003 |
| 8 | 113,996 | 4.83253 | 115,742 | 128,986 |
| 12 | 113,781 | 4.82944 | 115,667 | 128,983 |

At price three with projection, the .8 ns references
are 130,383.73 and 129,514.45 years. The five-field
model gives 1.1213× and 1.1138× respectively and
passes the 1% gate at .8 ns. The primary price
differences are 589.047 and 552.730 microseconds.
The additional setup costs less than .00001
microseconds per square averaged over the queue.
Extra charges of 100, 300 and 589.824 microseconds
give 118,678, 123,465 and 130,402 modeled years.
The next test is a fused, bounded five-field lift
and signed digit entry. Register pressure, memory
traffic and actual T4 rates remain unmeasured.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticnine.py
~~~

The full corrected replay took 3.16 CPU and 3.42
wall seconds. Including the failed first run and
reduced check gives 6.63 CPU and 7.33 wall seconds
on one M4 thread, peak RSS 56,705,024 bytes.
No new labels, GPU, cloud or qualifying prime.
