# Fusing five-field reconstruction, balanced carry and next-digit entry

## Protocol · December 20, 2026

Use all 318 signed rows from the [nine-point
study](prime_norm_window_wheel_quarticnine.md).
Test the prime-researcher agent's grouped 2+3
expansion, its reduced 18-entry rank table and
a signed word-shifted entry to the next square.
For scalar product counts split constants at 32
bits, use shifts for isolated high bits and report
all wide shift and table qualifications. Check
the actual bounds for the two largest indices in
the pair and the other three in the triple.
Compare both the expansion and preweighted direct
cofactors with independent signed integers.

Separately implement the five-word direct-cofactor
lift with immediate scale, top correction, carry
and shifted digit entry in bounded C++20. Include
scales one, three and six, radices 140 through 143,
both signs of the coefficient limit, correction
and carry, ties and cancellation. Use the entire
rectangular bound and random full-width values.
Require all output words to match Python integers
in instrumented and optimized builds. Include a
counterexample to use of the rank formula without
the margin and verify the inverse weight adjustment
in a full small channel. Seed 20261220384.

Time the direct path versus the [two- and three-field
arithmetic](prime_norm_window_wheel_quarticweighted.md)
on a single low-priority M4 thread at matched
whole-square volumes. Use all six method orders
twice on cached scale-one fixtures, with a prior
warm-up. Keep the earlier two- and three-field
entry points. Treat the grouped scheme as an
operation count only. Require a lower median and
pooled time in this pilot before retaining a CPU
advantage. Report the price boundary on the T4
model independently. No full search, GPU or cloud.

### Rank coverage follow-up

The first pass covered 13 of the 18 states and
missed rank five. Force all states by near-uniform
shares within each group, setting their ideal sums
of \(c_i/p_i\) to \(h+\delta\) and \(g+\delta\)
for \(\delta=1/512,1/2,511/512\). Use floors
for every residue. Require that the corresponding
integer \(x\) lies in the lift interval and recovers
the exact residues, ranks and states for all 318
rows. Keep the original timing population and report
both repetitions. Replay the earlier pair and triple
fixtures with the same two new builds.

## Result

The grouped identity uses at most **22 short products**
per output and one of 18 corrections, down from the
earlier 30-product expansion on smaller indices.
All 37,524 grouped reconstructions and bounded
direct-cofactor steps passed. The direct five-word
arithmetic was slower than the triple on 24 of
24 M4 passes. Relative to the pair it was slower
on 22 of 24. The grouped version still needs a
machine implementation and timing. No hardware
saving is credited to either version.

### Two grouped sums

Let \(R=2^{64}, r=2^{32}, B=R-1-4r,\ L=18r\).
Then \(p_i=B-Lj_i\) with \(0\le j_i\le41448\).
Take \(A\) as the two largest indices and \(C\)
the three smallest. For either group set
\[
 Q_G=\prod_{i\in G}p_i,\qquad
 U_G=\sum_{i\in G}c_iQ_G/p_i,\qquad
 h_G=\lfloor U_G/R^{|G|}\rfloor .
\]
Write \(U_A=a+hR^2,\ U_C=b+gR^3\) with
\(h=h_A\in\{0,1\},\ g=h_C\in\{0,1,2\}\).
The exact answer modulo \(R^5\) is
\[
 aQ_C+bQ_A+
 T[h,g,d],\quad
 T[h,g,d]=hR^2Q_C+gR^3Q_A-(h+g+d)Q_AQ_C,
\]
where \(d=\ell-h-g\) and the ordinary weighted
rank is \(\ell=\lfloor\sum c_i/R+1/2\rfloor\).
Indeed the missing high parts are multiples of
the indicated opposite products. For
\(\epsilon=\max_i(1-p_i/R)\),
\[
 0\le\sum_{i\in G} c_i/R-U_G/R^{|G|}
 \le |G|(|G|-1)\epsilon .
\]
Expand the difference for each term and use the
union bound on the complementary factor deficits.
The two errors sum to at most \(8\epsilon<.002\).
Hence \(d\) is the floor of two fractions plus
one half and that error. It belongs to \(\{0,1,2\}\).
The table needs 18 signed corrections or 720 bytes.

Count a 64-by-32 product as one short product.
Expanding \(U_A\) requires two such products with
the other index. For \(U_C\) use six with the
other two indices' sum and product. All pairwise
products are below \(2^{31}\). For elementary
sums \(E_j\) of the indicated group use
\[
 Q_A=B^2-BL E_1(A)+L^2 E_2(A),\quad
 Q_C=B^3-B^2L E_1(C)+BL^2 E_2(C)-L^3 E_3(C).
\]
The three words of \(b\) need six short products
with \(E_1(A),E_2(A)\). The two words of \(a\)
need two with \(E_1(C)\), two with \(E_2(C)\)
and four with \(E_3(C)\). Even a 33rd bit of
\(E_2(C)\) can use a preselected shift. In all 318
sets it fit in 32 bits. In 71 sets \(E_3(C)\) also
fit in 32 bits, permitting 20 products in total.
Otherwise \(E_3(C)<2^{47}\). These counts allow
shifts and additions for all powers of \(B,L\)
and omit their cost, carries, table lookup and
register pressure. The [integer implementation](prime_norm_window_wheel_quarticfused.py)
runs the algebra with exact integers. The agent
also checked 3,600 grouped examples independently.

The first sample reached 13 table states. To hit
all 18, take each residue as the floor of its prime
times \((h+\delta)/2\) or \((g+\delta)/3\) in its
respective group. With \(\delta=1/512,1/2,511/512\)
the normalized total differs from \(h+g+d\)
by at most \(1/256+\sum 1/p_i\), within the
\(2^{313}\) absolute cap after multiplying by
\(Q_AQ_C\). The group deficits and flooring errors
are smaller than \(1/512\) for the chosen fields.
Every state occurred on every signed row. Ranks
zero through five occurred 954, 2,237, 15,919,
15,913, 2,183 and 318 times. The constructed
negative half-product outside the modeled
range failed plain rounding on every row.

### Digit entry with three short multiplications

For each field let \(p=R-f,\ f=1+\kappa r\),
\(\kappa=4+18j\le746068\). Write the balanced
digit as \(D=U+RV+R^2W\), with \(U,V\) unsigned
words, \(U=u_0+ru_1,\ |W|\le2^{14}\).
Form
\[
 t=\kappa u_0,\quad m_1=(u_1-t)\bmod r,\quad
 m=u_0+rm_1,\quad H=\kappa m_1+(t+m_1-u_1)/r .
\]
The last quotient is a nonnegative integral high
word. Expansion gives \(mf=U+RH\), hence
\(U+mp=R(m-H)\). Compute
\[
 T=V+m-H+W+\kappa Wr\equiv D/R\pmod p .
\]
The three variable products are with \(u_0,m_1,W\).
Here \(0\le H\le m\), and \(2^{14}f<3R\),
so \(-3R<T<5R\). Fold once by replacing \(T\)
with \(T\bmod R+\lfloor T/R\rfloor f\).
The quotient is between minus three and four.
This last small multiple can use eight constants.
The C++ version multiplies by the small quotient.
Since the result lies between \(-p\) and \(2p\),
one correction in either direction suffices.

The omitted factor \(R\) belongs in the next real
input weight. Equivalently, after the square multiply
the existing output weight by \(R^2\). All 5,724
coefficients on miniature channels agreed with
direct convolution after the latter adjustment.
Omitting it failed on every channel. The agent
independently tested 3,500 input edges.

### Bounded implementation and matched timing

The [C++ arithmetic](prime_norm_window_wheel_quarticfused.hpp)
precomputes each four-word cofactor and six rank
corrections. Each output uses 20 full 64-by-64
multiply-accumulates. A column is at most
\((R-1)^2+2(R-1)=R^2-1\). Accumulate modulo
\(R^5\), subtract the correction and interpret as
signed. Add the top, multiply by one, three or six,
then add the incoming carry with the half-radix
bias. The [five-field bounds](prime_norm_window_wheel_quarticfront.md)
keep the adjusted value within 316 bits. Shift
arithmetically and center the low digit, then
convert immediately to the five shifted images.

The [driver](prime_norm_window_wheel_quarticweighted.cpp)
checks all 16 output words per five-field fixture.
Both UBSan and optimized builds passed, including
the earlier 39,432 two- and three-field fixtures.
Timing repeats a batch of 96, 64 or 36 sites for
each respective geometry 1,025 to 1,036 times
after warm-up. Scale by 65,536 batches per full
square. Each six-order cycle runs twice per study.
The second replay preserves the first 36 sites
in every row. Its extra cases only test ranks.

| Replay | Median five minus two, ms | Mean delta, ms | Median five minus three, ms | Mean delta, ms |
|---|---:|---:|---:|---:|
| First | +17.330 | +17.182 | +14.825 | +14.829 |
| All states | +17.784 | +12.896 | +15.550 | +15.683 |

Across the 24 passes, median scaled times for
two, three and five fields were 32.689, 35.193
and 50.420 ms. The timing consumes every digit
image and outgoing carry word with checksums.
It supplies parity, top and incoming carry, omits
the second carry pass, transforms, global memory
traffic and synchronization, and times cached CPU
arithmetic. These are diagnostic component prices.

The .8 ns projection at price three still requires
all incremental conversion and other costs below
589.047 microseconds versus the pair and 552.730
versus the triple for the 12 releases. Its 116,284
years at conditional 50% remains a sensitivity.
The measured CPU difference cannot be added to
T4 prices. The next useful test is a bounded
grouped version or a reduction of the wide additions
that accompany the short products.

### Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 clang++ -std=c++20 -Wall -Wextra -Werror -O1 -fsanitize=undefined -fno-sanitize-recover=all prime_norm_window_wheel_quarticweighted.cpp -o /tmp/prime_norm_window_wheel_quarticfused-ub
rtk proxy /usr/bin/time -l nice -n 19 clang++ -std=c++20 -Wall -Wextra -Werror -O3 prime_norm_window_wheel_quarticweighted.cpp -o /tmp/prime_norm_window_wheel_quarticfused
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticfused.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B - <<'PY'
import prime_norm_window_wheel_quarticweighted as replay
from prime_norm_window_wheel_quarticfused import PROGRAM
replay.PROGRAM = PROGRAM
replay.run_checks()
PY
~~~

The builds, reduced check, original 13-state run,
18-state replay and pair/triple regression used
10.62 CPU and 11.13 wall seconds, peak RSS
134,037,504 bytes on one M4 thread. The final
five-field run used 4.00 CPU and 4.21 wall seconds.
No GPU, cloud, new labels or qualifying prime.
