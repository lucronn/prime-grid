# What dense batching costs after the extended sieve

The [extended shift grid](grid_affine_word_bands.md) has 7,572,086
survivors. Its independent-hit model requires at least 4,728,740
tests for a 50% chance. Two explicit power schedules have the following
lower bounds in device-years at 320 GB/s, counting only full-width
writes. Each column is a separate model. Values are rounded down.

| Number of selected labels | Multiplicative power stages | Signed binary chains |
|---:|---:|---:|
| 4,728,740 | 1,695.31 | 6,175.03 |
| 7,572,086 | 3,605.75 | 10,160.37 |

Both proofs allow arbitrary splitting and regrouping across stages.
They charge a full residue write for each specified operation. They leave
open direct scalar extraction, compressed states, modular coincidences
and methods that discover a prime without covering that many labels.
The probability assumption enters only through the choice of selection size
in the table. The [certificate](grid_affine_word_allocation.py) took
0.66 CPU seconds after the preceding sieve.

## Shared accounting

Write \(D=2^{24}\), \(n_{b,k}=1+b^D2^{16k}\), \(b=2^h u\) with u odd.
Each b defines a row. In a selection of labels, let \(L_b\) be the
lcm of the selected entries of row b, or 1 for an empty row. Define
\(\ell_{b,k}=\lfloor D\log_2 b\rfloor+16k\) and
\(N=\min_b\ell_{b,2}=332204006\). The
[row difference argument](grid_affine_word_shifts.md#can-one-exponent-screen-the-entire-grid)
gives, for \(M=2^{18}\) and \(\Lambda=16M(M-1)\),
\[
 \log_2 L_b\ \ge\sum_{k\ \mathrm{selected}}\ell_{b,k}-\Lambda .
\]
For any nonnegative weights \(w_b\), price Y and at least H selected
labels this implies
\[
 \sum_b w_b\log_2 L_b
 \ge YH-\sum_{(b,k)\ \mathrm{surviving}}(Y-w_b\ell_{b,k})_+
       -\Lambda\sum_b w_b .
\]
This charges every possible deficit to the selection. When all labels
are used, directly sum \(w_b\ell_{b,k}\) and subtract the last term.

Each dense write modulo m costs at least \(\log_2 m\) bits. Count this
as \(\log_2 p\) for each prime power \(f=p^j\mid m\), including each
level \(1\le j\le v_p(m)\). This accounting permits moduli that
overlap, with no coprimality assumption on the grid.

## Multiplicative power stages

A stage with modulus m and integer exponent a pays at least
\(\log_2 a\) dense writes. This holds for an ordinary multiplication
chain from a single input and the identity, even with free inversions,
since the largest absolute exponent at most doubles per operation.
Require that for every selected label n and each prime power \(f\mid n\)
the product of stage exponents over stages with \(f\mid m\) is a
multiple of \(b^D\). In particular, this holds if a path for that
component multiplies its successive exponents to obtain any multiple of
\((n-1)/2\) or the [two-digit exponent](grid_affine_word_orientation.md)
\((n-1)/2^j\) with \(j\le25\), since \(16k\ge32\). Different components
may use different paths and stop at different stages.

For each f write \(S_f=\{b:f\mid L_b\}\). Adding the costs charged at
that f gives at least
\[
 \log_2 p\sum_{\mathrm{stages}\ f\mid m}\log_2 a
 \ \ge D\log_2 p\ \log_2\operatorname{lcm}_{b\in S_f}b.
\]
The next step accounts for how the shared exponent grows as rows join.
Use \(W=4096\) allocation units per bit. Every odd prime q dividing
a row base supplies \(\lfloor W\log_2 q\rfloor\) units distributable
among exactly the rows it divides. Each level j from 1 to 17 supplies
W units to distribute among rows divisible by \(2^j\). Unused units
are allowed. If \(w_b\) is the amount assigned to row b, every row set
S satisfies
\[
 \sum_{b\in S} w_b \le W\log_2\operatorname{lcm}_{b\in S} b .
\]
This holds because every contributing prime or level occurs in that
lcm. Summing the previous charge over f now gives
\((D/W)\sum_b w_b\log_2 L_b\) bits. The proof only needs the
divisibility requirement above. It need not know which f exist.

The replay uses the smallest recipient lists first, assigning capacity
to rows in decreasing order of their survivor count times
\(\ell_{b,2}\). For H = 4,728,740 take \(Y=8WN\), limiting row b to
\(\lceil Y/\ell_{b,2}\rceil\) units. For the full grid remove that cap.
The exact bounds before multiplying by \(D/W\) are
33,437,470,198,797,720,861 and 71,118,199,785,406,831,363. Any feasible
allocation yields a bound, so no assumption of optimality is needed.

## Signed binary chains

A second schedule can double e and add any signed correction d with
\(|d|\le2^{1024}\), starting from \(|e_0|\le2^{1024}\). The step writes
a residue for the formal exponent \(2e+d\). Allow free correction
powers. A single write can serve any number of paths at that same
formal exponent on components covered by its modulus. Each final
target, independently per label and component, has the form
\[
 E=(n-1)\frac{a}{2^j c},\qquad
 0\le j\le24,\quad 1\le a,c\le2^{1024},
\]
with E an integer. This also includes \((n-1)/2^{25}\) by taking
\(j=24,\ a=1,\ c=2\). This covers signed and windowed binary recurrences
with explicit intermediate doublings.

For each row use
\(\theta_b=b^D2^{-\lfloor D\log_2 b\rfloor}\). The replay establishes
for all 3,240 pairs \(b<b'\) that
\[
 \left|\frac{\theta_b}{\theta_{b'}}-\frac{r}{s}\right|>2^{-4128}
 \qquad(1\le s\le2^{2050}).
\]
It encloses the normalized ratio by interval arithmetic at 4,256-bit
precision, then brackets it and its margins between fractions with
cross determinant of magnitude one and denominator sum above
\(2^{2050}\). A fraction strictly between them has denominator at least
their denominator sum, by adding the two positive cross differences
weighted by the endpoint denominators. The replay checks each bracket
by integer comparisons, independent of how its endpoints were found.

Suppose a shared exponent e with \(|e|\ge2^{5160}\) has t steps left
on one path and \(t'\) on another originating in different rows. Then
\(E/2^t=e+\delta\) and \(E'/2^{t'}=e+\delta'\) with
\(|\delta|,|\delta'|<2^{1024}\). Their ratio R differs from 1 by less
than \(4\cdot2^{1024-5160}\). Hence
\((\theta_b/\theta_{b'})/R\) differs from \(\theta_b/\theta_{b'}\)
by less than \(2^{-4128}\). This quotient equals \(a'c/(ac')\) times
a power of two and lies between 1/4 and 4. Its reduced denominator is
at most \(2^{2050}\), since both integer products are at most \(2^{2048}\)
and only one side can grow under multiplication by the power of two.
This contradicts the verified separation.

Each target is at least \(2^{N-24-1024}\). Its last
\(J=N-24-1024-5160-1\) outputs must therefore exceed \(2^{5160}\),
by the same estimate for the remaining digits. These outputs strictly
increase. For each f and each row in \(S_f\), pick any required path.
The J outputs on every chosen path are distinct across all those rows.
Charging them gives at least \(J\sum_b\log_2 L_b\) bits. For the half
target the shared accounting inequality with unit weights and
\(Y=339000000\) gives 1,501,712,803,811,543 bits before multiplying
by J. The corresponding full-grid bound is 2,470,911,140,758,812.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_allocation.py
~~~
