# One Euler stream across independent rows

On the [512-row grid](grid_order_new_theta36_axisrounds.md), one stream
of binary squares can handle every start in a column, using a different
multiplier at each digit pattern. On 384 reduced labels the remainders
all matched individual powering. Individual GMP powers were fastest at
every tested size. On the 377-bit sample the eight-way stream took
30.833 CPU ms against 3.443 ms for individual GMP powers.

At full size a single 512-label column needs a product residue of
**over 21.26 GB**. Writing a full residue per binary square would
take over **11,442 device-years** at 320 GB/s to evaluate all 8,371,200
slots, even with free arithmetic. In that model one year covers at most
731 slots, giving a **0.010191%** discovery ceiling for an order fixed
independently of the hidden starts. The shared powers are an alternative
to reading the geometric coefficients. These traffic bounds describe
the binary implementation only.

[Low-priority replay](grid_order_new_theta36_axispower.py)

## Packing a column

Write \(H=Wq,\ a_i=1+2(A_i+jB)\) for column j. The labels
\(n_i=1+2Ha_i\) are all 13 modulo 24. Therefore every prime passes
the necessary test \(2^{Ha_i}=-1\bmod n_i\). A passing label still
needs a proof.

The [previous column method](grid_order_new_theta36_rowalt.md)
used a small index t for each row on a shared affine grid. Here the
starts \(A_i\) are independent, and the exponents need different digits
throughout the lower part of the chain. For a batch of g labels form
\(P=\prod_i n_i\). For \(i<g-1\) set
\[
 E_i=(P/n_i)((P/n_i)^{-1}\bmod n_i).
\]
If a required inverse does not exist, evaluate the batch individually.
This includes repeated labels. Otherwise all pairs are coprime, since
every pair includes at least one of the first \(g-1\) positions.

For a binary mask M omitting the last position tabulate
\[
 T_M=1+\sum_{i\in M}E_i\bmod P,\qquad T_{\bar M}=3-T_M\bmod P .
\]
Thus \(T_M\) is two at selected labels and one at the others. Build
the first half by doubling the table with each new basis element.
Empty and full masks are literal one and two. For g equal to 2, 4
and 8, the remaining \(2^{g-1}-1\) dense entries alone require at
least 83 MB, 1.16 GB and 42.18 GB respectively at the prize size.
One can generate entries on demand to avoid the full table.

Starting at \(x=1\), take all \(a_i\) from the top bit down with
leading zeros. Form the mask M of the places whose current bit is one
and set \(x\leftarrow x^2T_M\bmod P\). Inductively x projects to
two raised to the prefix at every label. Finish with \(x^H\bmod P\),
then project the result to the individual labels. The loop also works
on batches drawn from multiple columns if their own j values are used
in the \(a_i\).

## Traffic and a fixed test order

Use \(N=332192810,\ X=2^N\). In the binary schedule the two stages
have at least
\[
  \lfloor\log_2\max_i a_i\rfloor+\lfloor\log_2 H\rfloor\ge N-2
\]
squares because \(H a_i\ge X/2\). Each dense write costs at least gN
bits since \(P>X^g\). The same per-label charge applies to individual
fallbacks. This counts \(N(N-2)\) bits per slot across any partition,
omitting mask work, reads, nonsquare products, generation and proof.
At 320 GB/s and 365 days the budget covers at most 731 slots. The
replay uses GMP for the final power and the fast individual comparison.
It measures CPU time separately from the explicit binary schedule.

For the 256-rows-per-group sampler let
\[
 p=\frac{32.09838475883(1+2^{-57})}{N\log2},\quad
 w=16350,\quad h=wp.
\]
This rounds up the [single-slot probability](grid_order_new_theta36_axisrounds.md#bounds-for-the-screened-rows)
at fixed good q and B after conditioning on the screen. The slack covers
the \(2^{-1000}\) absolute acceptance error. If the selected order
depends only on q, B and independent coins, write the slot budget as
\(k=uw+v,\ 0\le v<w\). In a row with l selected slots the probability
of a prime among them is at most lp by a union bound. Rows are
independent at fixed q and B. Moving a selected slot from a smaller
nonempty row to a larger unfilled row decreases the product of the
no-prime lower bounds. Consequently success is at most
\[
                  1-(1-h)^u(1-vp)+2^{-40}.
\]
The last term pays for the good-q exception. At k equal to 731 the
bound is 0.010190251% rounded upward. It first reaches one half at
**4,966,643 slots**, requiring at least **6,788.85 device-years** of
these writes. These are necessary budgets in this test order. A
selector using numerical properties of the starts, an early composite
test, or fused steps that avoid materializing intermediates requires a
different estimate.

## Reduced comparison

Each row of the table uses 16 independent screened starts and the
eight columns \(0,1,2,3,511,8191,16348,16349\). Use \(q=2^b-1\) at
\(b=61,89,127\), checked prime by FLINT, and \(X=2^{3b-20}\). Use the
original W, the indicated screen limit and the same conditioning on
starts and common stride. All labels lie between X and \(q^3\).
Times are median CPU milliseconds over three shuffled orders for 128
labels each. Timed batches include table generation, projection and
fallbacks. The single-stream column uses the same digit loop at g equal
to one. The GMP column calls the built-in power for the whole exponent.

| Largest bits | Screen | Primes | GMP | Single stream | Pairs | Four | Eight |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 179 | 47 | 8 | 0.953 | 4.337 | 3.865 | 3.835 | 4.321 |
| 263 | 79 | 7 | 1.914 | 7.855 | 7.619 | 8.854 | 12.512 |
| 377 | 127 | 3 | 3.443 | 12.910 | 15.329 | 20.334 | 30.833 |

All 18 Euler passes received independent order and discriminant proofs
and FLINT primality checks. Python integer powering supplied a separate
reference for every remainder. All 256 masks projected correctly in
each of 45 usable eight-label batches. The other three used individual
powers. A repeated-label control separately exercised that fallback.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_axispower.py
~~~
