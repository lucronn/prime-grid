# A shared two-square calculation for labels 5 modulo 8

The first 1,048,576 labels \(n=5+8h\) gave **186,531 odd counts**
and **141,107 primes**. The [one-thread replay](grid_radial_theta_batch.py)
computed the counts modulo two and removed all square multiples in
0.5745 ms. A segmented Eratosthenes sieve on the same progression
took 0.811 ms, a speed ratio of **1.41**. At 256 scattered positions
in that span, direct FLINT tests finished about 31 times faster than
the grouped calculation.

The implementation supports arbitrary lists of positive 63-bit
integers in this class, including unsorted lists and duplicates.
Its work on a window grows with the square root of its height, even
when just one coefficient is requested. At 100 million digits that
term alone rules out this traversal.

## The coefficient

Jacobi's identity gives
\[
 \Delta(z)=z\prod_{m\ge1}(1-z^m)^{24}
          =\sum_{i\ge0} z^{(2i+1)^2}\pmod2 .
\]
Indeed the cube of the Euler product is a signed triangular series
with odd coefficients. Taking its eighth power in characteristic two
multiplies exponents by eight. With \(T_i=i(i+1)/2\), Frobenius gives
\[
 [z^{5+8h}]\Delta^5
 =\#\{(i,j)\ge0:T_i+4T_j=h\}\pmod2 .
\]

This counts positive odd x and y with \(n=x^2+4y^2\). For n equal
to 5 modulo 8, every representation by two squares has one odd
coordinate and one coordinate equal to 2 modulo 4 up to sign.
Each positive pair accounts for eight ordered signed pairs. By the
two-square theorem the count is zero if any prime equal to 3 modulo 4
occurs to odd exponent. Otherwise it is
\[
 \tfrac12\prod_{p^e\parallel n,\ p=1\bmod4}(e+1).
\]
It is odd exactly at \(n=p^{4u+1}s^2\), where \(p=5\bmod8\) is
prime, \(u\ge0\), and \(p\nmid s\). For example 45 and 3,125 hit,
while 125 misses. Removing every multiple of a nontrivial odd square
leaves the exact prime flags.

## Sweeping an interval

For \(L\le h\le U\), increase \(y=4T_j\) from zero through U. The
smallest i satisfying \(T_i+y\ge L\) can only decrease. Begin at
\(\lfloor\sqrt{2U}\rfloor+1\), then decrease i while
\(T_i-i+y\ge L\) and \(i>0\). From that first index, toggle one byte
for each \(T_k+y\le U\) using \(T_{k+1}=T_k+k+1\). This visits each
contributing pair once. Both the outer loop and the total downward
motion cost \(O(\sqrt U+1)\).

The number of pairs through U is \(\pi U/4+O(\sqrt U+1)\).
Bounding \(2T_i\) between \(i^2\) and \((i+1)^2\) sandwiches the count
between quarter-ellipse lattice counts differing by boundary rows.
The ellipse \(i^2+4j^2\le2U\) has quarter-area \(\pi U/4\).
Subtracting prefix counts therefore gives total time \(O(B+\sqrt U)\)
and B bytes of flags for a width \(B=U-L+1\).

For each odd \(d\ge3\) with \(5d^2\le8U+5\), clear
\[
 h=5(d^2-1)/8+d^2 t,\quad t\ge0,
\]
starting at the first such h in the window. These are exactly the
multiples of \(d^2\) in this progression, since \(d^2=1\bmod8\).
The additional work is \(O(B\sum_{d\ge3}d^{-2}+\sqrt U)\).
The conventional comparison first generates all odd primes through
\(\sqrt{8U+5}\). For each p the first eligible multiple at least
\(p^2\) is \(p(p+4)\). Its h step is p.

For arbitrary lists the program sorts the addresses, groups them in
windows at most \(2^{20}\) positions wide and restores input order.
The sorting, memory for the list and repeated height cost of distant
windows all matter for a sparse selection.

## Timings

Times are median CPU milliseconds. The first three methods use
C++ compiled together at the same optimization level. Each timing
includes output allocation. The last column makes one Python-FLINT
primality call per label. Compilation, printing and cross-checks are
outside the timings.

| Starting h | Width | Odd counts | Primes | Parity | Exact | Sieve | FLINT primality |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 4,096 | 1,223 | 884 | 0.00269 | 0.00446 | 0.00340 | 0.270 |
| 0 | 65,536 | 14,661 | 10,847 | 0.01872 | 0.02422 | 0.03087 | 4.349 |
| 0 | 1,048,576 | 186,531 | 141,107 | 0.4725 | 0.5745 | 0.811 | 84.609 |
| \(2^{32}\) | 65,536 | 6,881 | 5,346 | 0.089 | 0.124 | 0.290 | 7.026 |
| \(2^{42}\) | 65,536 | 5,347 | 4,256 | 2.200 | 3.605 | 6.260 | 7.641 |

An independent packed product encoded the two triangular series in
base \(256^w\), just large enough to exceed the number of right-hand
terms. Every coefficient fits one lane since each right-hand term
matches at most one left-hand term per coefficient. The low bit of
each lane of the FLINT product agreed throughout the three prefixes.
Packing, multiplication and extraction together took 0.052, 0.714
and 28.299 ms respectively. Counting each positive odd y separately
with Python integer square roots took 7.082 ms for the first 4,096
labels and agreed at every entry.

Five samples were taken per compiled timing. The prefixes average
\(2^{21}/B\) calls per sample. FLINT and individual-count prefix
timings use three samples. The following unsorted samples used five
passes on lists drawn without replacement from the first \(2^{20}\)
positions, including list conversion, sorting and result extraction
for the grouped calculation.

| List length | Primes | Grouped exact ms | FLINT primality ms |
|---:|---:|---:|---:|
| 256 | 32 | 0.617 | 0.020 |
| 4,096 | 536 | 0.755 | 0.321 |
| 65,536 | 8,761 | 4.571 | 5.022 |

A separate 1,064-entry shuffled list included duplicates and two
distant windows. The raw count was 289, with 199 prime appearances.
Individual two-square counts, the packed boundary checks at 255
and 256 right-hand terms, the sieve and FLINT comparisons passed.

## Height cost

For \(n\ge2^{332192810}\) in this class, \(h\ge2^{332192807}\).
Even on a singleton the outer loop takes
\(\lfloor(\sqrt{1+2h}-1)/2\rfloor+1\ge2^{166096403}\)
iterations. Packing a full prefix incurs at least one bit per h.
The measured improvement applies to dense small windows. Efficient
extraction at widely separated prize-size indices remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_radial_theta_batch.py
~~~
