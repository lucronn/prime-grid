# Counting primes by fractional Dirichlet powers

Seven fractional powers suffice to recover an exact subset count if
we can evaluate each normalized sum to **absolute error at most
1/32**. Ten powers support a calculation of prime positions.
The [small replay](proth_cm58wraplogheat.py) recovered all 189
prime labels among 323 survivors. It spent 7.146 ms constructing
a divisor index and 1.013 ms computing the counts. Direct Proth
testing took 0.180 ms. Removing large balanced factor pairs
made 105 composites appear prime.

## Multiplicative diffusion

Fix a cutoff X at the largest candidate. Work on positive
integers at most X coprime to six. Multiply by Dirichlet convolution,
discarding ordinary products above X. The all-ones sequence A on
this domain has fractional powers
\[
 D_t(n)=\prod_{p^a\parallel n}\binom{t+a-1}{a},\qquad D_t(1)=1.
\]
Multiplying the local series \((1-x)^{-t}\) gives
\(D_s*D_t=D_{s+t}\). This is a positive convolution semigroup.
For a probability interpretation before the cutoff, weight the
coefficient of n by \(n^{-u}\) for any \(u>1\). Divide by
\((\sum_{(d,6)=1} d^{-u})^t\). Products of independent samples
add their times. The computation below uses the unnormalized
coefficients.

For \(n>1\) use \(B_t(n)=D_t(n)/t\). Its polynomial in t has
nonnegative coefficients with sum \(B_1(n)=1\). The constant
term is 1 for primes and zero for integers with at least two
distinct prime factors. The [wide progression](proth_cm58wraplogroot.md)
contains no proper prime powers. Its candidates are 2 modulo 3,
excluding squares. For odd \(a>1\), \(p^a=1\bmod 2^M\) forces
\(p=1\bmod 2^M\) by invertibility of the odd power map.
Then \(p^a\) exceeds X.

At \(t=2^{-26}\) the total contribution of composites to any
subset of the 23,300,718 original sieve survivors is at most
\(23300718/2^{26}<0.348\). A sequence of seven halvings can
reach a smaller error using larger t values.

## Recovering the zero-time value

Set \(t_j=2^{-j}\), \(1\le j\le r\). Use the Lagrange
weights \(w_j=\prod_{i\ne j}t_i/(t_i-t_j)\).
For any chosen integer weights \(0\le a_n\le W\), form
\(Y_j=\sum_n a_n B_{t_j}(n)\) on the survivor list. The constant
term is approximated by \(\sum_j w_jY_j\).

The moments \(\sum_j w_j t_j^d\) equal one at degree zero
and vanish for \(1\le d<r\). Expanding
\[
 \sum_j \frac{w_j}{1-t_j x}
 = 1 + (-1)^{r-1}\frac{x^r\prod_j t_j}{\prod_j(1-t_jx)}
\]
shows that the magnitude at every \(d\ge r\) is at most
\(\prod_j t_j=2^{-r(r+1)/2}\). Indeed the complete homogeneous
polynomial of degree \(d-r\) is bounded by
\((\sum_j t_j)^{d-r}\le1\). Nonnegative normalized coefficients
give a uniform error bound. For S survivors and absolute error
\(\epsilon\) in each **whole** \(Y_j\), the final error is at most
\[
 SW\,2^{-r(r+1)/2}+\epsilon\sum_j|w_j|.
\]

| Use | r | W | Bias bound | Sum of absolute weights | Error at \(\epsilon=1/32\) |
|---|---:|---:|---:|---:|---:|
| Subset count | 7 | 1 | 0.086802 | 8.001975 | 0.336864 |
| Rank sums | 10 | 26,214,400 | 0.016954 | 8.223801 | 0.273948 |

These upper bounds use \(S=23,300,718\). They also cover the
[refined list](proth_cm58wraplogreuse.md). Rounding to the
nearest integer recovers the requested sum. For locations take
the least nonnegative residues of one-based survivor ranks to
powers 0 through 12 modulo the prime 26,214,401. Round each of
the thirteen projections before taking its residue. The
[Newton decoder](proth_cm58wraplogband.md) recovers up to
twelve prime positions from these sums. Larger counts can be
subdivided using the subset calculation.

## Cost of the readings

Starting with \(B_1(n)=1\) and processing indices in increasing
order, the semigroup identity gives
\[
 B_t(n)=B_{2t}(n)-\frac t2\!\!\sum_{ab=n,\ a,b>1}B_t(a)B_t(b).
\]
This avoids initializing the entire residue array when a
divisor index is available. The implementation builds that index
by checking potential small divisors through \(\sqrt X\) on the
[finite progression](proth_cm58wraplogband.py). At full scale
this loop grows exponentially with the exponent. Computing
each pooled reading cheaply is still open.

Eight reduced groups use odd exponents from 5 to 19 with 4 to
512 input slots. The original trial sieve leaves 323 labels.
All 331 prefix counts, including empty prefixes, agreed with
Proth. FLINT primality and exact rational evaluation by prime
factorization independently checked the labels. The rank decoder
recovered the exact positions in consecutive blocks of up to
twelve. Timings are medians of five runs for the seven-time
count. The exact rational controls and rank checks ran separately.

A second pass kept the index and omitted ordered pairs with
\(\min(a,b)^3>X\) at every step within each group. The 105 errors
all occurred on composites whose smallest prime factor cubed
exceeded X. For example, omitting \(5\cdot13\) and \(13\cdot5\)
at 65 leaves its normalized value equal to one every time.
The seven observations then exactly match a prime.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wraplogheat.py
~~~
