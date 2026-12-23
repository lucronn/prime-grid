# How many labels can small factors remove from the seven-grid column?

Trial division through 32,767 rules out **at least 208,594,438**
central labels at each of the two exponents in the
[seven-grid comparison](grid_seven_search.md). At least 194,987,969
labels per exponent also have even divisor-pair counts. The bounds
hold for every possible translation of the grid. They give counts
without computing the high-precision root or locating the individual
survivors. The subsequent [pixel screen](grid_seven_triples.md#applying-the-exclusions-at-prize-size)
calculates both translations and counts the actual survivors.
[Exact bound replay](grid_seven_sieve.py)

## Size of the remaining search

Take \(e=536870793\) or \(805306249\), \(m=(e-3)/2,\ r=m-28\).
In the column \(n=2^e-7x^2=1\bmod 2^r\) use the signed labels
\(x=1\bmod4,\ 3\mid x\). The central interval has \(n>2^{e-1}\).
The full interval has \(n>0\). Both tables give bounds **per exponent**.

A trial survivor has no prime factor through the cutoff.
The parity screen removes a label when a prime through the cutoff
occurs exactly once. The [class-number bound](grid_seven_search.md#distinct-prime-factors-forced-by-the-pattern)
shows that a match \(n=p s^2\) requires \(p>2^{53}\). Thus a small
prime appearing once proves even parity. Higher valuations are
left undecided in this screen.

The central interval contains 270,557,508 or 270,557,509 labels.

| Cutoff | Trial survivors at least | Trial survivors at most | Parities left at most |
|---:|---:|---:|---:|
| 8,191 | 28,713,468 | 62,689,496 | 76,849,744 |
| 16,383 | 20,861,606 | 62,118,953 | 75,904,248 |
| 32,767 | 13,473,018 | 61,963,070 | 75,569,539 |
| 65,535 | 6,218,768 | 61,963,070 | 75,563,572 |

The full interval contains 382,626,097 or 382,626,098 labels.

| Cutoff | Trial survivors at least | Trial survivors at most | Parities left at most |
|---:|---:|---:|---:|
| 8,191 | 41,928,023 | 87,594,744 | 107,432,539 |
| 16,383 | 31,093,667 | 86,699,716 | 105,985,928 |
| 32,767 | 20,916,039 | 86,365,597 | 105,344,989 |
| 65,535 | 10,935,117 | 86,357,975 | 105,293,919 |

The 32,767 screen removes over 77% of central candidates. An
exhaustive pass through the two central survivor sets still needs
at least **26,946,036** individual tests. To fit one 365-day
compute-year, the average budget is at most **1.171 seconds per
test**, even with the screen and setup free. At 65,535 the lower
bound is 12,437,536 tests, giving at most 2.536 seconds each.
These budgets concern an exhaustive pass. The probability of finding
a prime early and the runtime of a selective parity search are open.

## One translated pattern for both exponents

Put \(U=2^{r-1}\). The [lifted root](grid_seven_search.md#single-label-proof-and-the-size-of-the-missing-query)
gives \(x=x_0+3Uj\). The full interval length in \(j\) is
\(\sqrt{2^{63}/63}\), and the central length is
\(\sqrt{2^{62}/63}\). Taking floors and ceilings gives the stated
label counts. For any modulus \(Q\) coprime to six let
\(T=x_0/(3U)\bmod Q\). Then
\[
             n/U^2=2^{61}-63(j+T)^2\bmod Q .
\]
Only the translation changes between the two exponents. Seven
never divides \(n\), and neither do two or three. For every other
prime \(q\), roots exist precisely when \((14/q)=1\), since
\(2^{61}/63\) has square class 14. Each of the two roots is simple,
hence lifts uniquely modulo \(q^2\). In particular the two
exclusions per prime and their spacing are identical after translation.

## Uniform upper bounds

Consider any interval of \(N\) integer labels. Let \(B_q\) indicate a
forbidden condition. Its density over a complete period is \(g_q\).
Use the following costs \(v_q\) for the error on an incomplete period.

| Condition | \(g_q\) | \(v_q\) |
|---|---:|---:|
| \(q\mid n\) | \(2/q\) | 2 |
| \(q\parallel n\) | \(2(q-1)/q^2\) | 4 |

For squarefree \(d\), write \(B_d=\prod_{q\mid d}B_q\), and extend
\(g,v\) multiplicatively. The interval sum of \(B_d\) differs from
\(N g_d\) by at most \(v_d\). Indeed each first-power-only condition
is the difference of the two divisibility indicators at \(q,q^2\).
Expanding the products gives at most \(v_d\) signed residue classes
by CRT. Counting one class on an interval costs less than one in
absolute error. This argument works on any arithmetic progression
with step coprime to all active primes.

Use a Selberg square with
\[
 h_q=\frac{g_q}{1-g_q},\quad
 \sigma_q=1+\frac{v_q}{g_q},\quad
 T_0=\lfloor\sqrt{6N}\rfloor+1,\qquad
 y_d=\max(0,T_0-\sigma_d).
\]
Again extend \(h,\sigma\) multiplicatively on squarefree products
of active primes, including \(h_1=\sigma_1=1\). Set
\[
 H=\sum_d h_d y_d,\quad M=\sum_d h_d y_d^2,\quad
 L=\sum_d h_d y_d\sigma_d .
\]
The function
\[
 F(j)=\sum_d h_d y_d\prod_{q\mid d}(1-B_q(j)/g_q)
\]
equals \(H\) on every survivor. On the full CRT period, the
centered products for different \(d\) are orthogonal since there
is a prime in just one factor. Their mean squares are \(1/h_d\).
Thus \(F^2\) has period average \(M\).

Expand \(F=\sum_d \lambda_d B_d\). By the triangle inequality,
\(\sum_d|\lambda_d|v_d\le L\) since a product for \(d\) costs
\(\prod_{q\mid d}(1+v_q/g_q)=\sigma_d\).
In the square, \(B_dB_f=B_{\operatorname{lcm}(d,f)}\) and its
error is at most \(v_d v_f\). This proves the uniform bound
\[
                 \#\{\text{survivors}\}\le
                 \left\lfloor\frac{NM+L^2}{H^2}\right\rfloor .
\]
The taper is a choice of weights. Its support lies below 50,000
in \(\sigma_d\) throughout the calculation. The replay uses exact
rational arithmetic.

For the trial bound use divisibility at every active prime. For the
parity bound use \(q\parallel n\) through 47 and \(q\mid n\) above
47. Restore an upper bound of \(2\lceil N/q^2\rceil\) labels for each
active prime above 47 to cover its square multiples. Upper bounds
from smaller cutoffs also apply at larger ones.

## Uniform lower bounds on trial survivors

Partition the removed labels by their smallest prime divisor \(p\).
Each of its two roots modulo \(p\) gives a subprogression of length
at most \(J=\lceil N/p\rceil\). On it all smaller active primes
must be avoided. Apply the trial upper bound for an interval of
length \(J\) with cutoff \(p-1\). The new step is a unit at every
one of those primes. For the first ten active primes also take the
minimum with direct inclusion-exclusion
\[
 \left\lfloor J\prod_{q<p}(1-2/q)+3^k-1\right\rfloor ,
\]
where the product and \(k\) use only the \(k\) earlier active primes.
The error counts the nonconstant signed classes in the expansion.
Subtract twice each upper bound from \(N\). The resulting lower
bound uses the shorter possible interval size, while the upper
bounds use the longer.

The replay compared the translated congruence and both screens
against direct integer arithmetic on 2,737 smaller labels over
12 exponents. It checks both interval sizes with cutoffs 13, 47
and 127. The full replay took about 0.4 CPU seconds on one thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_seven_sieve.py
~~~
