# What nearby coefficients reveal about the grid

Twenty entries in the [11,459,326-position mask](grid_return_rows.bits)
have verified divisors between 81,013 and 243,011. Removing these
leaves **11,459,306 positions** relative to that baseline. The replay
exports their zero-based sorted row, column and divisor as
[EXCLUSIONS](grid_return_derivative.py). The calculation took 0.30 CPU
seconds in one run.

The [prime-count coefficient](grid_return_binom.md) has a long zero
interval before it. After it, neighboring coefficients give exactly
the binomial moments of the prime entries. A weighted read recovers
the count from these moments. It still needs the distant trits.

## Checking the labels where early moments vanish

Write \(m=332192810,\ n=1+2^m d,\ d=ab\), with a and b on the
sorted grid axes. In the coefficient formula the exponent is
\(\beta_n=(2n-1)/(a_n n)\) with \(a_n\) a power of two. Thus
\[
 v_n=v_3(\beta_n)=v_3(1+2^{m+1}ab)\ge1.
\]
The first positive binomial moment that is a unit modulo three has
index \(3^{v_n}\), by Lucas's theorem. To locate every label with
\(v_n\ge11\), store columns by their residue modulo \(3^{11}\).
For each row look up \((-2^{m+1}a)^{-1}\) and compute the exact
valuation of every match.

| Valuation | Original grid | Saved mask | After extra tests |
|---:|---:|---:|---:|
| 11 | 572 | 130 | 115 |
| 12 | 190 | 37 | 35 |
| 13 | 61 | 16 | 13 |
| 14 | 21 | 3 | 3 |
| 15 | 8 | 1 | 1 |
| 16 | 2 | 0 | 0 |
| 17 | 1 | 0 | 0 |

I tested the 187 retained entries in these rows of the table against
the primes between \(2^{16}\) and \(2^{18}\). The replay independently
checks primality of each reported divisor and \(d2^m+1=0\bmod q\).
All twenty entries are set in the saved mask. The replay also
checked the 187 against the 30 previously used comparison witnesses.
Four earlier finds with divisors 7,703, 8,669, 9,833 and 46,601 had
already been excluded by that mask. This narrow screen gives no
estimate of prime density for other valuations.
[Baseline and control divisors](grid_return_mixed.md#extending-the-product-grid)

## Coefficients on both sides

Use the earlier \(W=1+X,\ C=268435456,\ J=209590585,\)
\(\gamma=-3^{C-J}/(3^C-1)\). Put \(E=(2^{360}-1)2^{m-1}\),
\(K=3^{E-16}\), and
\[
 g_n=W^{\beta_n+\gamma}-W^{\beta_n},\qquad
 [X^K]g_n=[n\text{ prime}]\pmod{3^{17}} .
\]
Every ordinary derivative of \(g_n\) evaluated at zero vanishes
modulo \(3^{17}\), since falling factorials are integer polynomials
and \(v_3(\gamma)=58844871\). The following statements hold for
individual coefficients, before multiplying by a factorial.

**Below K.** For \(1\le l\le3^{E-478026100}\), both individual
binomials at index \(K-l\) are zero modulo \(3^{17}\).
Write either top as \(U/V\), where \(0<U<V<2\cdot3^{C+J}\) and
\(3\nmid V\). For every \(E-32\le h\le E-16\) we have
\(V(l+1)<3^h\). The least residue of the top modulo \(3^h\) is
at most \((U+(V-1)3^h)/V<3^h-l\). This is smaller than the
corresponding residue of \(K-l\). All 17 cuts therefore borrow
in subtraction. Kummer's theorem on arbitrarily long nonnegative
ternary truncations gives the result by continuity.

**Above K.** For \(0\le l<3^{58844855}\),
\[
 [X^{K+l}]g_n=[n\text{ prime}]\binom{\beta_n}{l}\pmod{3^{17}} .
\]
Indeed
\(\binom{\alpha}{K+l}\binom{K+l}l
 =\binom{\alpha}K\binom{\alpha-K}l\).
For positive l a change in the top by a multiple of \(3^A\)
changes a binomial at l by a multiple of
\(3^{A-\lfloor\log_3 l\rfloor}\), by Vandermonde's identity and
\(\binom{z}j=(z/j)\binom{z-1}{j-1}\). Apply this first to K,
then to \(\gamma\). The factor on the left becomes one, and the
second factor on the right becomes \(\binom{\beta_n}l\) for both
tops. This gives the claimed expression on subtraction.

## A weighted count with positive offsets only

For each retained n let \(b_n=3^{v_n}\) and
\(w_n=\binom{\beta_n}{b_n}^{-1}\bmod3^{17}\).
For any selected subset of the survivors the exact count is the
least residue of
\[
 \sum_{v=1}^{15}
 [X^{K+3^v}]\!\!\sum_{n:\ v_n=v} w_n g_n\pmod{3^{17}} .
\]
Every weight needs at most 32 initial trits of its top, by the
same precision bound. The largest offset is \(3^{15}=14348907\).
This limit is sharp for linear recovery from positive offsets with
integral 3-adic weights required to handle arbitrary zero-one hit
assignments on the surviving labels. The still unresolved entry
at row 4,201, column 7,464 has valuation 15. Its contribution at
all smaller positive offsets is zero modulo three, so those
measurements cannot distinguish a single assigned hit there from
no hits modulo three.

The replay also compared the rational products literally at 16
neighboring positions for two small sign tests at precision \(3^2\).
Both predicted the appropriate moments. Evaluating the weighted
count with the existing factorial reduction still requires the
long modular power. The 20 exclusions came from focused trial
division on the high-valuation subset.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_return_derivative.py
~~~
