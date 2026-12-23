# Screening by change under an approximate half-turn

The later [rounding proof](erased_bits.md) tightens the composite
bound to below 66.928%. The [updated stopping rule](shift_budget.md)
allows 1.112 seconds per pair at the same 95% prime pass assumption.
The original calculation below records the earlier baseline.

A binary function of a modular square can be useful even when it predicts
the [original sign](cyclic_sign.md) only half the time. Let \(f_n\) return
a fixed sign from the modulus and a square. Put \(g(t)=f_n(t^2\bmod n)\).
Draw \(t\) uniformly modulo \(n\). Independently draw a shift \(s\)
uniformly from the \(L=(n+1)/2^{20}\) consecutive integers nearest \(n/2\),
starting at \((n+1-L)/2\). A successful pair has
\[
                 g(t+s)\ne g(t).
\]

* On every composite in the [Riesel pool](sieve.json), any such function
  succeeds on at most **75.1953125%** of pairs.
* A function succeeding on at least **95%** of pairs on each prime would
  suffice for the workload below. Its output can be wrong or noisy on
  individual squares. Fix its mapping before testing. Each call gets
  only its own square and \(n\).
* The price target is **216 milliseconds per pair** including generation
  and overhead. The positive control takes a modular square root. No
  fast replacement has reached the prime threshold.

## Why the composite bound holds

Write \(n=ab\) for coprime \(1<a<b\). Every surviving composite has such
a split with \(a>2^{27}\) by the [power exclusion](stream_signs.md).
Choose \(h=1\bmod a,\ h=-1\bmod b\). Then \(h^2=1\bmod n\) and
\(g(ht)=g(t)\). Write \(e_n(x)=\exp(2\pi i x/n)\) and
\(\widehat g(k)=\mathbb E_t g(t)e_n(-kt)\).
The weights \(|\widehat g(k)|^2\) sum to one and are equal at \(k\) and \(hk\).
The average product of signs is
\[
 C=\mathbb E_{t,s} g(t+s)g(t)
   =\sum_k |\widehat g(k)|^2\operatorname{Re}K(k),\qquad
 K(k)=\mathbb E_s e_n(ks).
\]
For nonzero \(k\), the centered representatives of \(k,hk\) cannot both
have magnitude below \(a/2\). Otherwise their congruence modulo \(a\)
makes them equal and \(b\mid2k\), a contradiction. At the larger
representative the geometric sum gives
\(|K(k)|\le n/(2L|k|)<1/128\).
Averaging the two bounds, including when the orbit has size one,
gives \(C\ge-(1+1/128)/2\), as the zero frequency contributes positively.
Thus the probability \((1-C)/2\) is at most \(385/512\).

A sufficient prime-side property is agreement outside a fraction
\(1/8192\) of inputs with any circle sign on \(t/n\) that is even,
changes sign after half a turn and has at most 128 jumps. Symmetries
are required away from the jump points. A shift misses the exact
half-turn by at most \(L/(2n)\). For each jump, at most \(L/2+2\)
grid points can touch or cross it, including endpoints. The two
arguments are individually uniform. A union bound gives failure
below \(128/2^{20}+2/8192<0.05\) at the target size.

## Exact small experiments

The [replay](shift_test.py) used the wider \(L=(n+1)/32\) so each
small example includes many shifts. It counted **209,823,088 pairs
per function** by summing over the actual output arrays with prefix
sums. Direct pair enumeration checked the first input. The six prime
inputs ran from 1,279 to 35,839. The two composite controls were
\(137\cdot199\) and \(173\cdot347\). The code checked the corresponding
finite-size composite bounds with those actual factors.

For the positive control, compute \(r=z^{(n+1)/4}\bmod n\) and take
\[
 f_n(z)=\operatorname{sgn}\cos(2\pi r/n)
         \operatorname{sgn}\cos(4\pi r/n).
\]
On prime inputs \(r=\pm t\) for \(z=t^2\). The second cosine makes the
match rate with the original sign differ from one half by just \(1/(2n)\).
Yet the shifted test succeeded on 95.309% to 95.312% of the pairs.
On the composite controls the rates were 49.975% and 50.001%.

| Function of the square \(z\) | Observed prime pass range |
| --- | ---: |
| Positive control | 95.309%–95.312% |
| Stop one squaring earlier | 49.886%–50.017% |
| First cosine on \(z\) | 50.059%–51.556% |
| First cosine on \(z^2\) | 49.958%–50.022% |
| Jacobi sign of \(z+1\), zero mapped to positive | 49.907%–50.035% |
| First cosine on \(z^{-1}\), zero for a missing inverse | 48.804%–50.049% |

A separate [fourth-moment calculation](power_readout.md) covers every
possible earlier stop, including the middle of the exponent. The
[record](shift_test.json) includes exact pair counts. The run took
0.47 seconds on a low-priority Mac CPU thread, excluding setup.

## Conditional cost of a predictor reaching 95%

Use seven million positions, with a score initially zero on each.
Add 1 on a successful pair and subtract 7 otherwise. Reject at or below
\(-10\), send a candidate to deterministic proof at 487 and drop
undecided candidates after 4,096 pairs. Use fresh independent draws
each round. For a given round, the [affine generator](stream_signs.md)
with independent seeds for starts and shifts supplies pairwise independent
draws across ranks. Reducing from \(b+160\) random bits for each draw,
with \(b=332192839\), adds less than \(2^{-159}\) in total variation
per pair. This fits inside the composite working bound \(p_0=0.752\).
Use \(p_1=0.95-2^{-159}\) on a prime.

Set \(r=6/5\) and write \(S\) for the score. On a composite \(r^S\)
is a nonnegative supermartingale since \(p_0r+(1-p_0)r^{-7}<1\).
At the bounded stopping time the chance of reaching 487 is at most
\(r^{-487}\). By a union bound the chance of any false pass is below
\(2^{-105}\). On a prime \(r^{-S}\) is a supermartingale with one-step
expectation factor \(p_1/r+(1-p_1)r^7<0.971\).
Thus rejection has probability at most \(r^{-10}\). Extending the
walk through all rounds regardless of the barriers bounds the timeout
probability by \(r^{487}(0.971)^{4096}<10^{-12}\), using Markov's
inequality on the inverse score exponential. Prime retention exceeds
83.8494%. Exact finite-state calculations checked the inequalities
at four pass rates with a shorter walk.

Each composite uses an expected number of pairs at most
\(16/(7-8p_0)<16.261\). Indeed the expected drift is at most
\(-(7-8p_0)\) and the final score is at least \(-16\). A workload
\(T\le4096\) has variance at most \(4096\mathbb E T\).
Charge every composite plus a full walk on the first prime, even
when the search ends earlier. Pairwise independence and Chebyshev's
inequality bound the chance of exceeding **125 million pairs**
by 0.003734. This bound holds conditionally on the locations of the primes.

Under the [independent prime model](quantum.md), at least one prime
occurs with probability at least 0.636993755. Credit only retaining
the first one. After subtracting overruns and false passes the model
gives a success lower bound of **0.530382294**, conditional on the
predictor and timing assumptions. As in the [sign budget](stream_signs.md),
allow 2,256,001 seconds each for a deterministic Lucas proof and independent
verification. These slots use Mersenne timings as placeholders.
The remaining 27,023,998 seconds allow 216.19 ms per pair including all
overhead. Each pair requires two function evaluations and their inputs.
A full modular square root would use essentially the whole long chain
on each evaluation.

## Costs of low-degree functions on primes

The following limits concern a prime \(p\) in the block. Take
\(D=2^{4000000}\). A deterministic predictor making up to 2,700,000
interval membership queries on polynomials of \(z\) of degree at most
\(D\), even adaptively, has shifted success below \(1/2+2^{-90000}\).
Another class with the same limit takes any Boolean function of up to
160,000,000 fixed Jacobi symbols of such polynomials modulo \(p\).

For intervals, a single indicator has normalized Fourier absolute sum
at most \(2+\ln p<2^{29}\), by summing the same geometric bound as above.
The complement is a circular interval too. Expand every decision path
in additive phases. For depth \(u\) the total absolute coefficient
weight is at most \(2^{30u}\). Each phase is a polynomial in \(t^2\).
For a fixed nonzero shift \(s\), a pair of phases has polynomial
\(A(t^2)+B((t+s)^2)\). It is constant only when both are constant:
otherwise the same nonconstant function would be invariant under
reflection about 0 and about \(-s\), hence under translation by
\(2s\). The degree is below \(p\). Constant pairs contribute the
square of a real sum, as the expansion has conjugate symmetry.
The classical Weil bound for complete additive polynomial sums bounds
all remaining terms in magnitude together by
\(2^{60u}\cdot2D/\sqrt p\).

For the \(v\) fixed symbols, ignore any identically zero polynomial.
Use arbitrary signs for zero replies first. The Walsh expansion has
absolute sum at most \(2^{v/2}\) by Parseval. Each pair gives a quadratic
character of a product of degree at most \(4vD\). If the product is a
square up to a constant, the sets of roots of odd multiplicity on the
two sides must coincide. They are invariant under the same two
reflections over the algebraic closure. Any nonempty translation orbit
has size \(p\), exceeding their degree bound. Thus both sets are empty
and each side is a square up to a constant. The corresponding main
term is again a real square. The quadratic Weil bound for nonsquares,
together with restoring zeros at the at most \(4vD\) exceptional
points per pair and allowing a separate zero convention, gives total
error at most \(2^v16vD/\sqrt p\). The integer checks in the replay
certify the two margins using the lower endpoint of the bit length.
These bounds concern the indicated features. They leave other types
of arithmetic open.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B shift_test.py
