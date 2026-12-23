# Time allowances under the tighter composite bound

For a 95% prime pass rate, the [shifted-pair screen](shift_test.md)
can spend **1.112 seconds per pair**, about 5.14 times the previous
216.19 ms allowance. At 79.16% it can spend **170.17 ms per pair**.
Each allowance includes two sign evaluations, both squares, random
sampling, candidate selection and all other screening costs.

These are conditional one-year targets. The [complete root](shift_test.md)
and [one-bit reconstruction](erased_bits.md) supply the respective
prime pass rates using long modular exponentiations. Meeting the
allowances requires a cheaper predictor. [Code](shift_budget.py) ·
[Certified bounds](shift_budget.json)

| Quantity | 95% prime pass | 79.16% prime pass |
| --- | ---: | ---: |
| Candidate positions | 6,900,000 | 12,000,000 |
| Score change for pass, fail | +1, −5 | +4, −11 |
| Reject at or below | 0 | −9 |
| Advance at or above | 280 | 2,300 |
| Round limit per candidate | 1,024 | 8,192 |
| Prime retention lower bound | 0.699999993 | 0.404730493 |
| Mean pairs per composite, upper bound | 3.491150 | 13.149410 |
| Campaign pair cap | 24,300,000 | 158,800,000 |
| Workload overrun upper bound | 0.000074509 | 0.000388589 |
| Modeled discovery and verification lower bound | 0.502921703 | 0.502612631 |
| Microseconds per pair rounded down | 1,112,098 | 170,176 |

Both rules bound the chance of any composite advancing by \(2^{-110}\).
The proof slots and model of prime locations enter only the final
campaign calculation.

## Draws and score rule

Use the first indicated number of [sieve survivors](sieve.json).
Fix a binary sign function of a square and the candidate modulus \(n\).
A pair passes if the signs on \(t^2,(t+s)^2\bmod n\) differ, with
\(t\) uniform modulo \(n\) and \(s\) uniform on the central
\(L=(n+1)/2^{20}\) residues. For a composite with a coprime split
\(n=ab,\ 2^{27}<a<b\), the [rounding argument](erased_bits.md#composite-inputs)
bounds the pass probability by
\[
  2/3+(a+b)/(3L)<2/3+1/384+2^{-160}.
\]
Indeed \(b>\sqrt n>2^{180}\). Reduction from independent uniform
\(B=332192839+160\) bit words to \(n\) and \(L\), with the shift
offset added afterward, costs less than \(2^{-159}\) in total variation.
Thus we may use 0.670 on composites and subtract \(10^{-9}\) from each
prime pass assumption. The one-bit construction has
\(19/24-2^{-19}>0.7916\).

Scan candidates in order. Start the score at zero. After each pair
apply the stated increment, **then** check both barriers. Advance the
first candidate reaching the high barrier to deterministic Lucas proof
and independent verification. Reject on reaching the low barrier or
on exhausting the rounds without advancing. End the campaign on an
advance, exhaustion of the list or exhaustion of the total pair cap.

## Four independent rank streams at a time

To obtain joint independence at any four candidate positions, extend
the [affine generator](stream_signs.md) to a cubic. In each round,
for each of start and shift, take four fresh independent uniform
coefficients modulo \(2^{B+69}\). At rank \(i\), evaluate
\[
  c_0+c_1 i+c_2 i^2+c_3 i^3\bmod 2^{B+69}
\]
and take the high \(B\) bits. A round here means the local pair number
on a candidate. Reuse that round's coefficients across ranks. The two
sets of four coefficients total 332,193,068 random bytes per round.
Storage or retrieval of these shared coefficients counts toward the
time allowance.

All ranks are below \(2^{24}\). For four distinct ranks, each
Lagrange denominator \(\prod_{j\ne i}(i-j)\) has 2-adic valuation
at most \(3\cdot23=69\). Thus the interpolation polynomial
\[
        2^{69}\prod_{j\ne i}(X-j)\bigg/\prod_{j\ne i}(i-j)
\]
has well-defined coefficients modulo \(2^{B+69}\) after canceling
powers of two and inverting the odd part. Adding it to the random cubic
increments exactly one high word by one modulo \(2^B\), preserving
the joint law. Invariance under all four increments implies exact
uniformity on all four words jointly. Fresh coefficients each round
give the same independence for the four complete random tapes.
This permits both a fourth-moment workload bound and credit for the
first four actual primes in a fixed candidate list.

## Finite walks with directed rounding

For each score \(s\) still live at step \(j\), move its probability
mass to \(s+\text{gain}\) and \(s-\text{loss}\) in proportions \(q,1-q\).
Remove mass at the two barriers and drop remaining live mass after
the final step. This computes advancement probability, including the
round limit. Increasing \(q\) only makes advancement more likely by
coupling every pair to a common uniform random variable.

For composite workload bounds charge a full round limit \(R\) to
any advancement or timeout and charge each rejection its actual step
number. This charge \(T\) dominates actual work and is monotone in
each pair outcome. Replacing a failure by a pass can delay rejection
or cause advancement, which is already charged \(R\). Therefore we
can compute upper bounds on advancement and moments of \(T\) at the
composite endpoint alone.

The program represents each mass as an integer times \(2^{-240}\).
It rounds each outgoing branch up on composites and down on primes.
The recurrences have nonnegative coefficients, so rounding propagates
in the same direction at all later steps. At each rejection step
\(j\) the mass contributes \(j^d\) times its weight to moment \(d\),
and all other outcomes contribute \(R^d\). The upper bounds on second
and fourth moments are 31 and 23,210 for the first rule, 901 and
39,363,798 for the second. Multiplying the upper advancement probability
by the number of positions gives the campaign false-pass bound.

## Work through the first four primes

Fix all prime locations. Charge all composites in the list, including
ones beyond a possible early stop, and \(4R\) pairs for the first four
primes or as many as occur. Write \(N\) for the position count and
\(m_1,m_2,m_4\) for the computed upper bounds on raw composite moments.
For \(Y=T-\mathbb ET\), \(\mathbb EY^2\le m_2\) and
\(\mathbb EY^4\le 2m_4\) since
\(|T-\mathbb ET|^4\le T^4+(\mathbb ET)^4\).
Four-wise independence cancels terms with singleton indices in the
fourth moment of the sum. Only fourth powers and pairs of squares
remain. Thus the chance the charge exceeds the cap \(C\) is at most
\[
           \frac{2Nm_4+3(Nm_2)^2}{(C-4R-Nm_1)^4}.
\]
The replay uses the unrounded integer mass bounds in this expression.
It suffices to budget through the first four primes because the
success event below credits only those four.

Under the [independent location model](quantum.md), use per-position
density \(d=144762167/10^{15}\) and let \(X\sim\mathrm{Binomial}(N,d)\).
A larger density increases the chance of reaching each successive
prime. For retention lower bound \(r\), the probability at least one
of the first four primes advances in its own uncensored campaign tape
is bounded below by
\[
 \mathbb E[1-(1-r)^{\min(X,4)}]
     =\sum_{j=0}^3 r(1-r)^j\Pr(X>j).
\]
Each individual walk still has its stated round limit. The formula
uses independence of the four tapes conditional on prime locations.
Subtract the workload overrun and every false advance by union bound.
The resulting probabilities in the table assume both proof slots
suffice for a retained prime.

As in the [original timing model](stream_signs.md), reserve 2,256,001
seconds each for proof and independent verification. These are
extrapolations from Mersenne timings. Dividing the remaining 27,023,998
seconds of a 365-day year by \(C\) gives the pair allowances.

## Replay

The [small controls](shift_budget.py) enumerate all 4,096 bit strings
for each of six reduced walks and check both rounding directions on
advancement and all three moments. They verify 7,280 interpolation
polynomials on four-element subsets of 16 ranks. The full probability
recurrences, interval arithmetic for prime counts and small controls
took 0.70 seconds on a low-priority CPU thread.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B shift_budget.py
