# Wider quartic multipliers with one extra addition

## Protocol · December 20, 2026

Test the prime-researcher agent's fixed shear on the
[96-unit randomized primary](prime_norm_window_wheel_quarticmix.md)
and a deterministic 108-unit independent replay.
Allow odd \(|v|\le303,\ 3\nmid v,\ v\ne-1\).
Use the same starting exponent 83,048,202 and the
first \(2^{20}\) positions. Keep a prefix per multiplier.
Use the first two actual split fields among up to 256
certified moduli with order \(27\cdot2^{33}\). Skip
any uncovered multiplier. For 4, 5 and 6 threshold
bits use \(h=80\) and certify the last included and first
omitted exponent separately by the earlier rational
Bernstein test. Require the earlier deterministic bound
and carry, twist, proof, feedback and parity checks.
Compare a native-row control and the one-add shear.
Check the wider power-substitution argument.

Before deeper screening measure supply through 251
over the eligible prefixes. Count both the first
524,288 exponents and the full panel. Check periodic
flags by direct powers on deterministic probes.
For planning alone multiply the through-251 count
by the Mertens-product ratio for primes from 257
through 131,072. Advance to actual TF17 counting
only if the projected prefix has at least nine million
survivors within 786,432 offsets, enough to test a
shorter publication schedule. A gain requires net
savings at equal modeled odds after threshold reads,
setup, carry arithmetic and a larger proof replay.
No new primality labels or choice of predictor.

## Result

The five-bit shear supports 78,868,697 distinct raw
candidates within 524,288 offsets. The exact through-251
count there is 23,844,587. The deeper projection of
11,318,850 exceeds the nine-million planning gate.
The six-bit shear supports another 5.31 million raw
positions there. All six layouts cross the gate by
786,432 offsets, so the next experiment can price
them on one common TF17 sieve.

### Algebraic coverage

Write \(X=2^a,\ N=X^4+tX^3+vX^2+1\) where
\(t=(-1)^a s_v,\ s_v=\pm1,\ v+s_v=0\bmod3\).
The [quartic proof](prime_norm_window_wheel_quarticrows.md)
uses only odd \(v\), this congruence, \(u=tX+v\)
with \(|u|<X^2\) and \(u\ne2\) for the Euler
endpoints. Its rational-root, quadratic-factor and
signed-square exclusions apply to the entire new
grid. The power of two in \(N-1\) determines \(a\)
and \(u\) then determines the signed terms. All
labels reach 100 million decimal digits.

The agent extended the [power-substitution proof](prime_norm_window_wheel_quarticprice.md).
For a reciprocal root the modulus bound is now
\(\sqrt{305}\), by dividing its equation by the
square of the root when its modulus exceeds one.
The direct root bound is 18 since
\(18^4>18^3+303\cdot18^2+1\), with a decreasing
relative right side. Use the same putative unit
root with polynomial \(Z^4-qZ^3+bZ^2-cZ+1\)
and the same congruences for a prime power \(p\).
The arguments at three and seven and oddness of
\(b\) are unchanged. At five, \(|q|<8\), and the
trace equation forces \(5\mid b\) and \(q\ne0\).
For \(q=\pm5\), \(|25-2b|<13\) leaves only
\(b=15\). The required \(c=\pm13\) violates
\(|c|<8\).

At \(p\ge11\) the trace gives \(q=0\). The second
and third traces give \(|b|<4,\ |c|<3\), so
\(c=-t\). For \(p\ge17\), \(|b|<3\). As before,
\(b=-1\) has a rational root. For \(t=1\) the
Newton sums for \(b=-3,1,3\) at 11 are
\(-638,22,-572\) and at 13 are
\(-2093,-13,1651\). Negating \(t\) negates these.
The remaining \(b=1\) has trace 85 at 17, hence
a root of modulus at least \((85/4)^{1/17}\),
whose 19th power exceeds \(\sqrt{305}\).
This completes the odd-power check, with all
bounds verified using integers. The earlier
single fixed-divisor argument also applies.
Irreducibility supplies no individual prime labels.

### Range and reconstruction

Make the single integral replacement

\[
 A_2+tA_3=-C_0-2tC_1+C_4+tC_5-(v+1)C_6+tC_7.
\]

Interpolation can incorporate the forward change.
Recover \(A_2\) by subtracting \(tA_3\) after
signed lift. There is one additional signed wide
addition per inner site, with inverse absolute row
sum at most two. There are still four channels in
each of the two fields. A native control uses no
basis change. The 172 certified moduli examined
at order \(27\cdot 2^{33}\) furnished two split
fields for each of the 201 multipliers. Minimum
product exceeds \(.9999382\cdot2^{128}\).
The [field generator](prime_norm_window_wheel_quarticprice.py)
now accepts an optional multiplier collection.
Both lengths divide half the order and the twist
construction works for either sign.

Use the [two-carry Bernstein bound](prime_norm_window_wheel_quarticmix.md)
with exact sign, Frobenius and directional norms
for each row. The two signs give identical bounds.
The test scales with the continuous increasing
piecewise-linear height \(H\), so bisection locates
the width. Check the endpoint inequalities by
rational gap comparisons including the first
failure when one exists. The native 108 replay
uses the deterministic sign bound. Its largest
load over the entire panel is .098476 rounded up.

The last four native taps have absolute sum at most
607. With recoded top of magnitude at most two and
the coefficients of the reduced \(X^6\) below
\(2^{17}\), the top correction is bounded by
\(4\cdot607(2^{55}+1)+4\cdot2^{17}<2^{67}\).
The minimum radix over both lengths is \(2^{46}\).
For a scale of at most six the carry inequalities are

\[
 6(2\cdot2^{128}+2^{67})+2^{87}+2^{55}<2^{133},
 \qquad
 303\cdot 2^{87}+2^{50}+2^{56}<2^{96}.
\]

The same sparse feedback at blocks zero, two and
three preserves the .51 representative bound and
the unique terminal representative of minus one.
Allow eight signed corrections per exponentiation,
including the high term. The primary must be fixed
before the random threshold table. For fewer than
\(2^{24}\) primaries retain the \(2^{78}e^{-80}\)
first-error allowance and a deterministic base-six
proof recomputed independently from the beginning.

The replay checked 18,880 endpoint twists, 788
miniature squares over the physical fields and
3,168 small recoded steps for the sheared layouts.
Using stale parity changed 2,561 rows. Using the
old top trit gave 272 errors. The exact recomputed
controls all passed. These are arithmetic checks.
The full GPU execution cost is unmeasured.

### Supply

For each prime from five through 251, solve
\(v=-y^2-y^{-2}-s_v y\bmod p\) over one period
of \(y=(-2)^a\), repeat the bit mask and intersect
with the eligible prefix. All 3,216 sampled flags
agreed with direct polynomial evaluation. Use the
same prime-product ratio .4746926552 for planning
on every row. The second column counts nonempty
prefixes. The next three columns give exact survivors
at three lengths. The final column projects TF17
at the shortest length.

| Basis and bits | Rows | 524,288 | 786,432 | 1,048,576 | TF17 at 524,288 |
|---|---:|---:|---:|---:|---:|
| Native 4 | 113 | 14,679,972 | 19,696,955 | 23,759,541 | 6,968,475 |
| Native 5 | 147 | 19,068,888 | 25,623,678 | 30,925,390 | 9,051,861 |
| Native 6 | 159 | 20,621,328 | 27,682,112 | 33,423,953 | 9,788,793 |
| Shear 4 | 147 | 19,062,936 | 25,593,143 | 30,870,904 | 9,049,036 |
| Shear 5 | 184 | 23,844,587 | 31,980,785 | 38,605,502 | 11,318,850 |
| Shear 6 | 197 | 25,384,766 | 34,067,303 | 41,113,432 | 12,049,962 |

The byte gate's sufficient condition \(p>256|v|\)
holds throughout the deep scan above TF17. Exact
decoding must use the wider signed range and the
actual prefix of each row. At the assumed 320 GB/s,
each extra table bit adds 786,432 bytes per square,
or 2.4576 microseconds. A separately materialized
wide addition could overwhelm this gain. Keep the
[previous calendar](prime_norm_window_wheel_quarticfifo.md)
until a matched schedule includes the extra costs.

## Reproduction

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u prime_norm_window_wheel_quarticwide.py
~~~

The [replay](prime_norm_window_wheel_quarticwide.py)
used 3.57 CPU and 3.73 wall seconds on one M4
thread, peak RSS 45,121,536 bytes. No GPU or cloud.
