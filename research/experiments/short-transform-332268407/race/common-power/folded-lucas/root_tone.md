# Extracting a root estimate with a classical Fourier transform

On two small primes, **510 of 512** trials recovered a root distance
to within \(1/64\) of the modulus from 1,024 synthetic noisy signs.
The sign tables had 60.04% accuracy and repeated inputs always received
the same answer. The four arithmetic substitutes below hit that tolerance
only **31 to 40 times out of 512**. The synthetic tables use known
roots. Constructing a fast predictor for new candidates remains open.
[Simulation](root_tone.py) · [Recorded trials](root_tone.json)

A separate [nearest-word decoder](root_word.md) with 320 distinct
probes reaches at least **93.79%** prime passes at 65% independent
sign accuracy. The one-year model allows **1.931 seconds** per trial,
about **6.036 ms per probe** including its share of all overhead.
[Cost calculation](root_tone_bound.py) · [Schedules](root_tone_bound.json)

## A one-row experiment

The scorer draws \(t\) uniformly modulo \(n\) and keeps the target
\(D(t)=\|t/n\|\), with distance measured to the nearest integer.
The decoder gets the square \(z=t^2\bmod n\). For \(1\le j\le J\)
ask for a sign \(F(j^2z\bmod n)\) predicting
\(\operatorname{sgn}\cos(2\pi jt/n)\). Use the largest real Fourier
component of the signs on the grid \(\ell/(8J)\) between 0 and 1/2.
Insert a zero at index 0 before padding. The real part matters because
the cosine has a known starting phase. Score success if the reported
grid location is within \(1/64\) of \(D(t)\).

On the [30-bit sieve](paired_band.md), each composite has a nontrivial
square root of unity \(h\) from a coprime split. Exchanging \(t,ht\)
preserves all labels. The [arbitrary-estimate bound](bin_tolerance.md#exact-composite-bound)
at tolerance \(\epsilon\) is
\[
       p_0=1/2+4\epsilon-8\epsilon^2+10^{-8}.
\]
At \(1/64\) this is **56.054689%** rounded up. It applies even if the
decoder uses the modulus and its entire transcript jointly.

### Measured successes out of 512

Each column uses 256 draws per prime at 241,663 and 364,543. On each
prime the synthetic binary table assigns one fixed random sign flip
per distinct square at the indicated noise level. It is reused across
all draws and lengths. These numbers characterize the decoder under
the constructed errors. They give no estimate of performance on a
100-million-digit prime.

| Source of the sign | 64 | 128 | 256 | 512 | 1,024 |
|---|---:|---:|---:|---:|---:|
| Synthetic 60% accuracy | 116 | 177 | 279 | 416 | 510 |
| Synthetic 65% accuracy | 232 | 341 | 476 | 510 | 512 |
| Synthetic 70% accuracy | 358 | 459 | 510 | 512 | 512 |
| Synthetic 75% accuracy | 463 | 509 | 512 | 512 | 512 |
| Exact sign | 512 | 512 | 512 | 512 | 512 |
| Cosine sign of the square itself | 27 | 23 | 23 | 27 | 33 |
| Integer root of the scaled square | 45 | 36 | 30 | 36 | 40 |
| Quadratic character of the square plus three | 31 | 30 | 29 | 41 | 31 |
| Modular power stopped one square early | 30 | 32 | 32 | 30 | 31 |

For the integer guess take \(\lfloor\sqrt{16y\bmod n}\rfloor\) on
each label \(y\). Return positive for residues 0 and 3 modulo 4. The
early guess takes the cosine sign of \(y^{(n+1)/8}\bmod n\). Zero
in the character test is assigned positive. On a composite control
\(439\cdot449\), supplying the mean of the two distinct root-pair
cosines using its known factorization gave 132/256 at length 1,024.

### A 60% predictor that fails

Replace the true sign at \(x=t/p\) by
\(\operatorname{sgn}\cos(2\pi\cdot5x)\). This is even and defines a
fixed answer for each square. On the first quarter-turn it agrees
on lengths \(1/20\) and \(1/10\). Reflection and half-turn symmetry
give 60% accuracy over a full turn. On the two finite grids it agreed
on **363,726 out of 606,206** positions. The observations systematically
encode the frequency of \(5t\). In the 1,024-probe experiment there
were only **28 out of 512** successful estimates of the frequency of
\(t\), despite virtually the same sign accuracy as the 510-hit table.

An independent implementation packed the template bits, counted XOR
disagreements and drew uniformly from ties. It checked the distances
on a sample directly against unpacked arrays. The resulting numbers
of successes out of 512 trials use fresh nonzero roots on both primes
and the tighter tolerances \(1/(2J)\).

| Probes | Fresh independent flips | Fixed random table | Fifth harmonic | Integer guess |
|---:|---:|---:|---:|---:|
| 320 at 65% synthetic accuracy | 495 | 501 | 4 | 2 |
| 640 at 60% synthetic accuracy | 476 | 473 | 0 | 0 |

Only the first two columns use the indicated synthetic accuracy. The
fifth harmonic uses the same rule at both lengths. The 320-probe code
also has a separate [90.26% guarantee](root_word.md#conditional-accuracy-lower-bounds)
with 1,920 templates when every prediction is at least 65% correct
conditional on the root and preceding transcript. This assumption
allows some dependence and excludes the fifth-harmonic example.

## A guarantee for fixed predictor errors

The following variant avoids an independence hypothesis on signs
within the trial. Let \(g(x)=F(x^2\bmod p)\) be real, \(|g|\le1\),
for a fixed predictor on a prime. Use normalized Fourier coefficients
\(\widehat g(h)=p^{-1}\sum_x g(x)e(-hx/p)\), with
\(e(v)=\exp(2\pi i v)\). The two hypotheses are
\[
  c=|\widehat g(1)|\ge c_0,\qquad
  \sum_{h\notin\{-1,1\}}|\widehat g(h)|^4\le c_0^4/1000.
\]
The second controls other peaks, including a constant bias. The one-row
synthetic sign tables need not satisfy these stronger spectral conditions.
One control function on the prime squares uses
\(0.52\cos(2\pi x/p)+0.45s(x^2)\) with a fixed random sign table \(s\).
Both control primes met the \(c_0=0.25\) conditions numerically, with
64/64 hits on each in the four-row experiment.

Draw an independent uniform offset \(b_i\) per row, with common uniform
slope \(t\). Supply only the labels \((b_i+jt)^2\bmod n\) to the
predictor. They can be generated by second differences, starting
with \(b_i^2,(b_i+t)^2\) and adding \(2t^2\) to the first difference
at each step. Multiplication of **every** offset and the slope by
\(h\) preserves the transcript on composites. Consequently the same
composite bound applies.

Set \(L=3J\) and draw a grid displacement \(U\) uniformly from
\(\{0,1/n,\ldots,(n-1)/n\}\), independently of all roots. Use
\(\nu_\ell=(\ell+U)/L\) and calculate
\[
 Z_{i\ell}=J^{-1}\sum_{j=0}^{J-1}g(b_i+jt)e(-j\nu_\ell),\qquad
 P_\ell=\prod_{i=1}^{B}\min(1,|Z_{i\ell}|^2/T).
\]
Return \(\|\nu_\ell\|\) at a maximum of \(P_\ell\), breaking ties
by total power. The tolerance is \(d/J\) and the clipping threshold
is \(T=(a c_0)^2\). The table gives certified bounds with ideal
arithmetic. The timing targets include the cost of reaching
the rounded-down pass rates in the [schedule record](root_tone_bound.json).

| \(c_0\) | \(J\) | Rows \(B\) | \(d\) | \(a\) | Prime pass at least | Composite pass at most | Budget per label |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.400 | 512 | 3 | 8 | 0.70 | 89.88% | 56.06% | 793.8 µs |
| 0.300 | 1,024 | 3 | 12 | 0.72 | 89.37% | 54.58% | 423.7 µs |
| 0.250 | 1,024 | 4 | 12 | 0.61 | 87.15% | 54.58% | 273.9 µs |
| 0.200 | 2,048 | 4 | 16 | 0.69 | 88.48% | 53.08% | 157.8 µs |
| 0.125 | 4,096 | 4 | 24 | 0.69 | 84.28% | 52.32% | 61.0 µs |

### True frequency

Write \(D_J(v)=J^{-1}\sum_{j<J}e(jv)\). In the bin nearest
\(t/p\) on the circle the first Fourier harmonic contributes
\(A_i=\widehat g(1)e(b_i/p)D_J(\delta)\), with
\(\delta=t/p-\nu_\ell\bmod 1\) centered. The error \(\delta\)
is the centered representative of \(Lt-pU\bmod p\), divided
by \(Lp\). Thus it is independent of \(t\), and
\(|A_i|\ge c\,\mathrm{sinc}(1/6)=3c/\pi\), where
\(\mathrm{sinc}(u)=\sin(\pi u)/(\pi u)\).

Orthogonality over \(b_i\) removes cross terms. Averaging over \(t\)
for each remaining harmonic \(h\ne1\) gives
\(\mathbb E|D_J((h-1)t/p+\delta)|^2=1/J\), since \(p>J\).
So \(\mathbb E|Z_{i\ell}-A_i|^2\le(1-c_0^2)/J\). Completing a
square gives
\[
  \min(1,|Z|^2/T)\ge 1-\frac{|Z-A|^2}{|A|^2-T}\quad(|A|^2>T).
\]
The rows are independent conditional on \(t,U\). Jensen's inequality
therefore lower-bounds the expected score of the true bin by
\[
       \left(1-\frac{1-c_0^2}{J((3c_0/\pi)^2-T)}\right)_+^B.
\]

### Competing frequencies

A far bin is at distance at least \(d/J\) from both \(t/p\) and
\(-t/p\). Its two fundamental harmonics contribute at most
\(2c^2/(9d^2)\) to the conditional second moment, since
\(\sin(\pi d/J)\ge3d/J\) in the table. For all remaining harmonics
put \(w_h=|\widehat g(h)|^2,\ W=\sum w_h\), and
\[
 \xi_\ell=\sum_{h\ne\pm1}w_h|D_J(ht/p-\nu_\ell)|^2-W/J .
\]
Summing over the grid gives \(\sum_\ell\xi_\ell=0\). Also
\[
 \mathbb E\sum_\ell \xi_\ell^2=
 \frac{2L}{J^4}\sum_{s=1}^{J-1}(J-s)^2\sum_{h\ne\pm1} w_h^2.
\]
Indeed the window power has Fourier coefficients \((J-|s|)/J^2\)
for \(|s|<J\). The grid kills unequal frequency differences because
\(L\ge2J-1\). For \(s\ne0\), averaging over \(t\) then kills
unequal harmonics. The simulation verified both moment formulas
over 23,652 grid positions, using literal Fourier matrices.

Let \(m_0\) be the larger endpoint value of
\((1-2v)/J+2v/(9d^2)\) on \(c_0^2\le v\le1/2\). For every far bin,
conditional independence gives
\(\mathbb E[P_\ell\mid t,U]\le\min(1,(m_0+\xi_\ell)/T)^B\).
The argument is nonnegative even on near bins. With \(r=m_0/T<1\)
and \(x\ge0\),
\[
 \min(1,x)^B\le r^B+Br^{B-1}(x-r)+
 \frac{1-r^B-Br^{B-1}(1-r)}{(1-r)^2}(x-r)^2.
\]
The Taylor remainder of \(x^B\) divided by \((x-r)^2\) increases
up to \(x=1\), by the integral remainder formula. Beyond one the
quadratic increases. Sum over all bins to cancel the linear term
and apply the moment identity. On failure at least one far score
is at least the true-bin score. Thus subtracting the expected sum
of far scores from the expected true score gives the pass bounds.

## Campaign costs and arithmetic

The [320-probe sign code](root_word.md) uses a different model of
the errors. Every row below assumes independent symmetric flips on
distinct labels at the indicated rate on every prime. Each sign
budget is the complete trial allowance divided by its probe count.

| Sign accuracy | Probes | Required trial pass | Trial cap | Seconds per trial | ms per sign |
|---:|---:|---:|---:|---:|---:|
| 65% | 256 | 86% | 21,511,464 | 1.2553 | 4.9035 |
| 65% | 320 | 93% | 13,980,956 | 1.9314 | 6.0357 |
| 60% | 512 | 75% | 48,697,176 | 0.5545 | 1.0830 |
| 60% | 640 | 85% | 22,433,808 | 1.2036 | 1.8807 |

The [128-probe timing](root_tone_stream.md) includes generating the
related inputs and computing their bit parities. A communication
bound in that note rules out using the parity bits to reach the
needed accuracy even with an arbitrary decoder.

The replay uses the [likelihood walk](bin_tolerance.md#stopping-and-time-accounting)
with a binomial timeout bound from [the root schedule](root_budget.md).
Each rank gets at most 2,048 trials. Round shared setup costs are
provisionally 10 seconds per large square, one for a single row starting
at zero and \(2B+1\) for independent offsets. In the latter case
form the squares of the slope seed, the \(B\) offset seeds and the
\(B\) sums before reducing to candidates. The sums can have one extra
bit. Multiplication by the [shared scale](crt_draw.md) is linear.
For two ranks the [total variation allowance](crt_cost.md#pairwise-distribution)
is \(2048(B+1)2^{-160}\) using independent seeds, counting \(B=0\)
for zero offsets. Private grid shifts or predictor coins are fresh.

The schedule uses the first two prime locations, allows 16 primes
in charging work, and reserves 0.2% overrun probability by the
second-moment bound. The model reserves 27,023,977 seconds for
screening after the sieve, one proof and an independent verification.
Every recorded row clears 50% under its assumptions. The prime-density
model, full-size timing and existence of the predictor remain unverified.
All advanced candidates still require a [deterministic proof](proof.md).

    rtk proxy nice -n 19 python3 -B root_tone.py
    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B root_tone_bound.py
