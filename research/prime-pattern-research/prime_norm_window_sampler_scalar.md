# A single unweighted counter for the prime sampler

At exponent \(h=31000000\) a single ordinary count modulo a
shared random prime suffices. The [single cubic](prime_norm_window_sampler_project.md)
needs 26 bits per counter. The [168 segments](prime_norm_window_sampler_thin.md)
need 29 bits. A deterministic alternative uses one four-bit
counter at a time in 21 successive intervals. Every method keeps
the exact early eligibility bit through \(2^{26}\). The calculation
assumes Dirichlet GRH and delivery of the marks within the existing
proof and replay calendar. Producing the counts dominates the
unresolved cost.

## Size-biased modulus

Let \(C\) be the number of supplied positive integer hit indicators
at one address for \(2^{26}<d<2^h\). Mark an eligible position
when \(C=0\bmod q\). The wheel contains the primes through
\(2^{20}\). Whenever \(C>0\) an ordinary prime hit exists in
the tail as well. At a fixed address, the constant coefficient
ranges over \(K=2^{219000000}\) consecutive values with step
\(m\). For indices coprime to \(m\), each hit has probability
at most \(1/d+1/K\). All other indices give zero. The
[coprime harmonic estimate](prime_norm_window_sampler_stair.md)
gives
\[
  \mathbb E C\le V_+(h\ln 2+251)+2^h/K<870224 .
\]
This also bounds the mean after multiplying by eligibility.
Each segment of the full walk has the required uniform marginal
even after previous segments have been generated. Use the
unconditional full walk for all union bounds.

Set \(X=2^B,\ y=X/8,\ S=\sum_{y<q<X,\ q\ {\rm prime}}q\).
Choose a single \(q\) independently of the sample, with probability
\(q/S\). Draw two uniform \(B\)-bit words \(q,u\), accepting when
\(q>y\) is prime and \(u<q\). The first acceptance has precisely
the required conditional distribution. Allow 4,096 pairs and
charge a single failure probability \((1-S/X^2)^{4096}\).
Partial summation with the [prime count estimates](prime_norm_window_sampler_rotate.md)
gives
\[
 S=X\pi(X)-y\pi(y)-\int_y^X\pi(t)\,dt
 \ge \frac{X^2}{\ln2}\left(\frac1B-
                   \frac{1.25506\cdot65}{128(B-3)}\right).
\]
For any fixed positive count the sum of distinct admissible
moduli dividing it is at most their product, which is at most
the count. Thus false acceptance has probability at most
\(\mathbb E C/S\) at one address. For the single cubic, condition
on the chosen modulus, apply the affine selection certificate,
then average. For the short segments charge every possible
change on the entire list. The same reasoning for fixed
modulus \(2^B\) uses Markov at the first positive wrap.

| Schedule | Counter | Extra tape bytes at most | Net floor |
|---|---|---:|---:|
| Single | Random, 26 bits | 26,624 | .50174101 |
| Single | Random, 27 bits | 27,648 | .50703666 |
| Single | Fixed, 46 bits | 0 | .50179303 |
| 168 segments | Random, 29 bits | 29,696 | .50006510 |
| 168 segments | Random, 30 bits | 30,720 | .50178407 |
| 168 segments | Fixed, 52 bits | 0 | .50024873 |

For the segmented scalar count the exact early check can also
be absorbed into \(C\) by counting all indices from two. The
same harmonic bound already covers them. The single cubic
certificate requires the early bit for its mixed moments.
The [replay](prime_norm_window_sampler_scalar.py) checked
20,480 small integer mass inequalities. On a seeded CPU pilot,
256 draws at 26 bits averaged 3.90 microseconds apiece and
256 at 30 bits averaged 4.43 microseconds. These are setup
timings. An independent interval calculation reproduced
the 26-bit and 30-bit floors.

## The first occupied interval

Take a band \(2^u<d\le 2^v\), with \(u<v\le2u\).
If every earlier band is empty, any hit here is a prime hit.
Indeed two prime inputs above \(2^u\), including a repeated
one, have product above the endpoint. The first occupied
band can therefore be missed by a counter modulo \(b\) only
if at least \(b\) distinct prime hits occur in that band.
The hit count at later bands is immaterial.

For \(bu\ge H=332192840\) the event is impossible by label
size. Otherwise put \(a=u\ln2,\ c=v\ln2\) and
\(j=\min(b,\lfloor(219000000-256)/v\rfloor)\). The
[product bounds](quadratic_line_radius_strip_square_budget.md)
give a reciprocal prime sum at most
\(L=\ln((c+1/(2c))/(a-1/(2a)))\).
Each set of \(j\) distinct primes prescribes one residue
of the first coefficient. The reciprocal sum of their products
is at most \(L^j/j!\). There are at most \(2^{jv}\) products,
and each event with \(b\) hits supplies at least \(\binom bj\)
sets. Thus the probability of a first wrap here is at most
\[
          \frac{L^j/j!+2^{jv}/K}{\binom bj}.
\]
This proof charges the whole event without assuming independence
of hits or conditioning on survival.

Starting at \(u=26\) and doubling to \(h\) takes 21 bands.
Summing the bounds gives less than \(1.027\cdot10^{-10}\)
per position at modulus 16. The single cubic net exceeds
.50880431 and the segmented net exceeds .50124560. For a
schedule beginning directly at the wheel see the
[stopped cost calculation](prime_norm_window_sampler_meter.md).

If all band sums are available together, a random Toeplitz
matrix over a prime field of order \(b\) with \(s\) rows
compresses them. A nonzero word maps to zero with probability
\(b^{-s}\) since its first nonzero coordinate gives a triangular
system on \(s\) fresh diagonals. Allow \((s+20)b/2^{128}\)
for rounding the diagonal words and charge the projection
only on eligible addresses. Over that field the product of
the \(s\) zero indicators \(1-Y_i^{b-1}\) has degree at most
\(s(b-1)\) in the supplied inputs. With \((b,s)=(13,7)\)
the single cubic net exceeds .50124143. With \((17,9)\)
the 168-segment net exceeds .50170612. Neither the stored
residue size nor the degree measures query acquisition time.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_sampler_scalar.py
~~~
