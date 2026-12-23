# Four first hits from an unsieved series

Take \(m=332192808\), \(B=2^m\), \(N_u=1+Bu\) for odd \(0<u<2^{28}\).
This gives \(2^{27}\) candidates with 100,000,000 to 100,000,008 digits.
The calculation below needs only the first nonzero coefficient in each
of four residue classes. The main open operation is finding those
coefficients at this precision.

## Allowing false positives

In \(\mathbf F_2[[q]]\), define
\[
 t=\Delta(q)=\sum_{x>0\ {\rm odd}}q^{x^2},\qquad
 W(t)=\sum_{a\ge1} t^{4^a},\qquad F(q)=tW(t).
\]
By Frobenius, the coefficient of \(q^N\) in \(F\) is the parity of the
number of positive representations \(N=x^2+y^2\) with \(x\) odd and
\(y\) even. Every positive even \(y\) has a unique form \(2^a z\)
with \(z\) odd. This drops both the coprimality test on the coordinates
and the need for a precomputed list of eligible multipliers.

Our inputs are 1 modulo 8 and nonsquare. A square root would be
\(\pm1\bmod 2^{m-1}\), too large unless it is 1. On nonsquares
\(N\equiv1\bmod4\) the parity also equals \(\tau(N)/2\bmod2\),
where \(\tau\) counts positive divisors. In fact the two-square
formula gives half the sum of the mod-4 character over all divisors,
as each representation contributes eight signed and ordered pairs.
In a divisor pair \(d,N/d\) the characters agree, so each pair
contributes 1 modulo 2.

This parity is odd exactly when a single prime exponent is 1 modulo 4
and all other exponents are even, by factoring \(\tau(N)\). Thus every
prime hits. The extra hits are precisely \(p^{4a+1}v^2\) with \(p\)
prime and \(p\nmid v\), excluding \(p\) itself. To accept an index,
use a Proth proof with a base of Jacobi symbol \(-1\) modulo \(N_u\).
Here \(u<B\), so a congruence \(a^{(N_u-1)/2}=-1\bmod N_u\)
proves primality. A nontrivial common factor or a failed congruence
with that Jacobi symbol proves compositeness.

## An exact quadratic recurrence for the shift by one

Set \(f(z)=z/(1+z)^2\), \(L=2^{i+1}\), and
\[
 x_i=\sum_{k\in\mathbb Z} f(q^{1+2Lk}).
\]
Negative exponents cause no difficulty since \(f(z^{-1})=f(z)\).
Each term generates odd multiples of a positive integer congruent to
\(\pm1\bmod2L\). Thus \(x_0=t\) by odd divisor parity. For \(i\ge1\),
the complementary progression \(1+(2k+1)L\) generates \(x_i+x_{i-1}\).

The identity
\[
 f(r)f(ar)=f(a)\left((1+r)^{-2}+(1+ar)^{-2}\right)
\]
gives \(x_i(x_i+x_{i-1})=t^L\). To see the cancellation, group the
double sum by each positive difference \(d=(2s+1)L\) of the two
signed exponents. The lower exponent can be any \(1+jL\), since the
two progressions alternate. For fixed \(d\) the bracketed terms sum
to the telescoping difference of \(g_j=(1+q^{1+jL})^{-2}\)
and \(g_{j+2s+1}\). At the two ends \(g_j\) tends to 0 and 1,
respectively, coefficient by coefficient. The odd shift leaves 1.
The sum of \(f(q^d)\) over all these positive differences is
\(\Delta(q^L)=t^L\). All original products are locally finite.

Define \(V_i(t)=t/x_i(q)\) using the invertible coordinate \(t=q+O(q^9)\).
The tower is
\[
 V_0=1,\qquad V_i=V_{i-1}(1+t^{2^{i+1}-2}V_i^2).
\]
The positive shift and squaring determine the unit solution uniquely
by successively doubling precision. Since
\(x_i=f(q)+O(q^{2L-1})\), we obtain
\[
 (V_iW)(\Delta(q))=F(q)/x_i(q)
  =(q^{-1}+q)F(q)+O(q^{2L+2}).
\]
The \(qF\) term contributes zero at multiples of \(B\) because
\(Bu-1\equiv3\bmod4\) cannot be a sum of two squares. With \(I=m+26\)
we have \(2L=2^{m+28}\) at the last layer. This covers every target.

## Reading the first hits

Write \(U_B\) for keeping coefficients of degree divisible by \(B\)
and dividing their indices by \(B\). For a power of two,
\(U_B[H(\Delta(q))]=(U_B H)(\Delta(q))\). Indeed if
\(n=2^a v\) with \(v\) odd, all exponents of \(\Delta^n\) have
2-adic valuation \(a\). A term with \(B\mid n\) maps to
\(\Delta^{n/B}\) by Frobenius.

Consequently the odd coefficients below degree \(2^{28}\) of
\[
 P(\Delta(q)),\qquad P(t)=U_B[V_I(t)W(t)]
\]
are precisely the raw indicators at \(N_u\). Every \(\Delta(q)^u\)
starts with \(q^u\) and all its exponents are \(u\bmod8\).
The first nonzero index of \(P(t)\) in each of the classes
\(1,3,5,7\bmod8\) therefore agrees with the first raw hit in that
class. Later coefficients can differ. This recovers up to four
candidates even when the total number of hits exceeds two.

Equivalently the only bits to query are
\[
 [t^u]P=\bigoplus_{a\ge1,\ 4^a\le Bu}[t^{Bu-4^a}]V_I,
 \qquad 0<u<2^{28}\text{ odd}.
\]
Finding the first nonzero in each class more cheaply than expanding
the series remains open. A full dense expansion needs \(2^{332192836}\)
bits. Even a hypothetical single pass over the 332,192,834 layers
would have only 94.93 milliseconds per layer in a year before allowing
time for verification. Even expanding a single parity via the Catalan
recurrence leaves at least \(2^{166096402}\) distinct intermediate
requests after merging identical terms at layer \(m/2\). Any useful
algorithm along this route needs a way to evaluate whole groups
symbolically or to cancel different requests before enumeration.
[Single-bit descent proof](tower-rank/descent.md) · [Section rank limits](tower-rank/proof.md) ·
[Limits on an alternative inverse-pair count](inverse-rank/proof.md)

## Skipping known zeros without losing the other hits

The indicator of a composite can be 1, so simply dropping every
number with a small prime factor could corrupt later coefficients.
If an odd prime \(p\) divides \(N_u\) exactly once, a raw hit
requires \(N_u/p\) to be a square. Since \(N_u\equiv1\bmod8\),
this requires \(p\equiv1\bmod8\). In the latter case a nonsquare
residue of \(pN_u\) modulo any auxiliary prime proves a zero.

At prize size, testing \(p\le65536\) and auxiliary primes through
313 excluded **116,616,004 of 134,217,728** raw positions. The
17,601,724 positions still needed for a full reconstruction include
4,017,065 known composites and 13,584,659 candidates with no trial
factor. The C++ pass found a witness for every exact first power
encountered at a still-live position. A separate Python pass rebuilt
both full bitmaps from forward modular powers and divisibility by
\(p\) and \(p^2\), matching their counts and SHA-256 hashes. That
pass checks the divisibility masks. The quadratic witnesses come
from the C++ pass. [Sieve](raw-mask/mask.cpp) ·
[Results](raw-mask/result.json) · [Independent masks](raw-mask/verify.py)

Let \(Q(t)\) be the compositional inverse of \(\Delta\). It has
only exponents 1 modulo 8, since solving for successive coefficients
in \(\Delta(Q)=t\) preserves this property. Then the odd part of
\(P(t)\) is \(\sum_{u\ {\rm odd}} c_u Q(t)^u\) up to the requested
precision, with \(c_u=[q^{N_u}]F(q)\). At increasing odd indices,
skip querying \(P_u\) whenever \(c_u\) is already known to be zero.
Otherwise XOR \(P_u\) with the degree-\(u\) coefficient of the
correction series accumulated so far. This yields \(c_u\) because
\(Q^u\) starts at \(t^u\). For a hit, add \(Q^u\) to the correction.
This also permits continuing past a proved composite.

For a first hit per residue class, no corrections are needed. For
all hits the correction needs \(Q\) only below degree \(2^{28}\).
Obtain it by selecting the terms with exponent 2 modulo 8 in
\(V_{27}=t/Q+tQ+O(t^{2^{29}-2})\) and dividing by \(t\). In three
small rows the algorithm recovered all 62 raw hits among 256 inputs
from 73 queried coefficients. The controls computed the whole
underlying series before selecting those coefficients. The original
65,536 sieve reduced the count of necessary queries by 86.89%.
[Triangular recovery](raw-mask/check.py)

A [stronger sieve](pair-sum/sieve.md) counts odd multiplicities
through \(2^{27}\) and certifies 124,283,118 zeros, reducing the query
count by 92.60% overall. The 9,934,610 remaining positions include
1,881,425 known composites. A year divided by this count gives
3.17 seconds per query before allowing for proof and overhead.
[Independent replay](pair-sum/replay.py)

## Controls and probability assumptions

The FLINT calculation generated the transformed coefficients directly
from the recurrence, then independently counted integer lattice points,
divisor pairs and primes by trial division. It checked 413 slots across
three precisions up to \(2^{20}\) coefficients. All 36 first hits
agreed, of which 30 were prime. Complete substitution of \(\Delta\)
agreed at every slot. Omitting that substitution beyond the first hit
would change 155 bits. The Lambert product was also checked at 14 layers
through \(q^{32767}\). [Code](tower.py) · [Results](tower.json)

The heuristic uses \(\lambda=2\cdot2^{27}/((m+28)\log 2-1)\)
for the expected prime count. Treat the square multiples \(p v^2\)
with odd \(v\) as contributing relative frequency \(1/v^2\), ignoring
the change in \(\log p\) for fixed \(v\) and the rare higher powers.
Then \(s=\sum_{v\ \mathrm{odd}}1/v^2=\pi^2/8\) multiplies the hit rate.
Under independent, homogeneous Poisson processes for real and false hits,
the chance that the first hit in a given class is prime is
\(r=(1-e^{-s\lambda/4})/s\). The modeled chance that at least one
of four first hits is prime is \(1-(1-r)^4=67.47\%\), compared with
\(1-e^{-\lambda}=68.83\%\) for a prime anywhere in the interval.
This model assumes the four indices can be obtained. It gives no
time estimate for the extraction.

On 585,728 unsieved inputs \(1+2^m(2j+1)\) at 12 small exponents
from 18 to 40 we used complete factorizations cross-checked by Proth
tests. Group boundaries depended only on modeled prime mass. Among
32,970 complete groups, 23,844 contained a prime. The first hit alone
was prime in 21,070 groups, and the four-class rule found a prime in
23,410 groups (71.00%). The independent finite-size model, allowing
for smaller cofactors, predicted 68.77%. The small control groups show
dependence and do not establish that the prize-size model is accurate.
This larger control uses known flags to assess selection, while the
413-slot experiment actually evaluates the recurrence.
[Control sieve](raw-validation/factor.cpp) · [Grouping](raw-validation/measure.py) ·
[Counts](raw-validation/result.json) · [First hits](raw-validation/first.py) ·
[Recovery results](raw-validation/first.json) · [Order effect](raw-validation/order.json)

Replay the checks from this directory.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B tower.py
nice -n 19 python3 -B raw-validation/measure.py
nice -n 19 python3 -B raw-validation/first.py
nice -n 19 python3 -B raw-validation/order.py
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B raw-mask/check.py
nice -n 19 python3 -B raw-mask/verify.py
~~~
