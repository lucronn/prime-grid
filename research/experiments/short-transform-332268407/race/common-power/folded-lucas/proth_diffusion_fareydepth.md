# How many norm layers would a search need?

For the [quadratic pool](proth_diffusion_fareypool.md), a composite
always has an extra positive norm point. A layer records the power of
two in the point's second coordinate. This gives four ways to look
for a prime with one final Proth proof and one independent repeat.

| Arithmetic required | Extra assumptions beyond prime supply | Modeled success floor |
|---|---|---:|
| All extra points modulo a random 63-bit prime, one residue per survivor | None | 58.69% |
| First 39 layers combined modulo the same random prime, one residue per survivor | Thin prime incidence bound | 54.01% |
| First 39 layer counts separately modulo five | Thin prime and repeated-factor bounds | 54.06% |
| First 60 layers combined modulo two, 29 interval answers on the original pool | Raw-hit and omitted-divisor bounds | 50.51% |

The numerical floors round down. Every row requires accurate
evaluation of the indicated counts. The proofs below separate
unconditional arithmetic from distribution assumptions. **The
remaining direct summation still takes exponential work.**
Truncating the number of layers alone gives no measured reduction
in the discovery estimate. [Replay](proth_diffusion_fareydepth.py)

## One coefficient directly from the multiplier

Use \(S=2^u s,\ s=3073+6i,\ n=1+58S^2\), with
\(u=166\,096\,403\) and \(0\le i<T=2^{26}\). The [norm bijection](proth_diffusion_fareywhole.md)
gives the point \((1,S)\) and exactly one extra positive
\(x^2+58y^2=n\) for each nontrivial pair of divisors, including
pairs with a common factor. Write \(C_t\) for the number of extra
points with \(\nu_2(y)=t+1\) and \(D_H=\sum_{t<H}C_t\).
Here \(0\le t\le83\,048\,216\), with the last eight layers
[provably empty](proth_diffusion_fareymatrix.md).

An input factorization is unnecessary in the following identity.
For \(1\le H\le u-1\) put
\[
 A(z)=\sum_{a\in\mathbb Z}z^{a(29a+1)/2},\qquad
 B(z)=\sum_{j>0} z^{j^2},\qquad M_i=4^{u-1}s^2.
\]
Then over the integers or any residue ring
\[
 \boxed{D_H(i)=[z^{M_i}]\, A(z)\big(B(z)-B(z^{4^H})\big).}       \tag{1}
\]
Indeed \(x\) must be odd and equal to \(1\) or \(-1\) modulo 29,
so it is uniquely \(|58a+1|\). Modulo eight, \(y=2j\) is even.
Substitution gives \(a(29a+1)/2+j^2=M_i\).
The subtraction removes precisely \(2^H\mid j\), including the
known point. This is a one-sided screen at any depth. A nonzero
residue proves compositeness, while a prime gives zero.
For the first three methods pick one of the zero labels uniformly,
if there are any. Verify it by the base-three Proth criterion.

For any nonempty set of labels \(I\), multiply the series in
(1) by \(\sum_{i\in I}z^{M_*-M_i}\), \(M_*=\max_{i\in I}M_i\),
and take degree \(M_*\) to obtain the group sum. Over the binary
field the second factor in (1) also equals
\(\sum_{t=0}^{H-1}\Delta(z)^{4^t}\) with
\(\Delta(z)=\sum_{j>0,\ j\ {\rm odd}} z^{j^2}\).
A raw parity query adds \(|I|\bmod2\) for the known points.
The replay independently evaluates group sums using the
[two affine progressions](proth_diffusion_fareypool.md)
of every form with \(d<\sqrt n\) and \(2^H\nmid c\), including
composite divisors. Only the first \(H\) layers enter this formula.

## Which composites can escape all retained layers?

For \(d\mid n\), the [cyclic phase](proth_diffusion_fareyphase.md)
\(\ell(d)\) is additive modulo \(2^u\), including products with
shared factors. It satisfies \(\ell(n)=0\). For a nontrivial
divisor the valuation of the phase equals the valuation of \(c\)
in its form \(d=g b^2+(58/g)c^2,\ g=1,29\), and equals the layer
of the corresponding point. Both members of the pair have the
same layer. Thus \(D_H=0\) for a composite exactly when
**every individual prime factor** has phase divisible by \(2^H\).
This follows in one direction by testing each prime as a divisor
and in the other by forming all divisors additively.

In particular the smallest prime factor then satisfies
\[
 p\le\sqrt n<Y=2^{166096435},\qquad
 p=g b^2+(58/g)R^2 a^2,\quad R=2^H,\quad a,b>0.
\]
The [Selberg estimate with certified constants](proth_diffusion_fareythin.md)
proves that the sum of \(1/p\) over this set of primes
\(\mathcal P_R\) below \(Y\) is less than \(164/R\) for
\(1\le H\le42\). The frequency in the fixed pool requires a separate model.

Use \(A_0=19\,616\,945\) as a conservative upper count throughout,
even after the [additional trial exclusions](proth_diffusion_fareysample.md).
For the depth-39 projection assume that the expected number of
incidences of those prime factors among the survivors is at most
eight times \(A_0\sum 2/(p-1)\). The reference rate gives
two roots among the nonzero residues at a prime. The factor
eight allows an explicit departure from that rate. This is a
hypothesis about the aggregate over unknown large prime factors.
Since each \(p>R\), the expected count of escaped composites is
at most
\[
                 8 A_0\frac{2\cdot164}{2^{39}-1}
                    <0.093633 .                                  \tag{2}
\]
The measured ratios at depths 10, 12 and 14 and primes below
\(2^{30}\) were 1.00748, 1.00377 and 1.00668. The primes
needed for (2) start above \(2^{79}\). Extrapolation to that
range remains unverified.

## A single machine-word residue with a uniform collision bound

Independently draw one prime uniformly in \((2^{62},2^{63})\)
and use it for every label. Uniform random odd integers followed
by a deterministic primality test suffice. A positive count in
(1) is smaller than \(Y\), since each \(x\) gives at most one
positive \(y\). Thus fewer than \(166096435/62\) different such
primes divide it.

There are more than \(4.8\cdot10^{16}\) primes in that interval.
Here is an elementary proof. The product of primes up to \(x\)
is at most \(4^x\). Induct at odd integers \(2j+1\) using the
bound \(4^{j+1}\) through \(j+1\) and the divisibility of
\(\binom{2j+1}j\le 2^{2j}\) by every remaining prime.
Even integers above two add no prime. Put \(m=2^{62}\). In
\(\binom{2m}m\ge4^m/(2m+1)\), each prime at most \(\sqrt{2m}\)
contributes at most \(2m\) by the floor formula for valuations.
Larger primes occur at most once, and none in \((2m/3,m]\)
occurs. Bound the product through \(2m/3\) by \(4^{2m/3}\).
Taking binary logarithms leaves more than
\(2m/(3\cdot63)-64/63-\sqrt{2m}\) primes in \((m,2m)\).

The expected number of accidental zeros on all positive counts
is therefore less than
\[
           \delta=A_0\frac{166096435}{62\cdot4.8\cdot10^{16}}
                    <0.001095 .
\]
This bound applies to any fixed pool, with no factor randomness.
At \(H=u-1\) every composite has a positive count. At \(H=39\),
add (2). Drawing a common prime can correlate the errors across
labels, which leaves the expectation bound valid.

## A small modulus that reads the first nonempty layer

Write \(n=\prod_i p_i^{e_i}\) composite, \(k=\omega(n)\),
\(m=\min_i\nu_2(\ell(p_i))\) and
\(I=\{i:\nu_2(\ell(p_i))=m\}\). Then the first nonempty layer
is \(m\), with
\[
         4C_m=\tau(n)-
         \prod_{i\notin I}(e_i+1)\prod_{i\in I}[2\mid e_i].     \tag{3}
\]
In fact a divisor with exponents \(a_i\) is in layer \(m\) just
when \(\sum_{i\in I}a_i\) is odd. Take the difference of even
and odd counts by substituting \(-1\) in their generating
polynomial. Complementation preserves the layer and pairs its
members, giving (3). For the unitary count use phases of the
maximal prime powers instead, with two choices each. At its
own minimum the unitary layer has exactly \(2^{k-2}\) points.

If \(\sum_i\lfloor e_i/2\rfloor\le1\), (3) is nonzero modulo
five. The only possible repetition is one exponent two or three.
If a minimum occurs at any odd exponent, \(4C_m=\tau(n)\)
has only factors two and three. Otherwise the minimum is the
sole doubled prime and \(C_m=2^{k-2}\). This explains why using
the layer count modulo five can reveal a composite even when
the count is even. The test needs each individual residue, since
different layers can cancel after addition.

The bound requires an exception. At \(u=34,\ i=1\,702\,225\)
the candidate has factors
\[
      31^4\cdot8431\cdot10831\cdot21187075319021902428353.
\]
The nonempty counts are \(10,4,3,1,1\) at \(t=0,1,2,3,7\).
The first count vanishes modulo five. To charge the exceptions
on the original sieve, assume the [joint square and fourth-power
bounds](proth_diffusion_fareyraw.md) for primes above \(X=2^{17}\).
With \(L=4(1/17+1/18)/(X-1)\), two distinct squares or a fourth
power cost at most \(A_0(L^2/2+L/X^2)<0.000120\) expected labels.

## From expected false counts to discovery

For the three individual screens, use the [prime-count model](proth_diffusion_fareyhash.md)
\(1.5\le\lambda=\mathbb E K\le2.2\) and
\(\mathbb E[K(K-1)]\le1.1\lambda^2\).
For every nonnegative integer \(K\) we have
\[
 [K>0]\ \ge\ \max\{K(5-K)/6,\ K(7-K)/12\}.
\]
At positive integers this follows by expanding
\((K-2)(K-3)\ge0\) and \((K-3)(K-4)\ge0\).
Take expectations in each bound separately. Use
\((4\lambda-1.1\lambda^2)/6\) up to \(\lambda=20/11\)
and \((6\lambda-1.1\lambda^2)/12\) above. Both quadratics
are concave, giving \(\Pr(K>0)\ge47/80\) by checking their endpoints.
Given \(K>0\) primes and \(F\) false passes, one uniform pick
loses \(F/(K+F)\le F/2\), including \(F=0\). Subtracting half
the appropriate expected false counts gives the first three
floors in the table. One year with provisional costs of
2,300,000 seconds per proof and independent repeat plus 1,000
seconds setup leaves 26,935,000 seconds for the search. Spread
over \(A_0\) survivors this allows **1.373 seconds per label**,
including generation, reading the answer and any retry.

## A binary alternative for the group decoder

Use the [29-query raw decoder](proth_diffusion_fareyraw.md)
on all \(T\) labels, including those with small factors. It has
a modeled floor of 0.5162741613 under its own assumptions. A
different extra hypothesis can control the binary truncation
at \(H=60\). An omitted point requires a form
\(d=g b^2+wR^2 a^2\le Y\), \(gw=58,\ R=2^{60}\), representing
the smaller divisor. Assume total expected incidences of the
eligible form rows are at most four times the sum of \(2T/d\)
over them. This scale comes from the two opposite residue
progressions. It requires a distribution assumption for huge
denominators, including composite ones.

Here is a check on the factor four. Every admissible row
has \(d\) coprime to 58 and all its prime factors satisfy
\((-232/p)=1\). This follows by reducing its primitive form
at each prime. If the common power of two were uniform on
units modulo \(d\), each label would have at most two favorable
units. The conditional chance would be bounded by
\(2/\varphi(d)\). In fact \(d/\varphi(d)<2.734\) in the entire
range. For \(B=2^{25}\) an odd-prime sieve followed by a
quadratic character filter finds 1,031,763 split primes and gives
\[
 \begin{aligned}
 \log\frac d{\varphi(d)}
 &\le \sum_{\substack{p<B\\(-232/p)=1}}\frac1{p-1}
         +\frac{\log_2 Y}{25B}\\
 &\le\frac{3552396779132}{2^{42}}
         +\frac{166096435}{25\cdot2^{25}}.
 \end{aligned}
\]
The replay rounds each small-prime contribution upward separately
at 42 fractional bits. A larger prime is odd and exceeds \(B\),
and at most \(\log_2(Y)/25\) can divide \(d\). Actual powers of
two can occupy proper subgroups, so the incidence bound for the
fixed exponent still requires the stated assumption.

Drop all primitive and sign restrictions to bound the reciprocal
sum. For \(a>0\) fixed, summing over \(b>0\) costs at most the
integral from zero to infinity of \(1/(g b^2+wR^2a^2)\),
or \(\pi/(2\sqrt{58}Ra)\). Both types together, using
\(a<2^{83048218}\), give a total expected loss at most
\[
  4\cdot 2T\frac{\pi}{\sqrt{58}\,2^{60}}
          (1+83048218\log2)<0.011085 .
\]
If no point is omitted, every query agrees throughout decoding.
A union bound gives the last floor in the table. The provisional
budget allows 928,793 seconds per complete group answer, rounded.
This group method and the individual screens are alternatives.

## Deliberate misses at exactly the two proposed depths

Both truncations have explicit false positives on smaller Proth
integers with wider multiplier indices. Take \(p=1+58(2^H c)^2\),
let \(s_0\) be the least nonnegative solution to
\(s_0\equiv c2^{H-u}\bmod p,\ s_0\equiv1\bmod6\), and set
\(s=s_0+6ip\).

| \(H\) | \(c\) | \(u\) | \(i\) | Bits of \(n\) | Only nonempty layer |
|---:|---:|---:|---:|---:|---:|
| 39 | 7 | 106 | 181 | 417 | 39 |
| 60 | 83 | 155 | 20 | 607 | 60 |

Both \(p\) and \(n/p\) are distinct proven primes, and
\(29s^2<2^{2u+1}\) in each case. There is exactly one extra norm
point because \(n\) has four divisors. The matched row for \(p\)
is \((1,1,2^H c,-1)\), putting its point at \(t=H\).
Direct lifting also gives \(\nu_2(y)=H+1\). Thus the first
\(H\) layers vanish. Both pass the shortened screen and fail the
final base-three test. These examples use \(s>2^{29}\) and do
not determine whether any such miss occurs in the actual pool.
The final check used 0.0275 internal CPU seconds after a short
search for the examples.

## Checks and cost

The replay matched 472 coefficients in (1) with full progression
counts, direct positive points and independent divisor lifting.
It verified 419 interval answers. Of 96 small searches, 95 returned
a label, and all 95 passed both Proth and FLINT primality.

On \(u=18,19,20,21\) and \(0\le i<1024\) at each exponent,
the factored reference found 531 primes and 3,565 composites,
including 37 with repeated factors. The replay found 14,195 extra points.
The first occupied count agreed with (3) for every composite.
The first count was even on 2,192 composites and was nonzero
modulo five on all 3,565. All primes pass at every depth.

| Layers retained | Points omitted | Labels changing raw parity | Composites passing all retained mod-five tests |
|---:|---:|---:|---:|
| 1 | 6,777 | 2,821 | 951 |
| 2 | 3,215 | 1,821 | 344 |
| 3 | 1,528 | 1,044 | 122 |
| 4 | 699 | 565 | 52 |
| 5 | 335 | 293 | 27 |
| 6 | 154 | 144 | 13 |
| 7 | 70 | 70 | 3 |
| 8 | 36 | 36 | 1 |

The first eight layers rejected 3,564 of 3,565 composites in
these small controls. They used known factorizations to measure
the layer distribution. The rate cannot be applied directly to
millions of much larger survivors.

For \(s=1\) the direct coefficient loop took 0.000382, 0.002863,
0.031685 and 0.273281 CPU seconds at \(u=13,16,19,22\). The
loop considers about \(2^u s/\sqrt{14.5}\) offsets, irrespective
of \(H\). In fact already \(K(a)=a(29a+1)/2\) odd with
\(K(a)=7\bmod8\) gives exactly the classes 1 and 10 modulo 16. At the
target all \(1\le a\le 2^{u-4}\) in these classes give a positive
\(M_i-K(a)\) equal to one modulo eight, hence an odd square at
every power of two. At least \(2^{u-7}\) positions per label
survive this first-layer local test. The hard problem is summing
these positions together or extracting the specific coefficients
without traversing them individually.

The low-priority one-thread M4 coefficient and control replay took 6.2286 internal CPU
seconds, 12.77 elapsed seconds and 41,566,208 peak resident bytes.
An earlier run reached a composite-modulus square-root call and
stopped. The final example uses simple-root lifting modulo 31.
The final totient and probability certificates were replayed
separately in 0.5762 internal CPU seconds, 2.32 elapsed and
78,135,296 peak resident bytes. Pilots were additional. GPU and
Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareydepth.py
~~~
