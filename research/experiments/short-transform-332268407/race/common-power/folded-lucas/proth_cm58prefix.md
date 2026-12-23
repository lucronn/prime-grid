# Masked diffusion on the first twelve Proth residues

## Protocol before computing the two test outcomes

Use \(n=1+k2^{2u+1}, k=29(3073+6i)^2\) with 4,096 consecutive
indices per exponent, sieved through \(2^{17}\). Each example
supplies only the parity and upper-half bit of the least positive
residue of \(3^{k2^j}\) modulo \(n\) for \(j=0,\ldots,11\).
A prime has a full descending chain of orders \(2^{2u+1-j}\).
We test whether a short prefix reveals that property.

Use the [six-step neural mask model](proth_diffusion_fareyboxneural.md)
unchanged, with seed 2026121797. Compare its prime-to-composite log
likelihood ratio with shuffled training labels, random ranking,
and an extension of the sieve through \(2^{18}\). Train a separate
positive control on equality of coordinates 0 and 9. Rank within each
exponent, preferring smaller indices on ties. Freeze both full lists
before looking up either test set's prime labels.

| Split | Inclusive exponents \(u\) | First index |
| --- | --- | ---: |
| Train | 48–63 | 8,730,319 |
| Test | 112–135 | 23,900,831 |
| Replication | 196–219 | 55,080,749 |

Use the top twelve per exponent. Require at least 1.5 times the
matched uniform expectation, a one-sided random-ranking tail at
most 0.01, a 95% whole-exponent bootstrap lower limit above one and
more hits than expected after extending the sieve in **both** blocks.
Evaluate by the base-three Proth criterion, checking selected labels
independently with FLINT. A ranking never certifies primality.
[Replay](proth_cm58prefix.py)

## Measured prime yield

| Quantity | Test | Replication |
| --- | ---: | ---: |
| Bit lengths | 285–331 | 455–501 |
| Sieved inputs | 28,754 | 28,643 |
| Primes | 2,822 | 1,779 |
| Diffusion hits in 288 picks | 26 | 17 |
| Matched uniform expectation | 28.256 | 17.882 |
| Uniform 95% count range | 19–38 | 10–26 |
| Upper tail for diffusion | 0.7020 | 0.6208 |
| Lift with 95% bootstrap interval | 0.920 [0.608, 1.246] | 0.951 [0.577, 1.378] |
| Random permutation hits | 24 | 17 |
| Shuffled training hits | 18 | 18 |
| Deeper sieve hits | 27 | 17 |
| Deeper sieve expectation | 29.916 | 18.945 |
| Planted hits | 288 | 288 |
| Planted expectation | 144.819 | 144.043 |

The model trained on 19,092 survivors with 3,484 primes. Across
the two held-out blocks, it scored 43 against 46.138 expected,
or 0.932 times expectation. Neither block met the stated conditions.
All 576 selected examples in the positive control carried the planted
bit relation. The uniform reference is the convolution of independent
hypergeometric laws conditional on the realized prime counts by
exponent. The intervals resample whole exponents within each block.
The test addresses this architecture on reduced numbers with fixed
base three. The following calculation considers fresh random bases.

## A limit for noisy starting values

Consider any of the [13,332,059 remaining numbers](proth_cm58band25.md).
Write \(M=332192807\). The modulus \(n=1+k2^M\) is between \(2^M\)
and \(2^{M+63}\), with all prime factors exceeding \(2^{25}\).
It has Jacobi symbol \((3/n)=-1\) since \(n\equiv5\bmod12\).

Sample a uniform unit \(a\) with \((a/n)=-1\). One can compute
the Proth power by squaring \(a\) first and raising to \(k\)
at the end. For each \(0\le j<12\), let \(x_j\) be the least
nonnegative residue of \(a^{2^j}\) modulo \(n\). Reveal
\[
          x_j\bmod 2^{l_j},\qquad
          \left\lfloor 2^{h_j}x_j/n\right\rfloor .
\]
The second coordinate reads the high bits of the fraction
\(x_j/n\). For any fixed nonnegative lengths with
\(B=\sum_j(l_j+h_j)\le6{,}000{,}000\), the observed word has
**total variation distance below \(2^{-500000}\) from \(B\)
independent fair bits**. The bound holds for primes and composites.
It concerns a hidden random base with only these observations
provided. A fixed base, arbitrary access to the full residues,
and extra arithmetic on the candidate can give different information.

### CRT and local cancellation

Condition on the local Legendre signs at all primes dividing \(n\).
Within a feasible sign vector, \(a=c b^2\bmod n\) for a fixed unit
\(c\) and uniform unit \(b\). This follows from the two square
roots of every quadratic unit modulo an odd prime power and CRT.
The following estimates are uniform in \(c\).

For a vector of Fourier frequencies \(v_j\bmod n\), put
\(g=\gcd(n,v_0,\ldots,v_{11})\), \(L=n/g\). Write
\(e_m(z)=\exp(2\pi\mathrm{i}z/m)\). The mean of
\(e_n(\sum v_j x_j)\) factors over the prime powers \(p^e\parallel L\).
After removing \(g\) and including the unit CRT multiplier, each
factor averages \(e_{p^e}(F(b))\) over units, with
\[
             F(b)=\sum_{j=0}^{11} A_j b^{2^{j+1}}
\]
and at least one unit coefficient. Reduction from units modulo
\(n\) to units modulo \(L\) has equal fibers. Each factor has
absolute value at most \(p^{-e/51}\).

* If \(e=1\), the additive polynomial Weil bound, removing the
  zero input, gives at most \(4096\sqrt p/(p-1)\le p^{-1/51}\).
  The polynomial modulo \(p\) is nonconstant of degree at most
  4096, below \(p\). The ratio to the bound decreases with \(p\).
  At \(P=2^{25}\) the comparison is \(4096^{102}P^{53} < (P-1)^{102}\).
* If \(e\ge2\), let \(t=\lfloor e/2\rfloor\). Average on
  \(b+p^{e-t}z\) over \(z\bmod p^t\). All terms beyond linear
  vanish modulo \(p^e\). The average vanishes unless
  \(F'(b)=0\bmod p^t\).
* A unit root \(\alpha\) of \(F'\bmod p\) has multiplicity
  \(d\le11\). Indeed, with \(m\le12\) surviving monomials, the
  first \(m\) Taylor coefficients at \(\alpha\) are a nonsingular
  linear map of their coefficients. Scaling out powers of
  \(\alpha\) and factorials gives a Vandermonde determinant on
  distinct exponents between 1 and 4095.
* Put \(r=\lceil t/11\rceil\). Above \(\alpha\) at most \(d\)
  classes modulo \(p^r\) can contain solutions. Otherwise choose
  \(d+1\) such solutions \(b_i\) distinct modulo \(p^r\). Their
  order-\(d\) divided difference of \(F'\) is
  \[
      \sum_i\frac{F'(b_i)}{\prod_{j\ne i}(b_i-b_j)}.
  \]
  Each term vanishes modulo \(p\) since the denominator valuation
  is at most \(d(r-1)<t\). But the divided difference of an
  integral polynomial is itself an integral polynomial in the
  nodes. With all nodes equal to \(\alpha\bmod p\), it reduces
  to the degree-\(d\) Taylor coefficient there, which is nonzero.
* Summing the multiplicities gives at most 4095 classes. Their
  fraction among units is at most
  \(4095 p^{-r}/(1-1/p)\le p^{-r/2}\le p^{-e/46}\), since
  \(e\le22r+1\le23r\).

The complete Fourier mean therefore has magnitude at most
\(L^{-1/51}\), including repeated prime factors.

### From complete sums to word probabilities

The indicator for one prescribed coordinate pair is a progression
of step \(2^{l_j}\) inside an interval of length \(n/2^{h_j}\).
Its normalized zero Fourier coefficient differs from
\(2^{-l_j-h_j}\) by at most \(1/n\). At \(v\ne0\) its coefficient
has magnitude at most \(1/(2\|2^{l_j}v\|_n)\) by the geometric
series, with \(\|\cdot\|_n\) distance to the nearest multiple of
\(n\). Multiplying by this step permutes the multiples of every
divisor \(g\) of \(n\). The absolute sum over nonzero multiples
of \(g\) is at most \((1+\log n)/g<2^{28}/g\), and the full
absolute sum including zero is below \(2^{28}\).

The product at the zero tuple thus differs from \(2^{-B}\) by
at most \(12/n\). For each possible gcd \(g\), choose one of
twelve nonzero coordinates and use the restricted bound there.
All nonzero terms together in the probability of any word have
absolute sum at most
\[
     12\cdot 2^{336} n^{-1/51}\sum_{g\mid n}g^{-50/51}
     < 2^{341} n^{-1/51}.
\]
Indeed the log of the divisor sum is at most
\((M+63)/(25(2^{25\cdot50/51}-1))<2/3\), so the sum is below two.
Multiplying the word error by \(2^{B-1}\) proves the stated
distance. Mixing over sign vectors preserves the bound.

Any algorithm using only these observations has acceptance
probability within this distance of its value on independent
fair bits. For fresh independent starts at each of the surviving
indices, the joint error is bounded by the sum over indices.

### Starting with the usual odd exponent

For the same random-base law, observe parity and half of
\(a^{k2^j}\bmod n\) as in the network inputs. If \(n\) has
**a prime factor \(p>2^{2048}\)**, the 24-bit word is within
\(2^{-587}\) of uniform. This condition holds for every prime
in the prize pool. Its prevalence among composites is unknown.

Use only this one prime power \(q=p^s\parallel n\). For terms where
some frequency is nonzero modulo \(q\), the earlier polynomial
now has degree at most \(4096k<2^{75}\). At local conductor \(p\),
Weil gives at most \(2^{76}/\sqrt p\). At higher local conductor,
first-order stationary phase bounds the mean by \(2^{75}/(p-1)\)
using only roots modulo \(p\). Thus the contribution per word is
below \(2^{336+76}/\sqrt p\). Other nonzero tuples are multiples
of \(q\) in every coordinate and cost at most \(12\cdot2^{336}/q\).
Together with \(12/n\) for the zero tuple and factor \(2^{23}\)
for total variation this gives the bound. The fixed base used
in the two measured tests receives no such guarantee.

## Checks and replay

[Independent arithmetic checks](proth_cm58prefix_check.py) compared
direct Jacobi conditioning on 8,584 small units with the mixture
of square cosets. They recovered all 160 word probabilities for
four reduced rings by discrete Fourier expansion, and checked
the lifting argument on a four-term derivative with a triple
root modulo 17 through modulus \(17^7\). The small rings test
the identities, while the quantitative constants use the large
prime-factor cutoffs above.

The SHA-256 values below cover the protocol through its replay
link with final newline, the model script, the test rankings
and the replication rankings, respectively.

~~~text
b32755060063509848e200066f78709095915c0296927fc24895167c713d19b5
32d6e7c10ef41d137500e11249cbcda973c2e7ee54618130a3b8e425d468f7a3
78a0e699ef7027e5f3e4edf2ea0bc43b423b56626f29a97b26bee5a0febcecb9
97ccf4c16fd9c0de99573af959dece7ed43ae813dd64c88bd32b2b86defc7030
~~~

The learning experiment used 4.77 internal CPU seconds, 5.54
elapsed seconds and 109,150,208 peak resident bytes. The independent
arithmetic checks with final constants used 3.15 CPU seconds,
3.49 elapsed seconds and 60,637,184 peak resident bytes. The initial
arithmetic run used an additional 2.98 CPU seconds. Both scripts used one low-priority thread
with zero GPU and Colab usage.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58prefix.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58prefix_check.py
~~~
