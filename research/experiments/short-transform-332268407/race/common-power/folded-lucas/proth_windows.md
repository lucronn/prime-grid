# Reading the prime positions from three short binary windows

For the [Proth list](paired_band.md), three windows totaling **1,032
bits** suffice to recover the positions of up to two primes. Five
windows totaling **3,440 bits** suffice for up to four. They are parts
of the same rational number, constructed from the candidate list.
A random choice in that construction has failure probability below
\(2^{-80}\) when the number of primes is within the specified limit.

The open step is computing the windows at prize size. The direct
factorial is exponential. A [second construction](proth_multiple.md)
cuts the exponent to about one fifth of the bit length, still too
expensive. The timing of the decoder covers only the work after
obtaining those bits. [Implementation and checks](proth_windows.py)

## The rational number

Write \(H=2^m,\ m=332192752,\ a=5^{24},\ B=aH\). Let \(P\) be the
product of the selected \(n_v=1+Bv\), \(v=1+6j<2^{30}\). Every
prime divisor exceeds \(2^{30}\) after the sieve. A shared prime
factor would divide \(v-v'\), so the inputs are pairwise coprime.
Use the 7,825,962 positions in the [factor model](proth_rough.md)
for the probability calculation. The method works on any subset
of the 7,826,559 survivors, including square multipliers.

Set \(F=B!\). Every prime input exceeds \(B\). Every maximal prime
power dividing a composite input is below \(B\) because its cofactor
exceeds \(2^{30}\) and \(n_v<2^{30}B\). A composite has at least
two distinct prime factors by the [proper-power exclusion](proth_unit.md).
Consequently
\[
       D=P/\gcd(P,F)=\prod_{v:\ n_v\ {\rm prime}}(1+Bv).
\]
Select a prime \(\ell\) uniformly in the listed range. Form the
fractional part
\[
                         \alpha=\left\{\frac{F}{\ell P}\right\}.
\]
The numerator \(F/\ell\) is still divisible by every composite
input. Even if \(\ell\mid P\), the factorial contains at least
\(\lfloor B/\ell\rfloor\) factors of \(\ell\), far more than its
possible multiplicity in one input. The reduced denominator stays \(D\).
The alternative numerator uses the same rule.

| Prime cap \(d\) | Prime choice \(\ell\) | Precision \(b\) | Raw window widths | Lattice rank |
|---:|---|---:|---|---:|
| 2 | \([2^{209},2^{220})\) | 288 | 288, 344, 400 | 4 |
| 4 | \([2^{436},2^{448})\) | 576 | 576, 632, 688, 744, 800 | 6 |

For \(j=0,\ldots,d\) skip \(jm\) places after the binary point and
read \(b+56j\) bits as the integer \(w_j\). Set \(Q=2^b\) and
\[
    y_j=\lfloor a^j w_j/2^{56j}\rfloor\bmod Q.
\]
Then \(y_j\) differs from \(Q B^j\alpha\) by less than two modulo
\(Q\), since \(a<2^{56}\). This requires just the indicated windows.
It also suffices to approximate each \(B^j\alpha\bmod1\) directly
with the same circular error bound.

## Why a short vector contains the positions

Suppose the actual prime count \(r\le d\). The polynomial
\[
              G(X)=\prod_{v:\ n_v\ {\rm prime}}(1+vX)
\]
has \(G(B)=D\), so \(G(B)\alpha\) is an integer. For any polynomial
\(A(X)=\sum_{j=0}^d c_j X^j\) with integer coefficients, put the
following vector in a lattice, allowing every integer \(z\).
\[
 (2^{30d}c_0,2^{30(d-1)}c_1,\ldots,c_d,\ \sum_j c_j y_j+Qz).
\]
Write \(L=2^{30d}\). For \(G\), the first coordinates are bounded
by \(\binom dj L\). Their squares sum to at most \(\binom{2d}dL^2\).
The coefficient sum is at most \(L\), so some \(z\) makes the last
coordinate at most \(2L\) in magnitude. This gives a length bound
\(T=L\sqrt{\binom{2d}d+4}\).

Reduce the lattice by LLL, then take the basis prefix ending at the
last row whose orthogonalized length is at most \(T\). This prefix
contains the vector for \(G\) in its integer span. Indeed the last
basis vector used in any integer combination gives an orthogonal
component of at least its own orthogonalized length.

Each row of this prefix has norm at most \(R=2^sL\), where \(s=4\)
for \(d=2\) and \(s=6\) for \(d=4\). To see this, use size reduction
at most 0.51 and the LLL inequality that consecutive orthogonalized
squared lengths decrease by at most a factor of two. The squared
row length is bounded by
\[
              (2^{d+1}+0.51^2(2^{d+2}-2))T^2<R^2 .
\]
The replay checks the unimodular transformation, the orthogonalized
squared lengths via exact Gram determinants and the actual prefix
row bounds. For each row read off its polynomial \(A\). Provided
each is divisible by \(G\), the primitive gcd of these polynomials is
exactly \(G\) up to sign because they also generate \(G\). Factor that
degree-at-most-four polynomial and return the \(v\)'s, with indices
\((v-1)/6\).

## Avoiding accidental short relations

For any row of length at most \(R\), one has
\(|c_j|\le C_j=2^{s+30j}\) and
\[
 \left\|\frac{A(B)F}{\ell P}\right\|_{\mathbb R/\mathbb Z}
 \le\epsilon=\frac{R+2\sum_j C_j}{Q}.
\]
In each setting \(\epsilon\) times the upper endpoint for \(\ell\)
is less than one. If \(G\) does not divide \(A\), some prime input
has \(v^d A(-1/v)\ne0\). This integer has magnitude at most
\((d+1)R<n_v\) and equals \(v^dA(B)\bmod n_v\). Hence \(D\) does
not divide \(A(B)\).

Fix any such \(A\) before drawing \(\ell\). Write
\(A(B)F/P=N/D\) with \(N=tD+h,\ 0<h<D\). We have \(\ell\mid N\)
because \(F/\ell\) retains all the required composite factors.
The displayed distance bound means that \(N\) is within strictly
less than \(D\) of a multiple of \(\ell D\). Only \(tD\) and
\((t+1)D\) are that close among multiples of \(D\). It follows that
\(\ell\mid h\) or \(\ell\mid D-h\). Both are fixed positive integers
less than \(2^{332192839d}\).

For \(2^l\le\ell<2^u\), there are at most
\(2\lfloor 332192839d/l\rfloor\) such prime divisors per polynomial.
There are at least \((2^u-u-1)/u-2^l\) eligible primes by the
[central binomial bound](proth_root_budget.md). The following union
bound includes all potential coefficient vectors, regardless of how
the lattice selects among them.
\[
 \Pr(\text{any spurious short relation})
 \le
 \frac{2\lfloor 332192839d/l\rfloor\prod_j(2C_j+1)}
      {\lfloor(2^u-u-1)/u\rfloor-2^l}
 <2^{-80}.
\]
The program checks both inequalities using integers and fractions.
There is no independence assumption across windows.

## What has been tested

* In five small batches with \(B=2^{20}\) and zero through four
  primes, both the factorial and the [collision product](proth_multiple.md)
  were computed from the inputs before reading their prime labels.
  The two-prime decoder also ran on the first three batches. Two
  further batches used \(2065\cdot2^{10}\) for the factorial and
  \(3193\cdot2^{32}\) for the collision product. The small tests
  removed a factor 257 and used a coefficient scale based on the
  bit length of the multiplier bound. All 18 numeric recoveries agreed
  with independent FLINT and base-three Proth tests.
* The small inputs expose a limitation. At tiny spacing a nonzero
  polynomial such as \(X-B\) can be short and vanish at \(B\) without
  containing the right linear factors. Polynomial gcd alone missed
  six of those 18 recoveries. For small inputs we instead evaluate
  the prefix polynomials at \(B\) before taking the integer gcd.
  The replay checks \(P\epsilon<1\) there, forcing \(D\mid A(B)\)
  for every prefix row. Since \(G\) is generated, the integer gcd
  equals \(D\). Testing divisibility of \(D\) by each input then
  recovers the list. The large-input proof excludes these small-base
  coincidences with its strict bound on \(v^dA(-1/v)\).
* With \(m=2048\), 160 synthetic rational fractions with denominators
  formed from archived multipliers all decoded correctly by polynomial
  gcd. One local replay spent 5.71 ms total decoding 60 cases at
  cap two and 48.19 ms total decoding 100 cases at cap four.
* At the actual spacing \(m=332192752\), 120 additional **planted**
  sets from the archived mask were recovered exactly by polynomial
  gcd. For each planted \(v\) choose \(0<z_v<2^{1024}\) and add
  \(2^{m-1024}z_v/(1+5^{24}v2^m)\) to the synthetic fraction.
  Writing \(k=5^{24}v\), its contribution after shifting \(jm\)
  places is
  \[
    \frac{z_v}{2^{1024}}\sum_{i=0}^{j}
          \frac{(-1)^i H^{j-i}}{k^{i+1}}
       +\frac{z_v(-1)^{j+1}}{2^{1024} k^{j+1}(1+kH)}.
  \]
  The first part uses only short modular powers. The total omitted
  tail is below \(4/H\), and the program checks that no bit boundary
  can be crossed. At spacing 2,048 this shortcut also agreed with
  direct rational arithmetic. The planted weights supply the hidden
  positions for testing and make no assertion about their primality.

## Conditional search budget

Under independent prime indicators of rate \(1.608468\cdot10^{-7}\)
on the 7,825,962 modeled positions, the probability of one or two
primes is **58.25%** and that of one through four is **70.66%**.
These are the populations covered by the decoding argument. If there
are too many primes, the decoder may fail. A result still needs an
ordinary Proth test followed by independent verification. Using the
[earlier proof allowances](proth_root_budget.md) and 1,000 seconds of
setup would leave 312.76 days for computing the windows and selecting
a candidate. A method reaching that budget remains open.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_windows.py
