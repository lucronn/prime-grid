# A short power and an interval count for the prime labels

## Test set before the survivor experiment

For the [quadratic pool](proth_diffusion_fareydouble.md) set
\(B=2^M,\ M=332\,192\,807,\ n_i=1+B h_i,\ h_i=29s_i^2\),
\(s_i=3073+6i,\ 0\le i<2^{26},\ A=\prod_i n_i\).
Use \(K=2^{64}\). Count tuples
\[
 0\le x<A,\qquad 1\le y_l\le\lfloor A/B\rfloor,\qquad
 A\mid y_l(x^K+1)\quad(1\le l\le j).
\]
The proposal uses the high 64 bits of the low 128 bits of this count,
first for \(j=1\), then with \(j=2\). Evaluate the arithmetic
on reduced tests and check the cost of producing these counts.
The counts at prize size are unknown.

An exploratory raw-interval exercise with 4,096 planted pairs gave
2,019 uniquely determined sums and 16 sums with over twelve possible
pairs. For confirmation, rebuild the verified sieve and sample
16,384 independent uniform pairs of distinct survivors with replacement
between pairs, using Python Random seed 2026121793. Generate all
representations of \(s_i^2+s_j^2\) by factoring that sum and using
Gaussian integers. Order possible distinct pairs lexicographically.
Drop pairs with either label eliminated. Check that the original
pair occurs, compare with a second moment and also record raw
multiplicities and failures at one, six and twelve proposals.

The primary failure is that the original pair falls after the
first **two** surviving pairs. With two proposals take one member
of each for a Proth proof. Accept the one-count decoder under the
independent equal-rate model if the one-sided binomial tail for
a 2% failure rate is below \(10^{-5}\) and the resulting modeled
success bound exceeds 50% across means 1.5–2.2. Assess the
unconditional pair decoding with two counts separately. A separate
weighted sum aims to locate up to four prime labels. Include
evaluation, selection, proof and replay in any time estimate.
[Arithmetic replay](proth_diffusion_fareykernel.py)
· [Survivor experiment](proth_diffusion_fareykernelpairs.py)

## Results

**The first count recovered a planted pair within two proposals in
16,371 of 16,384 sessions. Both counts together recovered every pair.**
A deterministic argument below gives the two-count result whenever
there are at most two prime labels. It works even when composites
have repeated or shared factors. With a different weight, a single
115-bit output recovers up to four. A [narrower interval](proth_diffusion_fareyslit.md)
allows exact counting for any number of hits.

The sum over \(x\) still requires an efficient evaluation. Uniform
sampling is ineffective even if every gcd and power is free.
The measured rates describe retrieval of supplied locations.

## Cancellation at every private prime power

More generally take \(K=2^t\) and \(62\le t<M\). Set
\(d(x)=\gcd(A,x^K+1)\). For any integer-valued weight vanishing
below \(B\), the following exact congruence holds.
\[
 \frac{1}{K}\sum_{0\le x<A} w(d(x))
       \equiv\sum_{i:\,n_i\ {\rm prime}} w(n_i)\pmod K.             \tag{1}
\]
The left numerator is divisible by \(K\). No factorization is
needed to specify its summands.

Indeed at \(p^e\parallel A\) the unit group is cyclic and the roots
of \(x^K=-1\bmod p\) are simple. A prime qualifies precisely when
\(p=1\bmod 2K\). For a qualifying prime the number of local inputs
with exact valuation \(j\) in the gcd is
\[
 \begin{array}{c|c}
 j&\text{count}\\\hline
 0 & p^{e-1}(p-K)\\
 0<j<e & K(p-1)p^{e-j-1}\\
 e & K .
 \end{array}
\]
Each of the \(K\) roots lifts uniquely at each precision. Every
other prime gives only \(j=0\), with \(p^e\) choices. The Chinese
remainder theorem multiplies the local counts. A mixed positive
support costs \(K^2\), as does any intermediate valuation since
\(2K\mid p-1\). For \(w(1)=0\) this gives the general expression
\[
 \frac1K\sum_x w(d(x))
   \equiv\sum_{\substack{p^e\parallel A\\2K\mid p-1}}
                   (A/p^e)\,w(p^e)\pmod K .
\]

A qualifying prime exceeds the differences of the odd multipliers,
so it belongs to only one label. If \(p^e\) is a proper factor there,
its cofactor is also one modulo \(2K\), hence exceeds \(2^{63}\).
Then \(p^e<B\) since \(n_i<2^{M+63}\). A whole label that is a
prime power is prime. Even powers cannot be two modulo three.
For an odd exponent \(a\), the geometric quotient of \(p^a-1\)
by \(p-1\) is odd, so \(B\mid p-1\). Since \(n_i<B^2\) this
forces \(a=1\). Each prime qualifies, and \(A/n_i=1\bmod K\).
This proves (1).

## Reading two moments by counting solutions

For fixed \(x\), the allowed positive \(y_l\) are multiples of
\(A/d(x)\). The interval has \(\lfloor d(x)/B\rfloor\) such
multiples. Thus the count with \(j\) coordinates uses weight
\(\lfloor d/B\rfloor^j\). With \(t=64\), (1) gives
\[
 H_1=\sum h_i\bmod2^{64},\qquad H_2=\sum h_i^2\bmod2^{64}
\]
over the primes. When there are at most two, \(H_1\) is exact since
\(2h_{\max}=9\,403\,659\,275\,223\,750\,058<2^{64}\).
The number of terms is \(H_1/29\bmod24\) since all the \(s_i^2\)
are one modulo 24. One term gives the multiplier by a square root.
For two let \(s,t'\) be their multipliers. Then
\[
 (s t')^2=\frac{H_1^2-H_2}{2}\cdot(29^2)^{-1}\bmod 2^{63}.
\]
Use the even representative before division. Of the four odd
square roots the smallest is \(st'\), since two odd roots must
agree up to sign modulo \(2^{62}\) and \(st'<2^{58}\).
Now \(H_1/29\pm2st'\) gives \((s\pm t')^2\). This is a direct
reconstruction of both labels and thus of the
[117-bit prime product](proth_diffusion_fareyintervalproduct.md).

The first moment alone allows all decompositions of \(H_1/29\)
into two squares. In the Gaussian integers use \(1+i\) for the
single factor two. Every inert prime contributes its half-exponent
as an ordinary scalar. For a split prime of exponent \(e\), choose
how many of its \(e\) factors to allocate to one conjugate, with
the balance going to the other. Taking absolute values and sorting
the coordinates then gives every positive unordered pair.
Reject those outside the label progression, repeated labels and
pairs containing any previously eliminated label.

## Four locations without supplying the count

Take \(t=115,\ q=67\,108\,879,\ R=4q\). For \(v=\lfloor d/B\rfloor\)
test whether \(v=29s_i^2\) for a label, using a square root and the
progression. Return zero on failure. Otherwise return
\[
 w(d)=1+5\sum_{j=1}^4(i^j\bmod q)R^{j-1}.
\]
At up to four primes, the sum is below \(5R^4<2^{115}\). Its
residue modulo five gives the count and each remaining digit gives
a power sum without carry. Newton's identities followed by factoring
a polynomial of degree at most four over \(\mathbf F_q\) return
the labels, since \(q>2^{26}\). The 115 bits come from a sum
modulo \(2^{230}\). All these decoders have a promise on the number
of hits. Outside it a proposal can be missing or incorrect. Only
a successful Proth proof and independent replay establish a prime.

## Why sampling the sum fails

Let \(x\) be uniform modulo \(A\) and \(0<\alpha\le1/2\).
For a qualifying \(p^e\), the probability of local valuation at
least \(j\le e\) is \(K/p^j\). The local factor of
\(\mathbb E[d(x)^\alpha]\) is therefore at most
\(1+2K p^{\alpha-1}\), by the geometric series. The number \(W\)
of distinct qualifying primes is below
\(2^{26}(M+63)/(t+1)<2^{49}\) at both depths. The \(j\)-th
smallest such prime exceeds \(2Kj\), so by independence and
summing the decreasing power,
\[
 \log\mathbb E[d^\alpha]
 \le 2K(2K)^{\alpha-1} W^\alpha/\alpha
 \le 2(2K W)^\alpha/\alpha .
\]
Apply Markov at \(B\) and \(1/\log 2<1.5\). The probability of
even reaching the first possible nonzero summand is below
\(2^{-45\,928\,283}\) at depth 64 with \(\alpha=1/6\) and below
\(2^{-29\,287\,120}\) at depth 115 with \(\alpha=1/10\).
The calculation uses only the actual sizes and integer bounds.
It also applies to a union bound over individually uniform draws.
A compressed aggregate calculation could avoid sampling.

## Checks, cost and conditional odds

The direct replay checked 452 gcd histograms over 1,806,684
values of \(x\), and 436 individual cases by enumerating the
allowed \(y\)'s. The CRT expansion on 74 fully factored intervals
or subsets matched separate FLINT classifications. They included
23 repeated local components and zero through four primes.
The mixed subsets at exponents 127 and 311 returned indices
\(8,11\) and \(206,217\) from both the two counts and the weighted
sum. The 4,096 planted sets for the four-location code all decoded.

On the original intervals \([0,12)\) with identical reduced inputs
the two moments at 127 were 568224898 and 161445106350554402.
At 311 both were zero. The corresponding gcd projections were
77618728660053543874929287040576169 and 1. These two entire
intervals used FLINT classification to obtain the contributions,
with an independent base-three Proth test for comparison.
Only the smaller mixed subsets used complete factorization here.

Of the 16,384 planted pairs in the fresh experiment, 8,005 had
one raw representation in range. The largest raw list had 48.
After the sieve the histogram was as follows.

| Possible pairs | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| Sessions | 15,647 | 700 | 33 | 2 | 1 | 1 |

The original pair was missed 365, 13, 0 and 0 times at cutoffs
one, two, six and twelve. At a true failure probability of 2% the
binomial lower tail through 13 is \(1.92206\cdot10^{-121}\).
The predeclared statistical test accepts the two-proposal decoder.
A separate implementation used all primitive roots of minus one,
imprimitive scales and Gaussian gcds. Both computations produced
the following SHA-256 over ordered trials of the two sorted
indices, raw count, survivor count and original pair rank, all
little-endian unsigned 32-bit integers.

~~~text
9762719f48520cdea0ee7dfb2b456fe4d07b23b7b2af3a0752c9778e8206ad05
~~~

The independent check also inverted both moments with a dyadic
Newton solver. Both methods recovered all 16,384 pairs. The primary
program checked 820 small sums by enumeration and the independent
program checked 590 plus three endpoints.

Under independent equal prime probabilities \(\lambda/N\) on the
\(N=13\,894\,426\) survivors, conditional on two primes their pair
is uniform. Write \(P_j\) for the binomial probability of \(j\)
hits. Charge the first-count reader the full predeclared 2% loss
on pairs. The last two columns count the guaranteed nonempty cases.

| Mean | \(P_1+0.98P_2\) | \(P_1+P_2\) | \(P_1+\cdots+P_4\) |
|---:|---:|---:|---:|
| 1.5 | 58.0696% | 58.5717% | 75.8294% |
| 1.78825 | 56.1164% | 56.6513% | 79.7184% |
| 2.2 | 50.6548% | 51.1911% | 81.6701% |

For \(p=\lambda/N\), the derivative of \(P_1+cP_2\) in \(p\)
has sign of \(1-(1-c)(N-1)p/(1-p)-c\binom{N-1}2(p/(1-p))^2\).
It is negative across the range for both coefficients. For the
sum through four the sign is that of
\(1-\binom{N-1}4(p/(1-p))^4\), positive through 2.2.
With one verification replay and 1,000 setup seconds the model
leaves 24,635,000 T4 seconds for selection with two guesses or
26,935,000 with one guess. The conditional probabilities require
the actual arithmetic answers.

The final one-thread nice-19 M4 arithmetic replay used 0.7793
internal CPU seconds, 1.44 elapsed and 68,157,440 peak resident
bytes. The factor profiles took 0.3932 CPU seconds versus 0.00352
for FLINT classifications and comparison. The survivor experiment
took 6.9633 CPU seconds to prepare and 1.3973 for the experiment,
9.13 elapsed, 209,240,064 peak bytes. Its independent replay took
6.5216 plus 1.2722 CPU seconds, 8.30 elapsed and 214,024,192
peak bytes. Pilots and development cost extra CPU. GPU and Colab
use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareykernel.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_diffusion_fareykernelpairs.py
~~~
