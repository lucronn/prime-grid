# How much can a sequence of modular probes screen?

## Protocol · 2026-12-16

Switch to the [wide binary population](digit_sieve.md) with
\(m=166096404,\ D=2^m,\ N=Dk+s,\ s=\pm1\), odd \(m\)-bit \(k\).
Grant all methods the same trial division through \(2^{84}\).
One possible shortcut is to build low-cost arithmetic expressions in
the multiplier and find a proper gcd or a rare prime-only equality.
Substitution \(k=-s/D\bmod N\) turns each fixed expression into
a rational constant. Test an upper bound on the benefit of an
entire adaptive collection of such expressions.

* Permit adaptive inspection of raw multiplier bits and arbitrary
  decisions on the observed bits. On the path with generic probe
  answers require at least one contiguous block of \(n=262144\)
  internal fair bits to remain unread. Also evaluate a block of
  \(2^{20}\) bits and the whole \(m-2\) internal bits. Allow
  arbitrary scoring, fitting and choice of positions subject to this
  restriction. Selection is uniform within each observed transcript,
  with up to \(2^{40}\) independent screened proposals. Include
  candidates generated uniformly inside a prescribed block.
* Allow up to \(2^{40}\) modular tests per path. Use a budget
  \(\log_2|A|\le2^{d+72}\) for the product of all nonzero integers
  tested after substitution, counting denominators as well. Relate
  this to \(d\) layers of modular arithmetic, beginning with
  \(d=2048\). Numerical values of residues are hidden except for
  zero, unit or proper gcd, with proper gcd giving a composite.
  Test whether the actual prime fraction in every generic leaf is
  below \(1/24\) and whether the sieve alone can save even 30×.
  Account separately for any other path that can reach a prime.
  An impossibility claim must cover a predictor deliberately
  choosing its favorite admissible leaf.
* Refine the complete-interval calculation from 2,048 to millions
  of layers. Use bands of primes and upper and lower inclusion
  bounds to estimate the depth required for 10×, 100×, 1,000×,
  10,000× and 111,000×, even assuming an optimal choice of the
  prime divisors in the product. Compare the twelve-test ceiling
  with ordinary conditional odds. Include proof and replay.
* On **both signs** at \(m=11,13,17\), exhaust all odd \(m\)-bit
  multipliers, with exact labels by trial division. Sieve through
  17 first. Let \(b\) be bit \(m-2\) of \(k\). Probe
  \((k+1+b)^{60}-1\). Then read bit \(1+b\), set \(c\) to
  3 plus that bit, and probe the denominator \(k-2\) and the
  equality \(((k+c)/(k-2))^{84}=1\). Stop at the first nonunit
  and retain a full zero for further testing. Compare every gcd
  with the substituted integer, require complete prime retention
  and report the remaining uniform yield against the common sieve
  and trial division through 97. Include an intentional constant
  \(673\cdot545\) at \(m=5\) to test both kinds of full equality.
  Measure all stages, including generation and labeling. Test
  the band inequalities independently on small prime sets.

The small populations are identity checks, with no trained predictor
or tuned selection cutoff. The target bound must follow from the
mathematics. The earlier confirmation sets stay reserved.

### Stronger classes after the initial calculations

The initial bound was 2.88716% with a contiguous block of 262,144
free bits. Try any class that is a uniform mixture of progressions
of at least \(2^n\) multipliers, with arbitrary integral steps.
When the step has odd factors, remove those factors from the
Fourier and sieve calculations together. Test all strides 1–64
on the odd index of the \(m=17\) interval at both signs, using
all initial offsets. Require the predicted absence of primes in
each progression with a common divisor. Check the adjusted harmonic
bound and the nonunit exclusions on the remaining progressions.

## What the screen can distinguish

For a fixed sign, \(2^{m-2}\) different candidates have exactly
100 million digits. The analytic comparison uses their true prime
fraction and grants trial division through \(2^{84}\) for free.
At \(d=2048\) the following are upper bounds, rounded up. The
last column grants free observation, scoring, screening and retries.
Each full test or successful proof costs 26.11 days and independent
replay another 26.11 days in the parity scenario.

| Information available to the score | \(n\) | Prime fraction on a generic transcript | Union bound for 12 tests |
| --- | ---: | ---: | ---: |
| All bits except a contiguous 32 KiB block | 262,144 | 2.88716% | 34.646% |
| All bits except a contiguous 128 KiB block | 1,048,576 | 0.72166% | 8.660% |
| A million adaptive Jacobi symbols on 160-bit integers | 6,096,402 | 0.12412% | 1.490% |
| Modular probes alone | 166,096,402 | 0.004556% | 0.05467% |

The probability of reaching a prime on any other transcript among
\(2^{40}\) independent screened proposals is below \(2^{-260006}\).
The sieve saves less than **25.86908×** within a primitive progression,
even if every possible prime factor of the probe product were chosen
optimally. These bounds hold separately for both signs.

### Transcripts and arithmetic cost

Fix the random choices and external training data. A generic execution
uses the observed bits and carries out arithmetic as rational numbers
after setting \(k=-s/D\). For a zero numerator answer zero, and for
a nonzero numerator answer unit. Check denominators and attempted
inversions as probes, handling formal zeros explicitly. Multiply all
nonzero tested numerators and denominators on this path to obtain
\(A\). Every candidate with \(\gcd(N,A)=1\) follows this transcript,
by induction on the probes. Any deviation on a **prime** input
requires \(N\mid A\). A proper factor already certifies a composite.
There can be many composite inputs with a full zero.

One sufficient budget is \(2^{40}\) probes at depth at most \(d\)
from integers or rationals with log base two of numerator and
denominator magnitudes at most \(2^{30}\). This includes the
substituted input. A layer of binary additions, subtractions,
multiplications or divisions at most doubles this bound and adds
one. Thus the two integers of a probe together cost at most
\(2^{d+32}\) bits of logarithmic size. For all probes
\[
 \log_2 |A|\le 2^{d+72}.
\]
The proof applies directly whenever this inequality holds. For
example one may also substitute into integer polynomials of degree
at most \(2^d\) and coefficient bit length at most \(2^{30}\),
clearing powers of \(D\). The formal depth can differ from runtime.
A branch on the bits of a computed modular residue, a variable
exponent read from the hidden block, or a new constant selected
using unobserved data requires a separate analysis.

After observing the raw bits along a generic path, freeze the
remaining bits outside one untouched internal block. The candidates
are uniform in a progression of length \(2^n\) before trial division.
The block can vary across leaves. More generally, allow a mixture of
uniform draws on progressions of \(K\ge2^n\) distinct candidates
\(N_i=a+ti,\ 0\le i<K\), with positive step \(t\) and no wrap.
For a global mixture, conditioning further on a component can only
raise the maximum of the component prime fractions. This allows
ranking by any combination of the stated observations. It also
allows direct generation in a preferred component.

For example an adaptive Jacobi query \((b/N)\) with
\(0<|b|<2^{160}\) is determined by \(N\) modulo the odd part
of \(|b|\) and modulo 8 by quadratic reciprocity. The latter is
fixed by the sign. On each transcript, reveal the whole residue of
the original odd-multiplier index modulo the lcm of the queried
odd parts. After a million such queries the lcm is below
\(2^{160000000}\), leaving at least \(2^{6096402}\) indices in
every residue class. The choice of each numerator can depend on
earlier observations. The third row uses these symbols in addition
to the modular probes, without extra raw bits.

If \(\gcd(a,t)>1\), the common divisor is below every candidate
by the size and range of the progression. All are composite.
For the survivor-count ratio require \(\gcd(a,t)=1\) in each
component compared. This is automatic for raw bit blocks. The
distinction matters. For a prime \(2^{84}<q<2^{85}\), choose a
long progression of odd multipliers in the one class modulo \(q\)
giving \(q\mid N\). Many pass the ordinary sieve, but one probe
of \(q\) removes every input.

## Bounding the number of rejected inputs

In a primitive progression omit all primes of \(t\). For any
squarefree product \(u\) of other primes the fraction divisible
by \(u\) differs from \(1/u\) by at most \(1/K\), since exactly
one residue modulo \(u\) is forbidden. This holds even for \(u>K\).
Let \(B=\max(94,d+73)\), with \(B\le15000100\) in the calculations.

### Compare to the smallest eligible primes

The prime divisors of \(A\) together with the trial primes cost at
most \(2^{d+72}+84\cdot2^{84}\) bits in their squarefree product.
There are enough eligible primes through \(2^B\) to replace this
set by the same number of smallest eligible primes in increasing
order. Indeed for \(X=2^B\) the central binomial coefficient
\(\binom{X}{X/2}\ge 2^X/(X+1)\) divides the lcm of \(1,\ldots,X\)
by the factorial valuation formula. Higher prime powers contribute
at most \(B\sqrt X\) bits of this lcm, so
\[
 \sum_{p\le X}\log_2 p\ge X-\log_2(X+1)-B\sqrt X>3X/4 .
\]
Omitting primes of \(t\) costs at most \(2m\) bits. The remaining
sum exceeds the displayed budget even at \(B=94\).

The replacement primes serve only to count intersections and
bound the independent product. Each actual prime is at least its
replacement. This comparison alone would not give monotonicity
of the true finite counts.

### Explicit product estimates

Write \(P(v)=\prod_{3\le p\le 2^v}(1-1/p)\), and \(P_t(v)\) for
the same product omitting primes of \(t\). For \(v\ge u\ge84\),
put \(E(u)=1.41/(u\log 2)+3\cdot2^{-42}\). Then
\[
 P(v)^{-1}\le e^\gamma v(\log 2)e^{E(v)}/2,\qquad
 \frac{P_t(u)}{P_t(v)}\le\frac{P(u)}{P(v)}
 \le\frac vu e^{E(u)}.
\]

For a derivation use \(J(x)=\sum_{p^j\le x}\log(p)/p^j\) and
\(F(x)=\sum_{p^j\le x}1/(jp^j)\). With \(c(x)=J(x)-\log x\)
one has \(-1\le c(x)\le0.41\) for \(x\ge1024\).
The lower bound follows from
\(\log(n!)\ge n\log n-n+1\) and \(\log(n!)\le nJ(n)\),
putting \(n=\lfloor x\rfloor\). For the upper bound, rounding the
factorial valuations costs at most \(\psi(n)=\sum_{p^j\le n}\log p\).
The central binomial bound gives
\(\psi(n)-\psi(\lceil n/2\rceil)\le n\log2\). Iterate and use
\(\log(n!)\le n\log n-n+1+\log n\) as in the
[independent binary calculation](digit_check.py).

Partial summation gives
\[
 F(x)=\log\log x+C+c(x)/\log x-
             \int_x^\infty c(y)\frac{dy}{y\log^2y}.
\]
The error about the first two terms is at most \(1.41/\log x\).
To identify \(C\), use
\(\log\zeta(1+s)=s\int_1^\infty F(x)x^{-1-s}dx\).
After the substitution \(w=s\log x\) the right side is
\(-\log s+C-\gamma+o(1)\) as \(s\) decreases to zero,
since \(\int_0^\infty e^{-w}\log w\,dw=-\gamma\).
The bounded remainder above 1024 tends to zero under the integral
and the initial interval contributes \(o(1)\) to the difference.
The simple pole of zeta gives \(C=\gamma\).
For the ratio use the partial summation difference directly,
bounding the two boundary terms and integral together by
\(1.41/\log(2^u)\). Missing powers above \(x\) in the logarithm
of the reciprocal Euler product cost at most \(3/\sqrt x\).
Use \(2/x\) per prime up to \(\sqrt x\) and sum \(1/(j(j-1))\)
over the larger integers.

The calculator uses \(0.69314<\log2<0.69315\),
\(e^\gamma<1.782\) from \(H_{4096}-\log4096\), and upper
Taylor bounds with rational arithmetic. An earlier estimate using
only finite partial summation through 1,024 gives an independent
2,121-bit calculation with a weaker prime cap of 3.32855%.

### Grouped inclusion and exclusion

Partition the actual primes by the sizes of their **replacement**
primes. The base band ends at 84 bits. Starting from \(B\), take
successive upper bit cutoffs \(\max(84,\lceil B/2\rceil)\)
and repeat down to 84. There are at most 18 other bands.
In band \(i\), let \(x_i\) count the actual factors dividing the
input and use even order \(h_i\). Put
\[
 U_i=\sum_{j=0}^{h_i}(-1)^j\binom{x_i}j,\qquad
 V_i=\binom{x_i}{h_i+1}.
\]
Then \(U_i-V_i\le 1_{x_i=0}\le U_i\). Telescoping the product
of the upper weights and the true indicators gives
\[
 \prod_i U_i-\sum_i V_i\prod_{j\ne i}U_j
 \le 1_{\text{survival}}\le\prod_i U_i .
\]
Every subset in the lower weight occurs just once, either within
all cutoffs or one term over in exactly one band. If \(b_i\) is
the band's upper bit cutoff, its **replacement** product is at most
\(2^\ell,\ \ell=B+\sum h_i b_i\). Unique factorization bounds
the number of subsets by \(2^\ell\), so replacing actual
intersection frequencies by independent ones costs at most
\(2^{\ell-n}\). The reported cases have \(\ell+128\le n\).

In the independent model write \(P_i\) for band survival and
\(\lambda_i\) for the sum of reciprocal primes. The mean of \(V_i\)
is at most \(\lambda_i^{h_i+1}/(h_i+1)!\), and the mean of \(U_i\)
is at least \(P_i\). Thus the relative loss in the lower product
is at most the sum of these bounds divided individually by \(P_i\).
For the base band use \(h_i=62,\ \lambda_i<5,\ P_i^{-1}<54\).
For every higher band the product estimates give
\(\lambda_i<0.718,\ P_i^{-1}<2.05\). Use order eight throughout
for the primary result. Even 18 such bands give relative loss
below 0.0000052 including the base and counting error. The code
also allows lower even orders at larger depths.

If \(S\) is the true fraction avoiding the trial and probe primes
and \(S_{84}\) the fraction passing trial division alone, this gives
\[
 S\ge (1-\delta)P_t(B),\qquad
 \frac{S_{84}}{S}\le\frac{1+2^{-96}}{1-\delta}
                         \frac{B}{84}e^{E(84)}.
\]
Here \(\delta\) includes \(2^{-96}\) for the base band and rounding
of the intersection counts, using \(P(B)>2^{-24}\). With
\(d=2048\) the resulting \(S>0.000762668\) ensures more than
\(2^{n-11}\) generic survivors in any primitive component.

## Bounding actual prime fractions

Set \(z^2=2^{n-64}\). Use the [Gram argument](digit_sieve.md)
on reduced fractions of squarefree denominator \(q\le z\)
coprime to \(t\), including zero. Multiplication of frequencies
by \(t\) permutes the set. Distinct frequencies are separated
on the circle by at least \(1/z^2\). The normalized geometric
sum at a difference \(v\) has magnitude at most
\(1/(2K\|v\|)\), where \(\|v\|\) is distance to the nearest integer.
Summing outwards in both directions bounds each off-diagonal
row sum by \(2^{-64}(1+\log z^2)\).

For a prime candidate every Ramanujan sum at such a denominator
equals \(\mu(q)\) since the candidate exceeds \(z\).
Cauchy–Schwarz and the Gram bound give an upper bound for the
raw prime fraction by dividing the maximum absolute row sum by
\[
 \sum_{q\le z,\ (q,t)=1}\frac{\mu(q)^2}{\varphi(q)}
 \ \ge\ \sum_{j\le z,\ (j,t)=1}\frac1j
 \ \ge\ \frac{\varphi(t)}t\log z .
\]
The first inequality groups by the radical of \(j\).
For the second, separate each integer's part supported on the
primes of \(t\) and sum that part to infinity.
On dividing the raw bound by \(S\), the odd primes dividing \(t\)
up to \(2^B\) cancel. The larger ones cost less than
\(2m/[B(2^B-1)]<2^{-72}\) in the logarithm. Including the
factor 2 from the even step and the Gram error gives
\[
 \Pr(\text{prime}\mid\text{generic transcript and trial survival})
 \le \frac{4(1+2^{-36})}{(n-64)(\log 2)(1-\delta)P(B)}.
\]

For a prime on an exceptional transcript, the **first** departure
from the generic execution requires divisibility of \(A\) by that
prime. It therefore belongs to at most \(2^{d+72}/(2m-1)\)
distinct such primes in the component. The ordinary trial survival
exceeds \(1/64\) in each primitive component. Conditioning on it
and taking the union over \(2^{40}\) proposals gives the exceptional
probability in the opening table's comparison. Nonprimitive
components supply no primes. To handle adaptive bit observations,
fix the other independent proposals and the algorithm's random coins,
then follow the generic branches for the proposal of interest.
The raw bit transcripts partition the inputs. Within each transcript
the score sees the same result on every coprime input. Averaging
the uniform component bounds proves the claim, without a penalty
for the number of possible transcripts. All reads across retries
must be included. Directly generating divisors of \(A\) would
require a different distribution and a way to produce them.

## Scaling and costs

The following depths are the first ones **left open** by the
order-eight estimate on \(n=m-2\). Each concerns sieve savings
within the same population. Realizing the bound would require
a program producing the necessary prime divisors.

| Desired reduction in tests | 10× | 100× | 1,000× | 10,000× | 111,000× |
| --- | ---: | ---: | ---: | ---: | ---: |
| First depth left open | 747 | 8,126 | 81,917 | 819,825 | 9,100,794 |

At depth 1,900,000 and no bit inspection, the twelve-test
union bound is still below **48.926%**. At depths ten and
fifteen million the survivor ratios are bounded by 122,055
and 183,674 using orders 6/6 and 4/6 for the top and inner
bands. The prime ceilings then permit a twelve-test success
rate above 50%. This gives no algorithm to achieve it.

At depth 2,048 with modular probes alone the unconditional cap
requires at least **10,976** full tests for 50%, even allowing
disjoint successes. With one replay this is over 784.69 T4-years
at parity. The [ordinary conditional odds](digit_sieve.md) are
\(e^\gamma84/(2m)\). Under that marginal model and independence,
granting the entire 25.86908× reduction for free leaves about
59,494 full tests and one replay, or **4,253 T4-years**.
The measured discovery projection receives no discount.

For scale, 2,048 sequential square equivalents at the historical
Mersenne rate take 13.70 seconds, or **0.668 T4-years** if paid
on each of 1,539,058 ordinary proposals. Charging 9,100,794
such steps on every proposal gives 2,969 T4-years. Early exits
can change those charges. The analytic bounds grant free data
preparation, trial division, fitting, arbitrary work inside the
probe budget, witness selection and retries. Generation of the
complete 84-bit sieve, sustained Proth or Lucas timings and the
cost of an independently implemented replay remain unmeasured.
For the plus sign use Proth. For the minus sign a zero trace at
\((N+1)/4\) forces \(q=\pm1\bmod D\) at every prime divisor.
At the endpoint \(k=D-1\) the only possible smaller divisor
\(D-1\) cannot divide \(N\), since the remainder is \(-1\).
The [order proofs and controls](binary_rank.py) apply elsewhere.

## Small controls

Run [python3 -B probe.py](probe.py) and
[python3 -B probe_check.py](probe_check.py). The exhaustive
populations give the following counts.

| \(m\) and sign | Inputs | After 17 | Proved primes | After modular probes | After 97 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 11 plus | 512 | 184 | 71 | 149 | 126 |
| 11 minus | 512 | 184 | 70 | 143 | 125 |
| 13 plus | 2,048 | 740 | 232 | 584 | 493 |
| 13 minus | 2,048 | 738 | 223 | 624 | 488 |
| 17 plus | 32,768 | 11,832 | 2,849 | 9,471 | 7,899 |
| 17 minus | 32,768 | 11,835 | 2,751 | 9,063 | 7,900 |

Both screens retained all 6,196 primes. Uniform yield improved
**1.27349×** for the probes and **1.49803×** for the deeper sieve.
All 69,519 gcds matched the independent substituted calculation.
The main controls had no full zeros. The deliberately supplied
constant \(673\cdot545\) produced one prime and one composite
full zero. Exact trial labels agreed with strong composite witnesses
and separate Proth or Lucas certificates and replays.

Including generation, the initial sieve, each method's screen,
the full tests on its survivors and proof replay, times were
0.373 s for the baseline, 0.400 s for the probes and 0.361 s
for the deeper sieve. The comparison reuses each timed candidate
test for all methods retaining that candidate. This is one small
run, unsuitable for scaling runtime to the target. Trial labels
and independent probe calculations took another 0.029 and 0.037 s.
On the Apple M4 with Python 3.14.6 both scripts together took
0.75 s wall, 0.70 s CPU and under 36.1 MiB peak RSS.

For each of two 12-prime sets all 4,096 incidence masks met
the pointwise band inequalities. Two progressions of length
4,096 gave lower/actual/upper counts 1,188/1,189/1,252 and
2,701/2,701/2,701. Of 4,160 stride controls, 770 had a common
divisor and none of those contained a prime. Independent review
verified the arithmetic, rare prime branch and thresholds, and
identified the nonprimitive exception to the ratio comparison.
