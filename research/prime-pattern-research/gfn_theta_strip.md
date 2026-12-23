# Two parity bits for the high-shift strip

## Protocol before the checks · December 21, 2026

Use the [ordinary interior histogram](gfn_circle_large_shift.md#a-sufficient-height-bound-for-every-composite)
at \(N=X^2+1\), \(h=\nu_2(X)\). Replace all its bins by
two bits indexed by \(\nu_2(a)\bmod2\), where a is the
positive even interior coordinate. Require that under
\(h\ge7,\ N<2^{6h-10}\) a composite passing both bits
has either a sixth power prime divisor or two distinct
square prime divisors. The [Gray-code formula](gfn_circle_gray.md#why-the-exponents-produce-gray-code)
predicts rejection for \(N=q r^e\) at \(e=2,4\) and a
failure at \(e=6\), with q and r distinct primes.
Predict a second failure at \(q r^2 s^2\) if the Gaussian
valuations at r and s differ by at least two. Seek both
failures explicitly. Test the ordinary bit, the two-bit
rule and the full histogram on identical inputs, with the
same screen. A missed prime or a counterexample to any
necessary condition rejects that claim.

* Take every multiple of 128 in \(32768<X\le65536\).
  Keep all rows. Enumerate positive even interior a by
  direct integer square roots and compare to proven prime
  factorizations. Count the positions and early trial
  divisions. Require both prime and composite controls.
  Independently check the two-color encoding by actual
  polynomial multiplication through index 4097, including
  every even \(2\le X\le64\). Use an element \(\eta\)
  of order five in the 16-element field and verify the
  proposed quartic \(V+\eta V^4=\Delta\) coefficientwise.
* For exponent 4 take r equal to 41, for exponent 8 take
  r equal to 97. Reserve exponent 16 with r equal to 97
  for a final check with unchanged rules. Use \(B=2^{40}D\),
  \(X=B^{L/2}\), D one modulo six, and the same direct screen
  through 32 on every label. For each of the above four
  patterns, using s equal to 257, take the smallest positive
  root at each seed prime, lift it to the desired power,
  solve the congruences for D and keep the first prime
  residual in at most 4096 steps. Include a prime control.
  Verify complete representations by Gaussian arithmetic.
  These are engineered checks of identities, without any
  estimation of incidence from the selected labels.
* Price the actual 6,151,504-row [shift-48 inventory](gfn_clipped.md#supply-and-independent-checks)
  under the [earlier repeated-power assumptions](gfn_divisor_marker.md#cost-of-a-possible-evaluator)
  with \(p=1+2^{23}k,\ k\ge512\), allowing the larger
  strike chance \(1/k\). Use all proven progression primes
  through \(k<65536\) and an integral bound beyond. Compare
  only marginal lifts to pairwise independent square strikes
  across primes, with arbitrary dependence between rows.
  Require less than .0001 full-list debit for the two-bit
  rule even under marginal lifts alone. Compare the ordinary
  bit and the prior 64-bit rule. Use the older independent
  occupancy and .99-density sensitivity, charging the full
  proof, replay, setup, retries and implementation risk.
  No speed credit without an evaluator. Use one low-priority
  thread, no physical labels or large modular roots.

### Width choice before running

An exponent-16 residual could take over 1,400 bits, whereas
the prior [537-bit engineered panel](gfn_circle_gray.md#cost-and-replay)
already used several CPU seconds. Move the three successive
exponents to 2, 4 and 8 with r equal to 41, 41 and 97
respectively and shift 32 throughout. Reserve 8 for the last
check. This bounds the largest full input below 700 bits.
The powers, screen and other controls are the same.

### Matched base correction before the extra prime check

The first prime at exponents four and eight shared D equal
to 67. Keep both as related design controls. For an extra
prime at exponent eight start at \(D=1003\), walk in steps
of six through at most 4096 positions and take the first
proved prime under the same screen. Confirm it is separate
from all fifteen previous D values. Keep the four distinct
exponent-eight composite controls from the original check.

## A quartic for the two bits

Let
\[
  W=\sum_{\substack{n>0\\\nu_2(n)\ \mathrm{even}}} z^{n^2},
  \qquad \Delta=\sum_{n>0,\ n\ \mathrm{odd}} z^{n^2}.
\]
In characteristic two the positive squares with odd root
valuation form \(W^4\), and \(W+W^{16}=\Delta\).
For any element \(\eta\) of order five in \(\mathbb F_{16}\)
put \(V=W+\eta W^4\). Then
\[
 V+\eta V^4=W+\eta W^4+\eta W^4+\eta^5 W^{16}=\Delta .
\]
The degree of V over \(\overline{\mathbb F}_2(\Delta)\)
is four. Indeed \(\Delta\) is transcendental over the
constant field and is a degree-four polynomial in V.
Powers of V with exponents 0 through 3 are independent
over the rational field in \(\Delta\), since after clearing
denominators the leading degrees in V differ modulo four.

At odd N the coefficient of \(\Delta V\) pairs one positive
odd root with one positive even root. The desired scalar is
\[
  [z^N]\Delta V+\eta^{h\bmod 2}
    =\eta[z^N]V^5+\eta^{h\bmod 2}.
\]
The term from \(V^2\) vanishes at odd degree. The endpoint
has been removed, so the coefficients of 1 and \(\eta\)
give respectively the even- and odd-valuation interior bits.
Equivalently the two full bits before removing the endpoint
are the coefficients of \(W^{17}\) and \(W^5\), since
\(\Delta=W+W^{16}\), with the other terms at even indices.
This expression uses one fixed field element. It has no
probabilistic polynomial-root error.

## Which composites can pass

A prime has empty interior. An even full count has an odd
interior count and therefore fails at least one of the two
bits. Suppose the full count \(\tau(N)/2\) is odd and N
is composite. Exactly one prime q has odd exponent and that
exponent is one modulo four. If there are neither two distinct
squared primes nor any prime to the sixth power, the only
possibilities are \(q^5,\ qr^2,\ qr^4\) with r distinct from q.

The first is impossible. In the Gaussian integers \(1+iX\)
and its conjugate are coprime, so for \(N=q^5\) one has
\(1+iX=\pm(a+ib)^5\), choosing a odd and b even. The real
part forces \(a=\pm1\), hence \(1-10b^2+5b^4=\pm1\).
The minus sign fails modulo five and the plus sign would
give \(b=0\) or \(b^2=2\), both impossible.

For the remaining shapes let \(r=a^2+c^2\) with a odd
and c even and put \(u=1+\nu_2(c)\). At \(qr^2\) the
[height argument](gfn_circle_large_shift.md#a-sufficient-height-bound-for-every-composite)
gives \(u=v<h\) and \(N>2^{6u-4}\), since the cofactor
root of norm r is itself a Gaussian prime. The stronger
cut \(N<2^{6h-10}\) implies \(u+1<h\).
At \(qr^4\), \(N>2^{8(u-1)}\), so \(u\ge h-2\) would
give \(N>2^{8h-24}\ge2^{6h-10}\) for \(h\ge7\).
Thus \(u+2<h\) for that case. By the
[orientation formula](gfn_circle_gray.md#why-the-exponents-produce-gray-code)
the interior valuations are \(u+\nu_2(j)\) for
\(1\le j\le e\) at \(N=qr^e\). The odd bins are
\(\{u,u+1\}\) at e equal to two and \(\{u+1,u+2\}\)
at e equal to four. Both bits are one in either case.
Consequently every composite passing both bits has a prime
to at least the sixth power or two distinct squared primes.
Only the implication from a nonzero result to compositeness
is used for a guaranteed rejection.

Both obstructions occur. At \(e=6,\ u+2<h\) the odd
bins are \(\{u,u+2\}\) and hence cancel. At \(qr^2s^2\)
let \(u,w\) denote the corresponding depths at r,s with
\(u+1<w,\ w+1<h\). Of the eight nonendpoint orientation
choices, three have the r index one, three have it two,
and two have it zero. The first six have depth u or
\(u+1\) according to that index, since the nonzero
s contributions are strictly deeper. The final two have
depth w and \(w+1\). All four bins are odd and both bits
cancel. The two-color rule retains false positives even on
screened high-shift power families.

## Matched checks

The [checker](gfn_theta_strip.py) found 32 primes in 256
consecutive multiples of 128. The ordinary bit selected
41 rows, the two colors and full histogram each selected
32, with 32 of 32 primes retained throughout. Uniform
ranking at the same quotas has expected yields 5.125 and
4, giving measured enrichments of \(256/41=6.244\) and
8 respectively on this census. Direct enumeration visited
6,299,392 even coordinates to find 767 interior points,
versus 933,574 odd trial divisors with early exit.
The 4,098 coefficients of the quartic through degree 4,097
and the 32 packed targets agreed with the independent checks.

All 15 original engineered controls passed the same through-32 screen.
Each column below gives D for \(N=(2^{32}D)^L+1\).
The last column uses the extra disjoint prime control,
\(D=1273\), at offset 45 with N of 339 bits. The initial
exponent-eight prime with \(D=67\) is a related design check.
FLINT proved every prime residual. Gaussian reconstruction
verified 20 interior points per exponent, including exact
norms and completeness by divisor counts. At each exponent
the ordinary bit retained all five, the two colors retained
the prime and the last two composites, and the full histogram
retained only the prime. No label rates are inferred from
these selected examples.

| Shape | L = 2 | L = 4 | L = 8 |
| --- | ---: | ---: | ---: |
| Prime | 85 | 67 | 1273 |
| \(qr^2\) | 336331 | 80677 | 203509 |
| \(qr^4\) | 81105019 | 390257587 | 11046444781 |
| \(qr^6\) | 1746147084529 | 304436489665 | 237179396716723 |
| \(qr^2\cdot257^2\) | 24482467399 | 25101794725 | 109142721709 |

These finite checks are exhaustive within the stated panels.
The two rules and outcomes were specified before the checks.
No fitted labels, feature selection or training enter the
test. The rate on the physical list is unmeasured.

## Conditional risk and price

The [shift-48 inventory](gfn_clipped.md#supply-and-independent-checks)
has \(M=6{,}151{,}504,\ h=100663296,\ H=333192839\).
It meets the cutoff. For every row after the 32-bit screen
assume that at each remaining prime \(p=1+2^{23}k\)
the probability of a strike is at most \(1/k\), and that
given a strike each further lift has conditional probability
at most \(1/p\). These are the
[earlier signed sensitivity assumptions](gfn_divisor_marker.md#cost-of-a-possible-evaluator)
on a different strip. The derivative of \(B^{2^{22}}+1\)
is a unit at any root modulo p, giving exactly one valid
lift out of p for uniformly distributed lifts. The actual
fixed products need the probabilistic assumption. None
of the following bounds uses independence between rows.

There are 5,011 proven progression primes with
\(512\le k<65536\). For the remaining k use all integers
and integrate \(1/(2^{23}k^2)\). The expected number of
distinct squared primes per row is bounded by
\[
 \delta=\sum_{\substack{512\le k<65536\\p\ \mathrm{prime}}}
           \frac1{kp} + \frac1{2^{23}\cdot65535}
   < 1.919270195\cdot10^{-11}.
\]
The sixth-power probability is bounded by
\(\delta/2^{128}\) since \(p>2^{32}\). With arbitrary
dependence between primes, the chance of at least two
squares is at most \(\delta/2\) by the first moment.
With pairwise independence of the square events at
different primes this improves to \(\delta^2/2\) by
the second factorial moment. Add the sixth-power risk
and multiply by M. Charge every false nomination as a loss.
The ordinary bit alone uses \(M\delta\). The earlier
random-word bound uses \(M\cdot55532140/2^{64}\) and
requires no lift assumptions.

Use the [same annual prices](gfn_circle_large_shift.md#annual-performance-requirement)
and independent occupancy assumption, with density factor
1 or .99. For each rule use the first n rows exceeding
.504091771761 gross probability plus its full-list debit.
Subtract .0040042001 execution risk and that debit.
The fixed 5,190,747.013 or 5,481,887.417 seconds include
setup, testing and proving one nomination, eight retries
and an independent replay. The remaining per-row seconds
must pay for the entire acquisition, coefficient and
selection work, including discarded rows.

| Rule | List debit | Rows at 1 | Rows at .99 | Net at .99 | Historical s/row at .99 | Slower s/row at .99 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Ordinary | .0001180640 | 4,101,618 | 4,143,049 | .500087629465 | 6.364118 | 6.293846 |
| Two colors, marginal lifts | .0000590320 | 4,100,922 | 4,142,346 | .500087634531 | 6.365198 | 6.294914 |
| Two colors, pairwise independent squares | \(1.1330\cdot10^{-15}\) | 4,100,226 | 4,141,643 | .500087632569 | 6.366279 | 6.295983 |
| Prior 64-bit word | .0000185186 | 4,100,445 | 4,141,863 | .500087589169 | 6.365940 | 6.295648 |

The numbers are conditional bounds within the specified
models. Both lift calibration and prime occupancy on these
products are open. The proof and checks await external
review. Literal extraction still scans at least
\(2^{166096402}-1\) interior positions on a physical row.
Credit zero time saved against
[112,812.853202 T4-years](gfn_wave_valuation.md#results-at-the-two-matched-budgets)
at .500088250031 modeled odds. The next decisive test is
direct extraction of the odd coefficient of \(V^5\)
given \(V+\eta V^4=\Delta\), including the cost of any
auxiliary data at the chosen index.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_theta_strip.py
~~~

The first low-priority Apple M4 run used 1.56 CPU and 1.66
wall seconds. The census used .5641 CPU seconds inside this
run. The separate extra prime and distinct-base check used
.62 CPU and .74 wall seconds including startup. Together
they used 2.18 CPU and 2.40 wall seconds, peak RSS
83,460,096 bytes. No accelerator or cloud work.
