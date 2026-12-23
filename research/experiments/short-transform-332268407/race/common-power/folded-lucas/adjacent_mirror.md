# Comparing the centered roots of consecutive squares

One binary decision can screen a [Riesel survivor](paired_band.md).
Given only \(n,z\), predict which of **\(z\) and \(z-1\)** has its
modular square root closer to zero. The sampling procedure supplies two
roots for scoring. On a prime each distance is unique. On a composite
in the screened block, even the best possible fixed answer table for
\(z\) has accuracy below **75.0016%**. A second sampler uses two ordinary
modular squarings and allows an arbitrary gap between the squares.

The expensive predictor computes both roots by powering. On the four
small primes it was correct on all 387,576 unit draws. Computing just
one root and comparing to a quarter turn gave 74.497% to 74.900%.
The inexpensive variants below gave at most 52.235%. This leaves the
cost of the comparison unresolved. [Code](adjacent_mirror.py) ·
[Counts and budgets](adjacent_mirror.json) · [Independent pairs](free_mirror.py)

## Generating a question with a known answer

Write \(d(x)=\min([x]_n,n-[x]_n)\) and
\(s(x)=\operatorname{sgn}\sin(2\pi x/n)\), with \(s(0)=0\).
Draw \(t\) uniformly modulo \(n\). Give a zero draw a pass.
A nonzero nonunit yields a factor. For a unit use
\[
 c=1/4\bmod n,\qquad u=c/t,\qquad x=t+u,\quad y=t-u,\quad z=x^2\bmod n.
\]
Then \(y^2=z-1\bmod n\). The product-to-sum identity gives
\[
                 s(t)s(u)=\operatorname{sgn}(d(x)-d(y)).
\]
Indeed twice the sine product equals the cosine at \(y\) minus the
cosine at \(x\). A tie would imply \(x=\pm y\bmod n\) and hence \(t=0\)
or \(u=0\). Conversely any roots of \(z,z-1\) give a unique unit
\(t=(x+y)/2\) with \(u=(x-y)/2\). This bijection includes zero roots.

A prime \(p\) in the block is 3 modulo four, so raising each square to
\((p+1)/4\) supplies a correct comparison. Only the predictor sees the
square label. The sampler retains the roots to score the response.
A passing screen advances to a [deterministic Lucas test](proof.md).

## Why the composite ceiling holds

Every composite has at least two distinct prime divisors by the
[power exclusion](stream_signs.md). Write \(n=ab\), taking \(a=q^e\)
the smallest maximal prime power, so \(\gcd(a,b)=1\), \(b>\sqrt n\)
and every prime divisor exceeds \(2^{30}\). Choose
\(h=1\bmod a,-1\bmod b\). Replacing \(t\) by \(ht\) replaces \(u\) by
\(hu\) and preserves \(z\). On a disagreeing pair a single prediction
can be correct only half the time. On uniform units the accuracy is
therefore bounded by
\[
 \frac34+\frac14 C,\qquad
 C=\mathbb E_t\,s(t)s(ht)s(c/t)s(hc/t).                         \tag{1}
\]
The predictor may use any fixed function of \(z,n\), also with fresh
independent random coins. Giving it the sampled root \(x\) changes the
information available.

For squarefree semiprimes (1) is exact for the best answer table.
Locally each square root has two sign choices or a single zero.
Up to global negation there are at most two distances for \(x\), and
similarly for \(y\). Each list is uniform and the lists are independent
at fixed \(z\) by the bijection. Duplicate a singleton to obtain a
two-by-two array of comparisons. The involution simultaneously exchanges
both rows and both columns. Sort each list. A threshold array is
monotone along its rows and columns. If there are two positive entries
they share a row or column, so both opposite pairs disagree. With one
or three positives exactly one opposite pair disagrees. The constant
arrays have no disagreements. In every case majority voting attains (1).

### Estimating the correlation

Use the normalized additive Fourier coefficients of \(s\) on the
\(n\)-grid. They vanish at zero and have magnitude at most \(1/|k|\)
for nonzero centered \(k\), by summing the two geometric intervals.
Apply Fejér weights \((1-|k|/D)_+\) with \(D=2^{128}\), obtaining
coefficients \(A_k\). The kernel is nonnegative with mean one.
The smoothed function is bounded by one and its squared error on the
full grid is at most
\[
  2\sum_{1\le k<D}D^{-2}+2\sum_{k\ge D}k^{-2}<9/D .
\]
The unit fraction exceeds 0.98 since \(n\) has fewer than
\(332192839/30\) distinct prime factors. Each of the four arguments in
(1) is uniform on units. Telescoping the product and using Cauchy
bounds the total smoothing error by \(16/\sqrt D\).

For indices \(k,l,r,j\) in the four expansions the resulting unit
average has phase
\[
                    (k+hl)t+c(r+hj)/t\bmod n.
\]
CRT splits this into averages on \(a,b\), with unit rescalings.
For a modulus \(v\) the classical Weil–Estermann Kloosterman bound is
\[
 \left|\sum_{w\bmod v}^{*} e^{2\pi i(Aw+B/w)/v}\right|
       \le \tau(v)\sqrt{v\gcd(A,B,v)} .
\]
At \(b\), unless \(k=l,r=j\), one of the differences is nonzero of
size below \(2D\). Hence the normalized bound is at most
\(2b^{-1/2+1/30}\sqrt{2D}\), using
\(\tau(b)\le b^{1/30}\) from \(v+1\le2^v\) at each prime exponent.
The four coefficient sums cost at most \([2(1+\ln D)]^4\).
With \(b>2^{166096419}\) the combined contribution is below
\(2^{-77000000}\).

On the diagonal the absolute coefficients sum to at most
\((\sum_k|A_k|^2)^2\le1\). The \(a\)-parameters are \(2k,2cr\) up to
unit scalings. Unless \(q\mid k\), the normalized Kloosterman bound is
\[
       (e+1)q^{-e/2}/(1-1/q)\le 2q^{-1/2}/(1-1/q).
\]
The exceptional \(k\) contribute at most
\(\sum_{q\mid k}|A_k|^2\le4/q^2\). Combining these bounds gives
\(|C|/4<0.000016\), with room for the single zero draw as well.
This explains why even a semiprime-specific universal ceiling is
very close to 75% at this cutoff. The small controls have much
smaller factors and can exceed the prize-size ceiling.

## A second sampler with no inverse

Draw \(x,y\) independently uniformly modulo \(n\). Show the predictor
\(x^2,y^2\bmod n\) and score the comparison of \(d(x),d(y)\), accepting
ties. This needs two modular squarings. The comparator must work for
general square pairs. An algorithm specialized to consecutive inputs
requires the preceding sampler.

Now \(t=(x+y)/2,u=(x-y)/2\) are independent uniform residues. The
same involution changes both roots by \(h\). The target vanishes on
\((2n-1)/n^2\) of draws, so the upper bound is
\[
       \frac34+\frac{2n-1}{4n^2}
       +\frac14\left(\mathbb E_t s(t)s(ht)\right)^2 .
\]
Write \(t=ib+ja\bmod n\), with \(i,j\) independent uniform modulo
\(a,b\). The sign product is the sign of
\(\sin^2(2\pi i/a)-\sin^2(2\pi j/b)\).
Equivalently it compares \(\|2i/a\|\) to \(\|2j/b\|\), where the
double bars measure distance to the nearest integer. For either odd
grid the CDF of that distance differs from its continuous counterpart
by at most the reciprocal grid size, also with strict inequalities.
Averaging strict and non-strict comparisons first over \(j\) gives
error at most \(2/b\) relative to \(4\|2i/a\|-1\). The latter has
mean \(-1/a^2\) over \(i\), by summing the grid distances.
Using the resulting \(2/b+1/a^2\) bound gives accuracy
below **\(3/4+2^{-59}\)** for the screened block.
[Independent replay](free_mirror.json)

## Limits of a short arithmetic comparison on primes

Allow a binary decision tree with up to four million tests along each
path. A test checks interval membership modulo \(p\) or a quadratic
character sign on a rational function of the supplied input. Both
degrees are at most \(2^{4000000}\). Fix conventions for zero and
poles. Choices can depend on previous answers and the modulus.
This covers arithmetic by short modular multiplication and inversion
chains followed by such decisions, provided their resulting degrees
meet the bound. It leaves general bit operations open.

* With \(z\) as input, accuracy differs from 50% by less than
  \(2^{-38000000}\).
* Even given \(x=t+c/t\), accuracy is below
  \(75\%+2^{-38000000}\) in this model. This also covers a modular
  root of \(z\) oriented by the prime's quadratic character, by
  allowing one additional sign probe. The composite bound (1)
  applies to algorithms receiving \(z\) alone.

To see this, expand each interval indicator or its complement by
additive characters, with absolute coefficient sum below \(2^{29}\)
by the geometric sum. Each character decision expands into a constant
and a quadratic character, away from zeros and poles. Split off
identically zero functions as constants. Expand over all paths, at
most \(2^v\) for depth \(v\). The terms have a combined absolute
weight below \(2^{30v}\). The product of the input sine signs contributes
two further Fourier sums of total absolute weight below \(2^{62}\).

For frequencies \(k,l\ne0\) the additive phase of each term is
\(kt+lc/t+R(z)\) or \(kt+lc/t+R(x)\) and the multiplicative factor
is a quadratic character of another rational function. The former
phase cannot be constant since \(z\) is even in \(t\). The latter
can be constant only when \(k=l\), by the involution \(t\mapsto c/t\).
After substitution the degrees and total exceptional points per term
are bounded by \(16(v+1)2^{4000000}\). A nonconstant phase has a
pole of positive order below \(p\), excluding Artin–Schreier form.
The mixed additive and multiplicative Weil bound, including the
discarded poles and zeros, bounds the normalized contribution of
each such term by \(2^{4000040}/\sqrt p\). This uses the usual
conductor estimate from the sum of the pole orders, the number
of distinct zeros and poles of the character, and the deleted points.
Even after summing the expansion and allowing one extra probe the
total error is below \(2^{-38000000}\).

In the \(x\)-input case keep the diagonal exactly. Its contribution
before applying the predictor is the normalized convolution
\[
 \sum_k\widehat s(k)^2 e^{2\pi i k x/p}
       =4d(x)/p-1+[x=0]/p .
\]
Indeed for \(1\le x\le(p-1)/2\) there are \(x-1\) positive-positive
and \(x\) negative-negative pairs summing to \(x\), with two zero
products, and the function is even. At zero the mean is \(-(p-1)/p\).
The average absolute convolution on the uniform grid is
\((p^2-1)/(2p^2)\). Its absolute value is piecewise linear with
bounded total variation, so its Fourier absolute sum is
\(O(1+\ln p)\) by summation by parts. Replacing a uniform \(x\) by
\(t+c/t\) therefore costs at most \(16(1+\ln p)\sqrt p/(p-1)\)
by the Kloosterman bound. Thus even the optimal diagonal contribution
to correlation is at most \(1/2\) plus a negligible error. Accuracy
equals half of one plus the correlation.

## Measurements and required cost

On each input the replay enumerated every unit and then separately
enumerated all pairs of roots at consecutive square labels. The
resulting two-bin vote counts agreed at every label. Over the four
primes 22,783, 28,927, 94,207 and 241,663 the accuracies were

| Method | Minimum | Maximum |
| --- | ---: | ---: |
| Compare the two complete modular roots | 100% | 100% |
| Threshold one complete root at a quarter turn | 74.497% | 74.900% |
| Stop both modular powers one squaring early | 50.101% | 50.698% |
| Compare the centered square labels | 49.627% | 50.226% |
| Jacobi sign of \(2z-1\) | 49.803% | 50.126% |
| Compare lifted binary roots | 50.608% | 52.234% |

For the binary approximation add the first multiple of \(n\) making
each label 1 modulo 8. Lift its square root congruent to 1 modulo
four using [Newton iteration](hensel_phase.md), then compare centered
distances on the binary grid. This last experiment tests a separate
digital operation. The small data provide no prize-scale guarantee
for it.

The four composite controls gave 50.15% to 52.83% with the full
powering formula. The best possible table attained (1) on each.
The replay also checked five full four-sign Fourier expansions
including a repeated prime factor, and 604 convolution values.
The separate inverse-free replay checked 103,349 prime pairs and
826,350 draws over 38 composite splits, including nonunits.

Use the [30-bit Riesel model](screen_band.json) and
[four-wise independent stopping analysis](shift_budget.md). For the
exact case demand 384 passes in a row. At 95% prime accuracy start
at zero, add one per pass, subtract seven per miss, reject at or
below zero and advance at 420. Cap this walk at 1,536 trials.
Use a conservative composite pass probability of 0.751 and the same
rounding allowances as the earlier walks. For two draws use separate
independent random streams. The directed recurrences and overrun
bounds give the following conditional budgets.

| Assumed prime accuracy | Candidates | Total trial cap | Seconds per trial | Modeled success floor |
| --- | ---: | ---: | ---: | ---: |
| 100% | 4,400,000 | 17,900,000 | 1.509719 | 50.7219% |
| 95% | 7,450,000 | 35,650,000 | 0.758035 | 51.2615% |

These allowances include sampling and comparison, after the existing
sieve and two proof slots. Even one complete power takes a chain of
roughly 332 million squarings. A comparison meeting the allowance
has yet to be found.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B adjacent_mirror.py
    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B free_mirror.py
