# Counting 134,217,728 Proth candidates with two Bernoulli windows

The low 30 bits of each of two **ordinary rounded-down values**
determine the exact prime count in this family. If the count is
positive, at most 27 further pairs locate a prime. The 56 windows
require at most 1,680 output bits. This reduces the number of
Bernoulli indices dramatically relative to [one formula per
candidate](proth_wilson_signal.md). The cost of producing even
the first two windows at prize size remains open.

I checked the count and selection procedure on 27 small families
using exact Bernoulli rationals, then checked the full 27-factor
selection logic with synthetic inputs. [Replay](proth_divisor_count.py)

## Choosing a population that fits the formula

Set \(m=332192808\), \(B=2^m\), and let \(W\) be the product of the
first 27 primes congruent to 1 modulo 6. The largest is 277, and
\(W\) has 178 bits. For each \(w\mid W\) consider the inputs
\[
             n_h=1+Bh,\qquad h\mid w .
\]
The full family has \(2^{27}\) members. The input with \(h=1\)
has 100,000,000 decimal digits and a factor 97. All others have
100,000,001 through 100,000,053 digits. The small-factor sieve
through 509 left 42,475,524 possibilities. The independent-indicator
model estimates an 87.34% chance that at least one is prime.
This estimate is sensitive to the model for this structured set.
[Joint sieve, dependence checks and assumptions](proth_divisor_odds.md)

I also checked the sieve by separating alternating primes in the list
into groups of 14 and 13. For each trial prime \(q\), each product \(y\)
on the right with \(q\nmid By\) contributes its bit to a bucket indexed
by \(-(By)^{-1}\bmod q\). Each product \(x\) on the left accumulates
the union of the buckets at \(x\bmod q\). Counting excluded bits
gave 59,604,610, 79,528,754, 87,335,291 and 91,742,204 through
17, 97, 277 and 509 respectively, agreeing at all four checkpoints.

Every input has \(h<2^m\) and \(n_h\equiv17\bmod24\). At a prime,
Euler's criterion gives \(3^{(n_h-1)/2}\equiv-1\bmod n_h\).
Conversely that congruence forces every prime divisor to exceed
\(2^m>\sqrt{n_h}\). An identified input can therefore receive a
deterministic Proth proof and independent verification.

## Two terms for a count of any size

Write \(\mathcal B_d\) for the Bernoulli numbers and define
\[
 C(w)=\mathcal B_{Bw}-\mathcal B_{Bw/2},\qquad
 S(w)=\sum_{\substack{h\mid w\\ n_h\ {\rm prime}}}1/n_h .
\]
By von Staudt–Clausen, the fractional part of an even-index
Bernoulli number is that of \(-\sum_{p-1\mid d}1/p\) over primes.
Subtracting at these two indices keeps exactly the predecessors
whose 2-adic valuation is \(m\). Hence
\[
 J(w)=C(w)+S(w)\in\mathbb Z,\qquad
                  0\le S(w)<2^{27-m}.
\]
The [linear 2-adic expansion](proth_wilson_signal.md) gives
\(C(w)\equiv0\bmod 2^{m-1}\). Each \(1/n_h\equiv1\bmod 2^m\).
Thus the nearest integer \(J(w)\) modulo \(2^{28}\) equals the
prime count. Even a count of \(2^{27}\) fits.

For \(d=Bw\) or \(Bw/2\) request just
\[
             L(d)=\lfloor4\mathcal B_d\rfloor\bmod 2^{30}.
\]
With the floor convention also for negative values, the answer is
\[
 \boxed{\left\lfloor\frac{L(Bw)-L(Bw/2)+2}{4}\right\rfloor
                                                  \bmod2^{28}.}
\]
Truncating each term introduces strictly less than \(1/4\) error
in their difference since both truncations are downward. The
remaining reciprocal tail is less than \(1/4\). The formula also
works with approximations to \(\mathcal B_d\bmod2^{28}\) having
circular error below \(1/8\) each, by rounding their difference
directly. This avoids having to resolve an arbitrarily close bit
boundary when using a numerical approximation.

Start at \(w=W\). If the first count is zero, the whole family is
composite. Otherwise visit each prime \(p\mid W\) once. Delete it
from \(w\) if the count at \(w/p\) is positive. A retained factor
was necessary for every hit at that step and stays necessary as
the set shrinks. At the end a hit still exists and its multiplier
contains every retained factor, so it equals the final \(w\).
This argument allows any number of primes and needs no stochastic
assumptions.

## What computing one window would take

The two initial indices have 332,192,986 and 332,192,985 bits.
The smaller of all possible indices is \(2^{332192807}\). Even
writing out an exact Bernoulli numerator is impractical since
\[
       |\mathcal B_d|=\frac{2d!\,\zeta(d)}{(2\pi)^d}
                        >2\left(\frac{d}{2\pi e}\right)^d .
\]
For the straightforward real zeta series with a positive-tail
error bound, each omitted term through \(k=\lfloor d/18\rfloor\)
would individually contribute more than one in absolute value.
That approach already requires more than \(2^{332192802}\) terms
at the smallest index. The 2-adic computation alone returns a
zero difference at 28 bits and loses the required real correction.

Using the [earlier planning allowance](shift_budget.json) of
2,256,001 seconds per proof or independent check, plus 1,000
seconds for setup, leaves 27,022,998 seconds in a 365-day year.
With 56 separate terms this permits **5.58 days per term** on
average, including any remaining costs. That is a research target.
The direct methods above exceed it. The proof allowance was
extrapolated from earlier hardware work and would need confirmation
for this family.

## An alternative when several distant windows are available

Ten Bernoulli numbers suffice to recover the first four power sums
and the count, without an adaptive search. Let
\[
 (r_i)=(1,5,11,17,23),\quad
 (\lambda_i)=(31671,-17204,9384,-3795,680),\quad
 Z=\sum_i\lambda_i C(r_iW).
\]
The weights sum to \(D=20736\), with \(\sum|\lambda_i|=62734\),
and annihilate powers one through four of \(r_i\). Each added
prime \(r_i>1\) is 2 modulo 3, so every new \(1+Br_ih\) is a
multiple of 3 larger than 3. Therefore the reciprocal tail in
each term is exactly the same and \(J=Z+DS(W)\) is integral.

To verify that \(2^{5m-6}\mid Z\) in the 2-adic sense, use
\[
 (1-2^{d-1})\mathcal B_d
  =\frac12\sum_{j=0}^{d_{\max}}2^j\mathcal B_j
          \frac{d(d-1)\cdots(d-j+1)}{j!}
\]
at each index. Padding through the largest index adds zero terms.
The omitted correction \(2^{d-1}\mathcal B_d\) has valuation \(d-2\).
For even \(j\ge2\) the scalar of the falling factorial has valuation
\(s_2(j)-2\ge-1\), using the binary population count and von
Staudt–Clausen. The same bound holds for \(j=1\), and higher odd
terms vanish. The polynomial's coefficients thus have valuations
at least \(-1\). The constant cancels in each difference. Powers
one through four cancel under the weights. Every higher power
contributes at valuation at least \(5(m-1)-1\).

Put \(M_j=\sum_{n_h\ {\rm prime}}h^j\) over the original divisors.
Expanding \(1/(1+Bh)\) gives
\[
              J\equiv D\sum_{j=0}^4(-B)^j M_j\pmod{2^{5m-6}}.
\]
For \(j=0,\ldots,4\), take \(b_j=42+178j\). The lower powers
together contribute less than \(1/4\) after division by \(B^j\),
and higher ones are zero modulo \(2^{b_j}\). For each of the ten
terms take the floor after scaling by \(2^{18-jm}\), modulo
\(2^{18+b_j}\). Using the weighted differences gives error less
than \(62734/2^{18}<1/4\) in \(Z/B^j\) modulo \(2^{b_j}\). In fact
the lower powers and tail together are below \(2^{-1000}\) here.
Round, multiply by \((-1)^j\) and reduce modulo \(2^{b_j}\) to
obtain \(DM_j\) exactly, then divide by \(D\). Newton identities
recover every multiplier when there are at most four primes.

## Checks

* Exact FLINT Bernoulli values gave 100 ordinary windows across 27
  small selection runs with \(m=6,8,10,12\). Counts zero through
  three occurred. The code used a counter of one bit more than the
  number of factors, plus two fractional bits. All counts and
  returned hits matched independent primality checks. The count
  identity also works when a small example exceeds Proth range.
* At full tree depth 96 synthetic trials covered zero through 128
  hits at selected counts, including both possible truncation carries.
  These trials supplied the windows from planted labels.
* Four exact ten-term combinations checked the reciprocal and
  divisibility identities. Twenty component differences matched a
  separate falling-factorial evaluation modulo powers of two.
* Five larger controls used \(m=138,140,142,152,190\) and the
  first six factors. Independent Proth and FLINT results supplied
  the reciprocal tails. Combining these with the 2-adic calculation
  recovered all five moments and the correct sets of zero through
  four prime multipliers. These verify the readout given the tails.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_divisor_count.py
