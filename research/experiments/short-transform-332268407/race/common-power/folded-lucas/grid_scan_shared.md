# Can adaptive sieve reports on neighboring candidates pick a prime?

A 512 × 512 region contains 262,144 positions. I allowed the selector to
move every position after seeing previous results, learn **all** prime
divisors through \(2^{84}\) of each proposed value and choose a final
candidate anywhere on the grid. For the random starting points and
information rules below, the chance of a prime in 14 selections is
**under 0.005901%** for the Proth family and **under 0.003325%** for
the certified-step family. These bounds count actual primes. They require
no probabilistic model for which integers are prime.

| Grid | Uniform input bits at least | Upper bound per pick on ordinary transcripts | Minimum tests for 50% |
|---|---:|---:|---:|
| Proth | 166,096,403 | 0.000004214618 | 118,635 |
| Certified step | 221,243,945 | 0.000002374904 | 210,535 |

The test counts use the unrounded bounds and include the exceptional
transcripts. The 14 selections give a common budget for comparison.
The actual time to run a test in either family depends on the implementation.

[Replay](grid_scan_shared.py) · [Original grid observations](grid_scan_sanity.md) · [Candidate formulas and proof methods](grid_scan_walsh.md#inputs-and-observations)

## Which selections the result covers

Take up to \(2^{128}\) independent uniform integers \(u\) from
\([0,2^B)\) with B at least the indicated size. Each is a random starting
point shared by the positions of a grid. For example, the Proth grid uses
\[
 n=1+2^{166096406}(2^{166096404}+1+2u).
\]
It lies in \((2^{332192810},2^{332192811}]\), giving 100,000,001 decimal
digits. The other grid uses \(n=1+Q(h_0+2u)\) with a certified product
Q of 216,697 distinct 512-bit primes and an even starting multiplier.
[Order and discriminant proof](grid_circle_certified.md)

The selector sees each input only through the following information.

* Reveal \(u\bmod q\) for every prime \(q\le Y=2^{22}\).
* At each prime \(Y<q\le Z=2^{84}\), allow \(d=2^{18}\) distinct
  guesses of \(u\bmod q\). Each reply says whether the guess was correct.
  All guesses at all primes and across inputs may be interleaved and adaptive.
  The selector may use any model, randomness independent of the inputs,
  or external data fixed before drawing the inputs.
* A complete divisibility report for an affine neighbor \(A+Cu\) uses
  at most one guess per prime. A polynomial of degree k needs at most k,
  by listing the roots modulo q. An identically zero polynomial modulo q
  supplies a constant answer. Thus the allowance also covers nonlinear
  probes of total degree at most d. The selector may spend the budget on
  different sets of positions at different primes.
* The final tests each give a single yes/no answer. They check a chosen
  nonconstant affine target \(A+Cu\) for a prize-size prime, with integer
  coefficients, \(1\le |C|\le2^{332192811}\). A target outside the desired
  range counts as a miss. The selector can choose the input, shift and
  coefficient separately on each transcript. It may reuse a starting point.
  The screen budget covers the entire search on that input.

The proof uses the randomness of the starting points and the restriction
on observing them. Fixed Mersenne exponents, unrestricted access to the
bits, additional arithmetic traces from a partial primality test and pooled
queries about primality itself lie outside this result. The [binary-query
bound](grid_scan_walsh.md) uses a different observation rule.

## Uniform control of adaptive guesses

Follow the algorithm with every final primality answer provisionally
set to failure. It makes the same choices as the true run up through its
first success. Fix the random coins, one input of interest and the values
of every other input, leaving only the chosen u variable. Pad each prime
still unhit to d distinct guesses, continuing with unused residues.
Record the full replies, even if the selector sees only a summary.
The padded transcript specifies one residue at every small or hit prime
and d forbidden residues at every unhit prime. Every u satisfying those
conditions follows that transcript by induction on the guesses.

First compare with an ideal experiment that uses an independent uniform
residue at each prime. Give prime q an independent uniform rank from 1 to
q. The j-th distinct guess before a hit is correct precisely when its
rank is j. This has the required conditional probability \(1/(q-j+1)\)
given the earlier misses. After a hit all responses at q are determined.
Thus the hit indicators for \(q>Y\) are independent Bernoulli variables
of means \(d/q\), even for adaptive guessing.

Let \(W=\sum_{\rm hit,\ q>Y}\log_2 q\). Use 16 bands of primes with
base-two logarithm in \((a,b]\), using boundaries
\(22,26,30,\ldots,82,84\). For each band put
\[
 M_\pm(x)=e^\gamma\log x\, (1\pm0.2/\log^2 x),\qquad
 \mu_j=d\log(M_+(2^b)/M_-(2^a)).
\]
Natural logs are used unless marked. By the explicit Mertens inequalities,
\(d\sum_{2^a<q\le2^b}1/q\le\mu_j\). The sum of \(b\mu_j\) is less
than \(65.1d\). Convexity on \([0,84]\) gives
\(e^{tx}-1\le x(e^{84t}-1)/84\). With \(t=\log(70/65.1)/84\),
\[
 \Pr_{\rm ideal}(W>70d)
 \le \exp\{d[65.1(e^{84t}-1)/84-70t]\}<2^{-810}.
\]
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

Call a transcript ordinary when \(W\le70d\). The fixed residues then form
a progression modulo \(P\le 2^{2Y+70d}=2^{26738688}\). Indeed the product
of primes in \((m,2m]\) divides \(\binom{2m}m\le2^{2m}\), and the dyadic
intervals sum to fewer than \(2Y\) bits. The ideal transcript probability
is \(\alpha/P\), with
\[
 \alpha=\prod_j\alpha_j,\qquad
 \alpha_j=\prod_{\text{unhit }q\text{ in }j}(1-d/q)
 \ge e^{-16\mu_j/15},\qquad \alpha>2^{-544000}.
\]
Here \(d/q\le1/16\). The following count transfers the ideal calculation
to the actual finite interval of inputs.

## Counting all compatible starting points

On the progression count violations of the forbidden sets in each band.
For \(v_j\) violations and the even order \(E_j=2\lceil1.85\mu_j\rceil\),
let
\[
 U_j=\sum_{k=0}^{E_j}(-1)^k\binom{v_j}k,\qquad
 L_j=U_j-\binom{v_j}{E_j}.
\]
Bonferroni gives \(L_j\le I_j=1_{\{v_j=0\}}\le U_j\). Since
\(0\le I_j\le U_j\), telescoping bounds the full indicator above by
\(U=\prod_j U_j\) and below by
\[
 L=U-\sum_j(U_j-L_j)\prod_{i\ne j}U_i .
\]
Under independent residues the expected gap in band j is at most
\(\mu_j^{E_j}/E_j!\le(e\mu_j/E_j)^{E_j}<2^{-680}\alpha_j\).
The independent means of both product bounds are within
\(2^{-675}\alpha\) of \(\alpha\).

A term of order k in band j chooses k primes and one of d residues at
each prime. Its total number of expanded classes through order \(E_j\)
is bounded by
\[
 \sum_{k=0}^{E_j}\binom{2^b}{k}d^k
 \le (e\,2^b d/E_j)^{E_j}.
\]
Insert \(s=E_j/(d\,2^b)\le1\) in the binomial expansion, divide by
\(s^{E_j}\) and use \(1+ds\le e^{ds}\). Thus U uses at most
\(\Lambda=2^{67664096}\) classes, rounding each \(\log_2(ed/E_j)\)
up before summation. L uses at most \(17\Lambda\).
The Chinese remainder theorem turns each term after the fixed progression
into one residue class. Its actual count differs from its main term by at
most one, including when its modulus exceeds the input interval.

Write \(H=2^B/P\) without rounding. The actual number of compatible inputs
lies between \(H\alpha(1\pm2^{-675})\) up to an additive \(17\Lambda\),
so the relative error is below \(2^{-674}\). Summing the lower bounds
over disjoint ordinary transcripts and taking the complement gives actual
exceptional probability below \(2^{-673}\) per input. This avoids any
factor for the number of possible transcripts.

## Counting primes on one transcript

For the Proth and certified-step cases take \(D=2^{35500000}\) and
\(D=2^{63000000}\), respectively. A prize-size prime is greater than D.
Use a Selberg upper square on the target supported on squarefree indices
\(m\le D\) whose primes exceed Z and do not divide C. Its first weight
is one and all weights have magnitude at most one. The square is
nonnegative and equals one at any prize-size prime. Each allowed prime
excludes one residue. The independent mean of the square is \(1/G\) with
\(G=\sum_{m}1/\varphi(m)\) over those indices.
[Weight identities with \(\alpha(m)=1/m\)](proth_diffusion_fareythin.md#selberg-upper-bound-in-both-boxes)

Multiply the square by U. Its moduli are coprime to all the report moduli.
The independent main terms therefore multiply. The prime count is at most
\[
 H\alpha(1+2^{-675})/G+\Lambda D^2 .
\]
The logarithm base two of \(\Lambda D^2/H\) is at most −693,619 and
−841,161 respectively. This gives ample margin even after dividing by
\(\alpha\).

For a lower bound on G, start with the harmonic sum through D and remove
multiples of each excluded prime q. Each removal costs at most a fraction
\(1/q\) of the sum then present. Group the rest by squarefree radical m.
Each group's infinite harmonic weight equals \(1/\varphi(m)\). At most
\(\lfloor332192811/84\rfloor\) prime divisors of C exceed Z. Hence
\[
 \frac1G\le\frac{M_+(Z)(1-1/Z)^{-\lfloor332192811/84\rfloor}}{\log D}
 <\frac{M_+(Z)(1+2^{-60})}{\log D}.
\]
Dividing the prime count by the lower transcript count gives the cap
\(r=(1+2^{-500})(1+2^{-60})M_+(Z)/\log D\).

For each of the t possible tests, split on the selected input, freeze the
other inputs and apply the ordinary-transcript cap only to leaves selecting
that input. Summing weights gives at most r for that test. The exceptional
probabilities over \(2^{128}\) inputs sum to less than \(2^{-460}\).
The union bound along the provisional failure path gives
\(\Pr(\text{at least one success})\le tr+2^{-460}\), allowing dependence
between tests on the same input. This proves the table.

## Testing two visual spacings

I tested the [2,310 and 30,030 shifts](grid_scan_sanity.md#same-pixels-different-shifts)
on reduced Proth inputs. For each start s take
\[
 n_j=1+2^{26}\big(2^{23}+5+6(s+30030+j)\big),\quad 0\le j<L.
\]
All tested multipliers are odd and below \(2^{26}\). Each label is 17
modulo 24, so for a prime the base-three Euler test gives −1. Proth's
theorem proves the converse. FLINT agreed with the test on all 1,334,630
survivors of the screen through 719.

Split the labels into strips of 64 consecutive positions. Give each
surviving position one point for each surviving neighbor at offsets
\(\pm2310,\pm30030\) in j. The offsets use the same formula outside the
target strip. Compare a uniform pick among the highest scores to a uniform
pick among all survivors in the same strip. Average exactly over ties.
After the initial experiment I kept the score fixed and moved to an
interval disjoint even after including the neighbors.

| Start s | Targets L | Survivors | Primes | Highest score | Uniform pick |
|---:|---:|---:|---:|---:|---:|
| 0 | 1,048,576 | 266,794 | 91,778 | 34.46168% | 34.35708% |
| 2,097,152 | 4,194,304 | 1,067,836 | 355,787 | 33.32680% | 33.32376% |

At one pick per strip the differences were +17.14 and +1.99 expected hits.
Uniformly permuting the prime labels among survivors independently within
each strip gives reference standard deviations 44.68 and 88.97. For \(b\)
survivors, \(a\) tied positions and prime fraction \(f\) in the strip the variance
of the tied average is \(f(1-f)(b-a)/(a(b-1))\) for \(b>1\), and zero
for a single survivor. Neighbor sets can overlap. The comparison describes
these fixed samples and gives little evidence for increasing the estimated
prime yield.

## Checks

The replay uses 200-bit Arb intervals for the numerical inequalities.
A separate calculation reproduced the band cost, both rate limits and
the integer crossings. For an adaptive protocol with two guesses at each
of 3, 5, 7, 11 and 13, plus parity, the replay enumerates all 30,030 residues
and the first 131,072 inputs. It checks all 486 transcripts against their
exact residue counts, the interval discrepancy and 25 two-band inequalities.
The reduced experiments and bound checks took about nine CPU seconds on
one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_scan_shared.py
~~~
