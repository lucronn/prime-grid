# How much can one check of every signed rotation save?

A shared 88-bit word x gives one short check of a Mersenne candidate
against all \(2p\) signed shifts. On 138 small candidates, four words
eliminated 31 composites. Individual short powers followed by Lucas–Lehmer
took 18.15 ms versus 20.56 ms for Lucas–Lehmer alone. Reusing the full
power between exponents took 22.71 ms.

The [archived candidates](grid_census.md) already have trial screens
through at least 76 bits. In the sampling and transfer model below,
even free probe arithmetic with one dense write per candidate and word
gives **at most about 0.366%** modeled discovery chance in a T4-year
for 88-bit words. [Replay](grid_census_rotmask.py) ·
[Sharing the binary word scan](grid_census_sharedwidths.md)

## A count on binary words

Let \(p\ge5\) be prime, \(M=2^p-1,\ d=2p\), and take the signed
rotations \(H=\{\pm 2^i:0\le i<p\}\bmod M\).
Mark a word x if any \(x-h,\ h\in H\), fails to be a unit modulo M.
At every prime divisor q of M, two has order p, so \(q=1\bmod d\)
and the images of H exhaust the d roots of \(X^d-1\) modulo q.
Consequently one check of \(\gcd(x^d-1,M)>1\) gives the mark.
The signed rotation orbit H itself always marks. Any additional
marked orbit proves compositeness.

The total C of marked nonzero word orbits satisfies
\[
 dC=M-\prod_{q^a\parallel M}q^{a-1}(q-d),\qquad
 C\equiv\omega(M)\pmod d .
\]
Indeed zero is unmarked. Each other orbit has size d because p is
prime and complement changes the parity of the number of ones. Count
the unmarked words modulo each prime power, then expand the product
modulo \(d^2\). The surviving terms in the difference are
\(d\sum_{q\mid M}M/q\) over distinct primes, with \(M/q=1\bmod d\).
Since \(\omega(M)<p\), the residue is exact. An odd Mersenne number
of this form cannot be a proper power by the [elementary power argument](unit_rank.md#application).
Thus \(C\bmod d=1\) exactly at a prime. This uses one ring of shifts
and no restriction that x be a unit. An earlier [character calculation](grid_query_character.md#signed-rotation-variant)
counts a different set of orbits modulo four.

The [centered representative generator](principal_mersenne_triples.md#generating-just-the-required-inputs)
gave the following counts. Direct shift-by-shift checks agreed through
p = 17. All eight complete sums agreed with the local count and with
independent FLINT and Lucas–Lehmer primality decisions.

| p | Orbits | Marked | Residue |
|---:|---:|---:|---:|
| 5 | 3 | 1 | 1 |
| 7 | 9 | 1 | 1 |
| 11 | 93 | 90 | 2 |
| 13 | 315 | 1 | 1 |
| 17 | 3,855 | 1 | 1 |
| 19 | 13,797 | 1 | 1 |
| 23 | 182,361 | 178,482 | 2 |
| 29 | 9,256,395 | 2,852,617 | 3 |

## Sampling before a direct test

Take the 138 prime exponents from 127 through 999. For each randomly
chosen word test only the remaining candidates. The individual version
forms \(y=x^p\bmod M\) and tests \(y^2-1\). The shared version retains
the full \(x^p\), then multiplies by \(x^{p'-p}\) for the next exponent.
Both agreed with direct powering at all 4,416 word and candidate pairs.
The mandatory shifts in this short range are powers of two, skipped
on sight. The three prime exponents 127, 521 and 607 survived every run.

| Words | Rejected out of 135 composites | Individual powers + LL, ms | Shared power + LL, ms |
|---:|---:|---:|---:|
| 0 | 0 | 20.562 | 20.562 |
| 1 | 21 | 18.372 | 20.340 |
| 4 | 31 | 18.152 | 22.708 |
| 16 | 42 | 20.607 | 37.956 |
| 32 | 47 | 25.810 | 58.277 |

Medians of five shuffled single-thread runs include early exits and
the final tests on all survivors. The four-word result is exploratory,
chosen from the same small controls used for timing. These inputs lack
the prior screening required by the archive.

## What remains visible at prize size

Assume the recorded trial depth b for p is complete. A uniform word
of w bits, zeros included, has at most \(2^{\max(0,w-b)}\) representatives
per residue modulo any prime divisor q because \(q>2^b\).
The candidate has at most \(\lfloor(p-1)/b\rfloor\) distinct prime
divisors for prime p and the recorded \(1<b<p\). A union bound gives
the following cap on a nontrivial mark on a composite.
\[
 \delta_p=2p\lfloor(p-1)/b\rfloor\,2^{-\min(w,b)} .
\]
For the paused exponent 332,268,407 at depth 82 it is below
\(5.569\cdot10^{-10}\) for 88-bit words. The same cap applies to
any one-sided rejection flag that requires membership in at most
\(2p\) specified residue classes per q.

Use the census model of independent prime indicators with hazards
\(h_p=-\log(1-u_p)\). Model the potential composite probe responses
separately, independently of those indicators. An actual prime always
returns a negative rejection flag. Scheduling uses the flags, direct
decisions and independent randomness. Only a successful direct check
counts as discovery. One can either charge a preassigned list of
candidate–word pairs with uniform marginal words, including repetitions,
zeros and powers of two, or choose adaptively if each next attempted
pair has conditional composite mark probability at most \(\delta_p\)
given the all-composite history. The first case permits sharing words
freely across candidates. The second needs the conditional cap even
after choosing the candidate. A predictor using the power residues or
deliberately concentrating on special words requires a different model.

Run the policy on the potential all-composite responses, and let A
contain the candidates marked or directly tested there. Until a first
change of answer the actual history follows this same path. Success
therefore requires a prime in A. Since A is independent of the prime
indicators, conditional success is bounded by
\(1-\exp(-\sum_{p\in A}h_p)\). If \(t_p\) is the number of charged
pairs, in expectation on that path, the probability of any mark on p
is at most \(\min(1,t_p\delta_p)\) by summing event probabilities.

Allow 14 direct tests from the [T4 timing](grid_census.md#one-year-of-direct-tests)
plus a separate full year's bandwidth at 320 GB/s. Even 15 of the
shortest direct tests would exceed the time budget. Give the probe
arithmetic away and charge only one p-bit transfer per candidate–word
pair. Write \(H_{14}\) for the sum of the 14 largest hazards. Jensen's
inequality bounds success by
\[
 1-\exp\left(-H_{14}-\sum_p h_p z_p\right),\qquad
 0\le z_p\le1,\qquad
 \sum_p z_p\,p/\delta_p\le8\cdot320\cdot10^9\cdot31536000 .
\]
Take \(z_p=\min(1,t_p\delta_p)\), then relax it to arbitrary fractions
and spend the budget in decreasing order of \(h_p\delta_p/p\).
Crediting both a probe and a direct test for the same label only
increases the bound. The table gives rounded numerical estimates over
the 2,329,806 archived candidates. The final column keeps the 14
extra direct checks fixed and increases the probe transfer budget.

| Word bits | One-year probability ceiling | Minimum annual transfer budgets for 50% |
|---:|---:|---:|
| 68 | 54.17% | 0.741 |
| 69 | 37.36% | 1.482 |
| 70 | 20.85% | 2.964 |
| 72 | 5.684% | 11.857 |
| 76 | 0.370% | 189.706 |
| 88 | 0.366% | 189.719 |

At 68 bits the bound allows the entire archive because it treats
every small residue as equally available for a strike. Actual hit
rates can be much smaller. A fused implementation without a p-bit
transfer for each probe also lies outside this calculation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_rotmask.py
~~~
