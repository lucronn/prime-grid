# What would a fast selector have to deliver?

The [extended 127 grid](grid_heritage_classhold.md#decimal-threshold) contains **10,141,564** unresolved candidates. Reserving five Proth tests and one repeat leaves **1.263 seconds per candidate** for selection on the projected T4 budget. A random partition would let us use a procedure that returns just one qualifying number from each occupied subset, even if it always prefers a composite. The missing step is finding those numbers cheaply.

A 12-subset scheme gives a **conditional** success lower bound of 51.10% under the model below. Lowering the assumed total prime exposure and mean by 5% gives 49.80%. Neither the selection speed nor the needed distribution assumptions have been demonstrated at prize size. The current direct cost estimate is 528,121 T4-years. [Checks and calculations](grid_heritage_buckets.py)

## What ran

- I screened the 1,499 even exponents from 1,100 through 4,096 using the full primorial through 4,194,304. Of 239 survivors, only \(j=1420,2764\) passed the exact base-three Proth test. A separate Python power confirmed both. The model predicts 4.14 primes with a standard deviation of 2.02. It assigns a 21.48% chance of two or fewer by the exact independent Bernoulli recurrence. This small sample has little power to distinguish a 5% density change.
- I took every fortieth survivor starting with the first, plus both primes. The eight exponents were 1,104, 1,420, 1,572, 2,112, 2,574, 2,764, 3,084 and 3,544. The quintic congruence \(X^n=X\bmod(g,n)\) and Proth agreed on all eight. Median times over three passes were 0.321 and 0.0179 CPU seconds respectively, about **18× slower** for polynomial powering. The congruence supplies a necessary condition for a prime. It computes a different predicate from the two root conditions below.
- I searched directly for both roots from n alone on \(n=1+127u^2\) with \(4\mid u,\ 3\nmid u,\ 4\le u\le64\), plus a deliberately chosen composite at \(u=1360\). The three qualifying numbers and witnesses were as follows. FLINT independently checked primality. Searching successive residues took 0.15 CPU seconds. The largest input has nine digits.

| n | Quintic root | Eighth root | Outcome |
|---:|---:|---:|---|
| 398,273 | 56,725 | 24,677 | Prime |
| 520,193 | 118,618 | 44,388 | Prime |
| 234,899,201 | 16,507,192 | 20,852,845 | \(10313\cdot22777\) |

- On all \(12^3\) assignments of these three numbers to 12 subsets, always returning a composite when possible, the two primes are both hidden in 12 assignments. With either prime alone and that composite, 12 of 144 assignments hide the prime. The replay also checks 150 smaller cases exhaustively and independently reproduces each occupancy count by inclusion-exclusion. These checks establish the sampling arithmetic. The deliberately chosen example cannot estimate prime abundance.

## How to sample when witnesses have unequal multiplicity

Call a number qualifying at level f if every prime divisor has form \(q=x^2+127f^2y^2\). Every prime in this family qualifies at all five levels considered here. At \(f=4\) this is equivalent to both
\[
 g(X)=X^5-X^4-2X^3+X^2+3X-1=0,\qquad Y^4+1=0 \pmod n .
\]
The [splitting calculation](grid_heritage_quintic.md#the-polynomial-and-the-local-test) gives five and four simple roots at every qualifying prime divisor. Thus a qualifying number with d distinct prime divisors has \(20^d\) ordered root pairs. Drawing a uniform root pair gives a qualifying product of two distinct primes 20 times the weight of a prime.

1. Assign each **candidate** independently and uniformly to one of B subsets. All witnesses for that candidate use the same assignment. The qualifying set must be fixed independently of these random choices.
2. Obtain one arbitrary qualifying candidate from each occupied subset and an empty response for every other subset. A complete stream of qualifying witnesses also suffices by keeping the first response per subset.
3. Draw r occupied subsets uniformly without replacement, taking all if fewer. Use fresh randomness after receiving the responses. Prove the returned candidates in those subsets. Repeat the successful proof independently.

Let H and F be the counts of primes and qualifying composites. When \(H>0\), fix one prime before assigning subsets. With \(F=z\), let \(a_{z,k}\) be the probability that the prime's subset contains no composite and that the z composites occupy k other subsets. With \(a_{0,0}=1\) and zero outside the valid range,
\[
 a_{z+1,k}=\frac{k a_{z,k}+(B-k)a_{z,k-1}}B.
\]
The two terms count collisions with one of the k occupied subsets and arrivals at a fresh subset other than the distinguished prime's own. Independently, inclusion-exclusion gives
\[
 B^z a_{z,k}={B-1\choose k}\sum_{i=0}^k(-1)^{k-i}{k\choose i}i^z.
\]

On this event at least one subset contains only primes. With m occupied subsets, at most k responses are composite. The chance of getting a prime is at least \(1-\binom{k}{r}/\binom{m}{r}\) if \(r\le m\), and one otherwise. Using \(m\ge k+1\) gives at least \(\min(1,r/(k+1))\). Therefore put
\[
 A(z)=\sum_k a_{z,k}\min(1,r/(k+1)),\qquad
 \rho=\max_{z\ge1}\frac{1-A(z)}{z}.
\]
The calculation is exact for one prime and a responder that prefers composites. The replay maximizes the loss in rational arithmetic until \(1/(z+1)\) is at most the current maximum, which bounds every remaining term. For \(B=12,r=5\), the maximum is \(1/12\) at \(z=1\).

Averaging the bound over the count model gives
\[
 \Pr(\text{at least one prime selected})\ge\Pr(H>0)-\rho\,\mathbb E F.
\]
This step allows arbitrary dependence between H and F. It requires that the procedure complete the prescribed search and proofs within budget. Missing a prime-only response can invalidate the bound. If the probability of missing any such response is at most \(\epsilon\), the union bound subtracts \(\epsilon\).

## Distribution assumptions

Take \(p_j=22 e^\gamma/(j+\log_2 127)\) independently on the survivors. The [schedule](grid_heritage_classhold.md) then gives \(\Pr(H>0)\ge0.63385\) and \(\lambda=\mathbb E H\le1.005\). The observed trial divisors cannot establish the frequency of qualifying composites among the remaining candidates.

For a squarefree qualifying composite n, remove its largest prime. The remaining t distinct primes q have \(a_q=\log q/\log n,\ L=\sum a_q,\ L+\max a_q\le1\). Assume the expected squarefree false count is at most \(c\lambda\) times the maximum over candidate sizes of the sum over permissible nonempty sets of
\[
 (1-L)^{-1}\prod_q 2/(q-1).
\]
This [cofactor model](proth_cm58depth.md#false-passes) assumes uniform unit residues and an inverse-log adjustment for the largest prime. The inequality \(L\le t/(t+1)\) gives \(1/(1-L)\le1+(t+1)L\). Summing the upper bound over ordered tuples allowing repeats with weight \(1/t!\) gives \(R=\exp(\nu)(1+(\nu+2)m)-1\) using the [uniform prime sums](grid_heritage_classmass.md).

For repeated factors, assume the expected incidence of \(q^2\mid n\) for permitted q above the cutoff is bounded in aggregate by \(T W\), where \(T=67,108,866\) is the original number of positions including the two boundary exponents and \(W=\sum 2/(q(q-1))\). Hence assume \(\mathbb E F\le c\lambda R+TW\). These assumptions need independent evidence for powers of two. The table uses \(c=1\).

| Level f | Subsets B | Proof attempts r | Worst z | Upper modeled mean F | Conditional lower estimate | Available seconds per candidate |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 16 | 4 | 6 | 1.4740 | 49.97% | 1.571 |
| 4 | 17 | 4 | 6 | 1.4740 | 50.13% | 1.571 |
| 4 | 12 | 5 | 1 | 1.4740 | 51.10% | 1.263 |
| 4 | 16 | 5 | 7 | 1.4740 | 52.42% | 1.263 |
| 8 | 5 | 3 | 1 | 0.5785 | 51.82% | 1.878 |
| 16 | 2 | 2 | 1 | 0.2588 | 50.45% | 2.186 |

Even drawing uniformly among all distinct qualifiers gives a one-prime loss coefficient of \(1/(4r-2)\), maximizing \((1-r/(z+1))/z\) at \(z=2r-1\). With nine attempts this particular guarantee reaches only 48.37% at level 2 and is vacuous at level 1. The actual success probability could be higher.

## Cost and sensitivity

For 12 subsets and five attempts, a 365-day year minus 1,000 seconds setup and six runs at 3,120,251 seconds each leaves 12,813,494 seconds, averaging 1,067,791 seconds per entire subset. The per-run cost rounds up \((466410530+5)\) times the [archived Mersenne rate](grid_census.md#costs-and-assumptions). A Proth implementation on this grid still needs a GPU benchmark. Selection must cover all transfers, retries and any empty-subset decisions.

The 51.10% estimate falls to 50% at \(c\approx1.09378\). At fixed c the margin absorbs 0.132 extra expected false returns or a 1.10% probability of missing a required prime response, each considered alone. Scaling the modeled total hazard and the mean by 0.95 gives the 49.80% sensitivity result. The search lacks a demonstrated end-to-end speedup.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_buckets.py
~~~
