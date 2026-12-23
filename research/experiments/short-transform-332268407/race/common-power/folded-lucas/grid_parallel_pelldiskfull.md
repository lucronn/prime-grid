# Selecting one prime from the full disk vector

If the [shared transform](grid_parallel_pelldiskseries.md) supplies the
exact mark vector for all 71,582,789 positions, attempt a proof on the
first marked trial survivor among 8,334,407. At 15% moment tolerance,
the conditional chance of selecting a prime is at least **50.3243%**.
The assumptions concern the fixed [disk progression](grid_parallel_pelldisk.md)
and remain unverified. Computing the vector at prize depth remains open.

## Three one-sided moment assumptions

Let X count primes among the survivors, \(\mu=E X\), and
\((X)_k=X(X-1)\cdots(X-k+1)\). Use the [earlier model](grid_parallel_pelldiskodds.md)
with mean at least \(a=8334407\cdot110/10^9=0.91678477\) and
\[
 E[(X)_2]\le(1+\epsilon)\mu^2,\qquad
 E[(X)_3]\ge(1-\epsilon)\mu^3,\qquad
 E[(X)_4]\le(1+\epsilon)\mu^4.
\]
For each survivor and prime \(p>71582789\), assume that the probability
of divisibility by \(p^2\) is at most \(1/(p(p-1))\). The
[large-square allowance](grid_parallel_pelldiskodds.md#large-squares-and-the-resulting-estimate)
scaled to these survivors is at most 0.008192877. Every prime has a mark.
Any composite mark among the survivors has such a square divisor.
Subtract the allowance once from a lower bound on \(\Pr(X>0)\).

For each nonnegative integer n, both adjacent-pair products below
are nonnegative, and the expression vanishes at zero. Thus
\[
 [n>0]\ge 1-\frac{(n-1)(n-2)(n-4)(n-5)}{40}
 =n-\binom n2+\frac9{10}\binom n3-\frac35\binom n4.
\]
Taking expectations gives
\[
 f(\mu)=\mu-\frac{1+\epsilon}{2}\mu^2+
 \frac{3(1-\epsilon)}{20}\mu^3-\frac{1+\epsilon}{40}\mu^4
 \le\Pr(X>0).
\]
On \([a,4/3]\), its minimum is at an endpoint because
\(f''(\mu)\le-1+0.9\mu-0.3\mu^2\le-0.325\).
For \(\mu\ge4/3\), Cauchy–Schwarz gives
\(\Pr(X>0)\ge\mu^2/E[X^2]\ge\mu/(1+(1+\epsilon)\mu)\),
an increasing function of the mean. The [replay](grid_parallel_pelldiskfull.py)
takes the minimum of all three endpoint bounds using exact fractions
and charges the square allowance. Percentages round down.

| Moment tolerance | Conditional selection bound |
|---:|---:|
| 10% | 53.0917% |
| 15% | 50.3243% |
| 15.5% | 50.0475% |
| 16% | 49.7708% |

## Time for one proof

The [proof plan](grid_parallel_pelldiskproof.md) has \(q=330095656\),
multiplier width at most \(b=2097182\) and witness order exponent
\(s=87860681\). Generating the witness takes at most \(q+b-s-1\)
updates. The [independent verifier](suffix.md) checks an untrusted
witness by requiring \(-1\bmod N\) after \(s-1\) squarings.
A handoff ends generation at the
witness. A repeated check also runs the generator through the suffix.

| Plan | Generator updates | Checker squarings | Total | ms per update at 365 days |
|---|---:|---:|---:|---:|
| Handoff | 244,332,156 | 87,860,680 | 332,192,836 | 94.9328 |
| Repeated check | 332,192,836 | 87,860,680 | 420,053,516 | 75.0761 |

These average time budgets spend the entire year on the listed operations.
Selection, setup and I/O reduce the time available. T4 throughput for
the six-transform plan remains unmeasured.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskfull.py
~~~
