# Measured divisor classes on the 127 grid through 22 bits

The new trial interval \(2^{20}<q\le2^{22}\) eliminated **999,485** of the [previous 11,141,047 inputs](grid_heritage_rebase.md). Direct GMP powers checked every new exclusion. The original grid has 10,141,562 unresolved candidates. Including two earlier eligible exponents brings the total to **10,141,564**. The modeled cost of covering the old 50% interval fell 8.96% to 533,108 T4-years. Refitting the density gives 528,121 T4-years, still 3.19 times the [Mersenne projection](grid_census.md#costs-and-assumptions). [Single-threaded replay](grid_heritage_classhold.py)

The [quintic plus eighth-root requirement](grid_heritage_quintic.md#the-polynomial-and-the-local-test) rejects 953,482 of these composites from the observed divisors alone. The other 46,003 could fail on larger divisors. These are classifications of the trial exclusions, so the totals overlap. Computing this requirement directly on the remaining candidates still needs a fast algorithm.

## Decimal threshold

The [EFF rules](https://www.eff.org/awards/coop/rules) require at least 100 million digits. For \(N_j=1+127\cdot 2^j\), the even exponents 332,192,798 through 332,192,804 give 99,999,999, 100,000,000, 100,000,000 and 100,000,001 digits respectively. Odd exponents give multiples of three. I checked the two additional exponents **332,192,800 and 332,192,802** against every trial prime through 4,194,304, then independently against the full primorial. Both survived.

The extended mask from `with_boundary(screened())` has 67,108,866 positions starting at 332,192,800 with stride two. Its low-bit-first SHA-256 is 635f3cd6a26f983b2c1048a292d39bafca42c5e0c158531ba050d2e713335d19. The model below reaches 50% at 6,621,124 tests through 419,812,714. Its 2,489,538,105,455,944 updates project to 528,120.774 T4-years. The full pool has total modeled hazard 1.00474212471 and modeled discovery probability 63.3861%. The tables below use the original fixed grid so that each comparison covers exactly the same exponents.

## Which primes can occur?

Use \(N_j=1+127\cdot 2^j\), with even \(332192804\le j\le466410530\). Every trial prime divisor q in this band splits in \(\mathbf Q(\sqrt{-127})\), since \((2^{-j/2})^2=-127\bmod q\). For each split prime and each \(f=1,2,4,8,16\), call q permitted at f when
\[
                       q=x^2+127 f^2 z^2 .
\]
The control fraction \(1/(5f)\) uses the principal class among the \(5f\) ring classes at conductor \(2f\). Indeed 2 splits in this field of class number 5 and the order has the same units, so the ring class number formula gives \(5(2f)(1-1/2)=5f\).

For a uniform nonzero parameter u modulo q, exactly two choices give \(1+127u^2=0\bmod q\) at a split prime. For the actual powers of two, let \(d_q\) be the order of four modulo q. A hit occurs precisely when \((-127)^{d_q}=1\bmod q\), since the nonzero residues form a cyclic group. Call these primes occupied. Every occupied prime strikes one class of \(j/2\) modulo \(d_q\). Its natural weight is \(1/d_q\). The sum of these weights over occupied primes is 0.0945197958. The sum of \(2/(q-1)\) over all split primes in the same interval is 0.0953216807.

| f | Reference | Share of uniform weights | Share of occupied primes | Share of exponent weights | Share of new exclusions by first divisor | Share with all observed divisors permitted |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 20% | 19.9529% | 20.0033% | 19.8428% | 19.7580% | 19.0290% |
| 2 | 10% | 9.9681% | 8.1511% | 9.9027% | 9.8017% | 9.3984% |
| 4 | 5% | 4.9035% | 2.1285% | 4.8811% | 4.8075% | 4.6027% |
| 8 | 2.5% | 2.4405% | 1.0622% | 2.3984% | 2.4131% | 2.3048% |
| 16 | 1.25% | 1.1869% | 0.5256% | 1.1271% | 1.0662% | 1.0226% |

At \(f=4\) the permitted shares by first divisor in the two separate bands were 4.8153% and 4.7990%. At \(f=16\) these shares were 0.9509% and 1.1922%. A trial prime can strike thousands of candidates in a single class, so individual exclusions are dependent observations. These frequencies describe this finite band. The survival rate after all larger divisors still requires a model.

## A restriction specific to powers of two

For \(q=x^2+127y^2\) with \(4\mid y\), q is 1 modulo 8. The prime 2 is then a square modulo q, so 4 is a fourth power. Every hit requires
\[
                  1=(-127)^{(q-1)/4}=(127/x)\bmod q ,
\]
where the rightmost symbol is Jacobi and x is positive. Indeed \(x/y\) squares to \(-127\bmod q\), giving the character \((x/q)(y/q)\). Quadratic reciprocity gives \((x/q)=(127/x)\). The odd part of y has positive character because \(q=x^2\bmod y\), and the power of two contributes positive character as well. This excludes 2,678 of 5,264 permitted primes at \(f=4\). A further 1,043 fail the full order condition, leaving 1,543 occupied. On this class \(d_q\le(q-1)/4\), so every occupied prime strikes at least twice as often as the uniform-parameter weight predicts.

For \(y=2\bmod4\) instead, \(q=5\bmod8\), the power of two contributes a negative character and the first hit obeys
\[
                       (-1)^{j/2}=-(127/x).
\]
All its hits have the same parity of \(j/2\) since the order of four is then even. The replay verifies both congruences.

| f | Split primes in class | Occupied | Full grid incidences | Distinct first divisors | Labels by first divisor | Labels with all observed divisors permitted |
|---:|---:|---:|---:|---:|---:|---:|
| All | 107,012 | 72,493 | 6,343,094 | 64,979 | 999,485 | 999,485 |
| 1 | 21,343 | 14,501 | 1,258,667 | 12,989 | 197,478 | 190,192 |
| 2 | 10,654 | 5,909 | 628,176 | 5,056 | 97,966 | 93,936 |
| 4 | 5,264 | 1,543 | 309,614 | 1,340 | 48,050 | 46,003 |
| 8 | 2,613 | 770 | 152,148 | 678 | 24,119 | 23,036 |
| 16 | 1,277 | 381 | 71,499 | 326 | 10,657 | 10,221 |

Full grid incidences count all divisors on all 67,108,864 even positions, including those removed in earlier screens. The last two columns restrict to previously surviving labels that gained a known divisor in the new interval. The first divisor is the smallest in that interval. The last column checks every observed divisor in both bands for each such label.

## Cost and reproducibility

| Cutoff | Unresolved | Tests through 420,552,290 | Updates through 420,552,290 | Projected T4-years |
|---|---:|---:|---:|---:|
| \(2^{20}\) | 11,141,047 | 7,334,068 | 2,760,328,580,689,024 | 585,565 |
| \(2^{21}\) | 10,619,413 | 6,991,024 | 2,631,206,158,687,722 | 558,174 |
| \(2^{22}\) | 10,141,562 | 6,677,069 | 2,513,045,429,555,291 | 533,108 |

All three rows preserve the possible hits of the [same fixed interval](grid_heritage_binary.md#trial-screen-and-price-of-direct-testing). For the updated heuristic take independent probabilities \(22e^\gamma/(j+\log_2 127)\) on the final survivors. The pool gives 63.3861% modeled chance of at least one prime. The first 50% crossing occurs after 6,621,124 tests through exponent 419,812,750. Its 2,489,538,280,695,834 updates project to 528,120.811 T4-years at the [borrowed 6.689922 ms per update](grid_census.md#costs-and-assumptions). The large-candidate density, independence and actual GPU rate remain unverified.

FLINT checked 213,922 trial primes and counted them again over all odd positions in the new interval. Integer square enumeration identified the classes. A separate quintic splitting test and Cornacchia calculation agreed for every split prime. The progression offsets from the original sieve are checked by direct powers with the exact order of four computed independently from the factorization of \((q-1)/2\). The extension took 8.73 CPU seconds on one run including these checks, excluding the preceding screen and schedule model.

The replay exposes the final Boolean mask through `screened()`. Index i uses \(j=332192804+2i\). Pack survivors as one bits, low bit first. The SHA-256 is f3e60cd371abb829e4fe61af46140ac0548389bf9504f14842cdcfbd031566cd. Exponent 466,410,530 survives. Summing \(j+6\) over all survivors gives 4,049,480,272,402,012.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_classhold.py --verify
~~~
