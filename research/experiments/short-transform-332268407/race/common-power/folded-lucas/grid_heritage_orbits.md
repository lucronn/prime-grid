# Screening the grid by shared power residues

The deeper screen found **896,534 additional proven composites** among 4,534,498 multipliers previously clear through \(2^{32}\). It leaves **3,637,964** multipliers clear through \(2^{40}\). On this subset that saves 19.77% of the remaining expensive tests if we were to test every survivor. The primality of each survivor remains open.

[Replay](grid_heritage_orbits.py) · [Candidate construction](grid_heritage_density.md) · [Cost of a full test](grid_heritage_transform.md)

## Scope

Use \(N_t=1+(Wt^2)^D\) with \(W=273992304024574539740328983693440\), \(D=2^{21}\), \(M=2D\), and \(41974809\le t<50363417\). All labels have 100,000,001 to 100,331,881 digits. Select exactly those t admitting

\[
 t=ab,\qquad 1\le b\le a\le 131072.
\]

Every such b is at most 7,096. Enumerating the allowed multiples for each b in descending order gives a mask and the least allowed b for each t. The panel restriction makes the lookup cheap. Multipliers outside it could also give primes.

| Cutoff | All grid labels | Selected panel |
|---|---:|---:|
| Initial | 8,388,608 | 4,730,535 |
| Through \(2^{32}\) | 8,040,537 | 4,534,498 |
| Through \(2^{40}\) | [6,450,191 in the full-grid replay](grid_heritage_window.md) | 3,637,964 |

The observed fraction surviving the extension was 0.80228594. The complete-period model from the earlier screen gave 0.80209647, predicting 3,637,105 survivors after rounding. The observed fraction improves the yield of screening this panel by a factor of 1.2464 for any positive number of primes in the panel. This ratio concerns the number of labels left to test. A total runtime estimate also needs the cost of each primality test and a model for the prime density of the panel.

## When the same trial divisor eliminates a whole class

For a prime \(q\mid N_t\), the order of \(Wt^2\) modulo q is \(M\), so \(q=1+Mj\). The equation for t is

\[
 t^M=c=-W^{-D}\pmod q.
\]

If \(q\mid W\) then \(q\nmid N_t\). Otherwise the cyclic group of units gives a solution exactly when \(c^j=1\), or \((W/q)=(-1)^j\) in Legendre notation. The first active q exceeds the entire interval. All a and b are therefore units.

Put \(f(a)=a^M\bmod q\). Two factors with the same f are interchangeable at this q because their ratio is an M-th root of unity. For each b the lookup needs the complementary value \(c/f(b)\). Every match between an a and a b gives a proven divisor shared by the whole matched class, subject to the panel bounds. These classes change with q.

The implementation squares 22 times at each prime up to 131,072 and builds the composite entries by multiplication. One batch inversion gives all complementary values. It hashes those values with b descending in each bucket. As a increases, any b with \(ab\ge50363417\) can be removed permanently. The inner scan stops when \(ab<41974809\). An exact residue comparison and a check of \(b\le a\) precede every hit. Duplicate representations share one witness slot per t.

## Independent checks and cost

The comparison used the first two active primes in each interval \([2^k,2^{k+1})\) for \(32\le k<40\). For each q, a separate enumeration generated all \(2^{22}\) roots and retained the hits in the entire interval. Restriction to the panel matched the lookup exactly. Direct modular substitution verified every hit of the enumeration.

Among labels clear through \(2^{32}\), these 16 primes removed 30,459 distinct labels in the whole interval and 17,015 in the panel. For counting classes we used the least allowed b and grouped by the unordered pair of power residues at each q. Taking just the first t per matched class would have removed 4,589 distinct labels. The full expansion removed 12,426 more. At \(q=4483710977\), the largest class contained 53 labels. At the last q in the sample every surviving matched class was a singleton.

In the first full replay the two native loops on those 16 primes took 0.02534 CPU seconds for the lookup and 0.04931 for the full orbit. The lookup covered 55.9% of the distinct live hits, giving about 1.09 times as many hits per CPU second. These short timings exclude setup, root extraction, Python bookkeeping and independent checks. Both methods use the same [word arithmetic](grid_affine_word_residues.hpp).

Through \(2^{40}\) there were 19,588 eligible primes, 9,762 active, including 30 through \(2^{32}\). The lookup reproduced the full earlier exclusion mask on the panel through \(2^{32}\). Every one of the 1,092,571 excluded labels passed a separate Python integer check of \((Wt^2)^D\equiv-1\bmod q\) at its recorded divisor. On 16 randomly selected survivors, direct checks against all eligible primes found zero missed divisors. On another 16 excluded labels the first eligible divisor matched in each case. The full native lookup took 10.26 CPU seconds. Total CPU time including compilation, the 16-prime comparison and independent checks was 13.08 seconds. A second replay with the largest-factor histogram took 13.36 seconds and reproduced the same witness array.

For each t in the full interval the array stores the one-based index of its first active divisor in increasing order, or zero for survivors and labels outside the panel. The SHA-256 of its little-endian unsigned 16-bit entries was

~~~text
66c5a98c9a793dfc409680b5249caf50e6a7bcb941af193f5e916b1d9cbaa816
~~~

## How much arithmetic can these labels share?

The surviving multipliers still contain every one of the 12,251 primes through 131,072. Of these primes, 11,342 exceed 7,096 and 5,709 exceed 65,536. Scanning the multiples of each successive prime power gives a 195,023-bit least common multiple of all surviving t. For the direct common-multiple approach to the full powers, the least shared exponent would be

\[
 \operatorname{lcm}_t\big((Wt^2)^{D-2}\big)
 =W^{D-2}\operatorname{lcm}_t(t)^{2(D-2)}.
\]

This has roughly \(8.18\cdot10^{11}\) bits. The size applies to that particular common exponent.

| Upper bound on largest prime divisor of t | Survivors meeting the bound |
|---:|---:|
| 256 | 185,338 |
| 512 | 390,585 |
| 1,024 | 675,005 |
| 2,048 | 1,032,267 |
| 4,096 | 1,449,698 |
| 8,192 | 1,910,385 |
| 16,384 | 2,389,266 |
| 32,768 | 2,831,226 |
| 65,536 | 3,246,681 |
| 131,072 | 3,637,964 |

For example, any choice of 3,230,000 survivors includes at least 398,774 whose largest factor exceeds 32,768. Each prime above 32,768 divides at most 256 integers in the original interval, forcing at least 1,558 distinct primes above that bound in such a choice.

Run from this directory with Clang and the cached Python packages. Omitting the final flag runs just the baseline and the 16-prime comparison.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_orbits.py --full
~~~
