# A complete trial screen through 1,099,511,627,776

I eliminated **1,590,346 additional composites** from the [159-bit radix grid](grid_heritage_density.md). The new screen leaves **6,450,191 unresolved numbers**. Both runs gave identical first-divisor indices. Every rejection passed direct substitution with Python integers. A second method independently covered 4,730,535 of the original multipliers.

| Trial cutoff | Excluded in this interval | Still eligible |
|---|---:|---:|
| Before screening | 0 | 8,388,608 |
| \(2^{32}\) | 348,071 | 8,040,537 |
| \(2^{40}\) | 1,590,346 | 6,450,191 |

For example, \(q=1040837509121=1+248155\cdot2^{22}\) is prime. At the original benchmark \(t=41974810\), \((Wt^2)^D\bmod q=1040837509120\), proving compositeness. The adjacent \(t=41974809\) passed all 19,588 possible trial primes. There the two checked dense updates took 0.275508 and 0.275298 CPU seconds. The 332,192,492-step base-three power would take **2.90 CPU years** if that rate held. [Updated timing replay](grid_heritage_transform.py)

[Saved survivor mask](grid_heritage_window.bits) · [Replay and cost bounds](grid_heritage_window.py) · [Native sieve](grid_heritage_window.cpp) · [Independent product lookup](grid_heritage_orbits.md) · [Pooled prime proof](grid_heritage_batch.md)

## Search cost

The additional screen retained 80.2209% of the preceding list. The complete-period product predicted 80.2096%, or about 905 fewer survivors. Since all the excluded numbers are composite, the number of primes in the list is preserved. Searching every survivor would need **19.78% fewer long tests**. If any primes are present, their fraction among survivors rose by 1.24656×.

The independent rough-integer model gives each surviving label the most favorable rate in the interval, using \(A=332192809\) as a lower bound on its base-two logarithm.
\[
 p=\frac{e^\gamma\log(2^{40})}{A\log2}\simeq 2.14462489\cdot10^{-7},\qquad
 \left\lceil\frac{-\log 2}{\log(1-p)}\right\rceil=3,232,021.
\]
The previous estimate was 4,029,466. The new one-year budget allows 9.76 seconds per test, about 29.4 ns per update. Assigning every step the archived 6.689922 ms Mersenne timing gives approximately **227,761 T4-years** before confirmation, compared with **165,479** for direct Mersenne tests. The new kernel has CPU measurements only. These model assumptions can fail for fixed integers. A successful result also needs a deterministic proof. [Timing assumptions](grid_heritage_transform.md) · [Direct Mersenne schedule](grid_census.md)

## A fixed-point test for whole orbits

Take
\[
 W=273992304024574539740328983693440,\quad D=2^{21},\quad
 N_t=1+(Wt^2)^D,\quad F=41974809\le t<U=50363417 .
\]
If a prime q divides a label, \(Wt^2\) has order \(2D\) modulo q. Only \(q=1+2Dj\) need testing. The [sign equation](grid_heritage_density.md#the-construction) leaves 9,762 active q through \(2^{40}\). For each compute one root r of \(t^{2D}=-W^{-D}\bmod q\) and an element s of order \(2D\). The driver verifies both by modular powers.

Use the 2,048 values \(x_i=rs^i\bmod q\) and the 1,024 values \(y_j=s^{2048j}\bmod q\). Their products cover the first D exponents once. Negation covers the remaining D because \(s^D=-1\bmod q\). Since \(q>2U\), the only possible hit from either sign is \(\min(v,q-v)\) where \(v=x_i y_j\bmod q\).

To skip exact remainders outside the interval, put \(R=2^{64}\), \(f_i=\lfloor Rx_i/q\rfloor\) and \(T=\lfloor RU/q\rfloor+q+1<R/2\). Compute only the low word \(a=f_i y_j\bmod R\). On the circle of circumference R it is within q of \(Rv/q\), since
\[
             f_i y_j=\frac{Rx_i y_j}{q}-\{Rx_i/q\}y_j .
\]
Both possible signs of a hit therefore satisfy \((a+T)\bmod R<2T\). A Montgomery product recovers v exactly for every retained pair, then an integer interval check confirms t. All unsigned wraparound in this test is modulo R.

The native loop checked 20,472,397,824 products up to sign. Only **13,239,829** needed exact remainders. It found 2,203,992 incidences at **1,938,417 distinct multipliers**. The native passes took 6.41 and 6.05 CPU seconds on one low-priority Apple M4 core. Root setup took 0.20 CPU seconds and direct verification of the first divisor at every rejection took 2.41 to 2.68 CPU seconds. These timings exclude compilation and other audits.

The [product lookup](grid_heritage_orbits.md) groups factors by equal powers instead. Masking out positions outside that panel reproduced the entire 16-bit first-divisor array from this independent method. An independent sieve on j and direct powers confirmed 16 randomly chosen survivors outside that panel and 17 boundary positions. The whole-grid witness digest, with unsigned little-endian 16-bit indices starting at one in the sorted active list and zero on survivors, was

~~~text
27a143f015aa36411fd6739d6d3016fd154d2a6f06b3e0dc44f049c70934a6f4
~~~

The saved mask uses one bit per t, low bit first within each byte. A one at index i means \(t=F+i\) survived. Its SHA-256 is

~~~text
28f585632667c56844b3fa59ea48f6276e8ac6be2456cf6c074199c07e52ed77
~~~

## Can regrouping the long powers put them under one year?

Even allowing arbitrary regrouping at each stage of the following exponent schedule, the writes alone exceed **10.25 device-years** for any 3,232,021 survivors. The bound applies to a specific class of computations. A direct readout, a different prime test or a scheme avoiding the dense writes would need its own accounting.

Each stage j raises a residue to an integer power \(a_j>0\) modulo \(m_j\), charging \(\log_2 a_j\) multiplications, each writing \(\log_2 m_j\) bits. Ordinary powering from one initial base satisfies the count by exponent doubling. For every selected t and every prime power \(q^b\mid N_t\), require
\[
 t^{2D-64}\ \mid\prod_{j:q^b\mid m_j} a_j .
\]
A sequence of powers with product \((Wt^2)^{D-2}\) satisfies this condition, even allowing removal of 60 binary factors. It covers the [shortened seed powers](grid_heritage_frobenius.md) and computing the full common exponent directly. The condition concerns explicitly supplied exponent multiples. It does not apply to arbitrary additions of exponents from independent starting values.

Assign t to its largest prime divisor \(\ell\). For the k selected t in each group let \(L_\ell\) be the lcm of their labels. For each \(q^b\mid L_\ell\) the eligible stages must contain at least \(2D-64\) factors of \(\ell\) in their exponents. Counting \(\log_2 q\) once per prime-power level in every modulus gives
\[
  \sum_j \log_2 m_j\log_2 a_j\ \ge\
       (2D-64)\sum_{\ell}\log_2\ell\log_2 L_\ell .
\]
This allows different labels to reuse a shared prime power, even if the moduli overlap.

For a given group put \(J=\lceil\log_2\lfloor(U-1)/\ell\rfloor\rceil,\ G=2DJ\). For distinct group members \(t=\ell u,\ t'=\ell v\) the label gcd divides \(u^{2D}-v^{2D}\), by eliminating the common coefficient. Thus its base-two logarithm is at most G. For each prime power \(z=q^b\), write \(m_z\) for its multiplicity among these k labels. Then
\[
 X=\sum_z m_z\log_2 q=\sum_{t}\log_2 N_t\ge kA,\qquad
 \sum_z m_z^2\log_2 q\le X+k(k-1)G .
\]
Cauchy–Schwarz and monotonicity of \(X^2/(X+k(k-1)G)\) give
\[
 \log_2 L_\ell\ge\frac{kA^2}{A+(k-1)G}.
\]
Let \(C_\ell\) be the total number of survivors in the group. Each selected label therefore costs at least
\[
 \left\lfloor\frac{(2D-64)\lfloor\log_2\ell\rfloor A^2}
 {A+(C_\ell-1)G}\right\rfloor
\]
bits. The replay strips small prime powers from the entire multiplier interval, counts each group exactly, then sorts these integer prices from cheapest to most expensive. A 365-day year at 320 GB/s has \(80,732,160,000,000,000,000\) bits of writes. [T4 bandwidth](https://www.nvidia.com/en-us/data-center/tesla-t4/)

| List | Number tested | Minimum bits written, rounded down | Device-years, rounded down |
|---|---:|---:|---:|
| Prior screen | 4,029,466 | 834,437,925,706,163,396,917 | 10.33 |
| New screen | 3,232,021 | 827,738,327,962,291,549,589 | 10.25 |
| All new survivors | 6,450,191 | 65,056,052,286,255,842,690,403 | 805.82 |

At most **1,878,397** survivors fit this write budget even with arithmetic, reads and proof checking free. Under the same independent rate p, this gives at most **33.16%**. The work bound for a fixed count is deterministic. The probability depends on the assumed model and on choosing candidates without further predictive information.

## Replay

The default invocation reads the saved mask and verifies the final price bounds. Adding the flag below recompiles the sieve, reconstructs the full mask and checks it against disk. The mask can be loaded with `from grid_heritage_window import survivors` and `survivors()` returns a Boolean array.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_window.py --rebuild
~~~
