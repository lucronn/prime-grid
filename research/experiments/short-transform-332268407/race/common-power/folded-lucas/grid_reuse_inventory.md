# What completed calculations could still yield a prize-sized prime?

The saved Mersenne reports include **1,259 unverified parents**, all with
a visible residue incompatible with a prime. A deliberately favorable
estimate that discards those negative results gives **0.05472%** for any
prime among these parents. The estimate uses their prior trial factoring
and P−1 screening. The two saved generalized Fermat tables cover **41
base ratios**. Even expanding them to every higher index and allowing
remainders after dividing out listed factors gives a total below
**0.00405%** in the stated rough-number model.
[Offline replay](grid_reuse_inventory.py)

## Mersenne endings

The replay reconstructs the [December 18 reports](../../cofactor/reuse/refresh-20261218/proof.md),
checks the source digests, and groups equal exponents across reports.
Every exponent p is prime and greater than three. At a prime
\(M=2^p-1\), \(M\equiv7\bmod12\), so 3 is a nonsquare. A type 1
base-three PRP result must end in 1, a type 4 result
\(3^{(M+1)/2}\bmod M\) in the low word of \(M-3\), and a Lucas–Lehmer
result in 0. The checker compares every visible hexadecimal digit, allowing
either value of each masked bit. It skips rows labeled Bad and type 0.
Every parent lacking a listed divisor has at least one remaining row. All
remaining whole-parent words on those parents contradict the required
prime endings. This conclusion assumes the computations are accurate.
[Residue types and cofactor interpretation](../../cofactor/reuse/transfer/quarter.md)

| Parent status | Distinct exponents |
|---|---:|
| Listed divisor, including cofactor-test records | 56 |
| Verified whole-parent test without a listed divisor | 2,220 |
| Unverified whole-parent PRP only | 492 |
| Unverified Lucas–Lehmer only | 767 |
| Total | 3,535 |

All 1,259 unverified exponents have partially masked words. For 27,
every available report carries a nonzero error code. This alone offers
little evidence of a wrong result. Another 42 parents whose reports
carry such codes have verified results. The six cofactor-test records
overlap one previously tested parent and add five parents with known
divisors. The status above concerns the original Mersenne numbers.
[Earlier cofactor investigation](../../cofactor/reuse/refresh-20261217/proof.md)

For sensitivity, drop all the unverified negative results and use the
[ranking model](../../broad-screen/rank.py) on each corresponding trial
depth and P−1 bound. It assigns rate
\(r=(b-1)/(\gamma p s)\), where b is the trial depth in bits, s is the
estimated P−1 survival, and \(\gamma\) is Euler’s constant. Ignore ECM.
Use \(1-\prod(1-r)\) for the illustrative chance under independence.
Rerunning a full Lucas–Lehmer test would cost \(p-2\) iterations,
charged at the separate [T4 PRP rate](../../broad-screen/cuda/report.json)
of 6.689922 ms per step, before independent verification. This timing
transfer is a proxy.

| Exponents | Sum of modeled rates | Independent chance | T4-years |
|---|---:|---:|---:|
| 27 with error codes on all rows | 0.000011690 | 0.001169% | 1.90 |
| All 1,259 unverified | 0.000547304 | 0.054715% | 88.92 |

These scenarios model the pre-result odds. Estimating the chance of a
false negative after a report requires an error model.

## All levels in the two generalized Fermat tables

Write \(L=2^m\). The [earlier audit](../../gfn-archive/audit.py)
normalizes \(a^L+b^L\) by dividing by two for odd a and b. For
\((8,1)\) take \(4^L-2^L+1\), since the removed factor \(2^L+1\)
belongs to the ordinary Fermat sequence. The 41 families exclude square
ratios duplicating other levels. Each first prize-sized level \(m_0\) is
27 or 28. The new check reads every numeric factor row with
\(m\ge m_0\). It counts 13,525 entries at 12,763 distinct triples
\((a,b,m)\). The largest listed \(q=k2^n+1\) has 20,267,503 bits. Even
this factor falls below the prize size. Across all rows
\(\log_2 q<m+57\) and the product D of the listed entries for any one
triple satisfies \(\log_2 D<10(m+1)\). Take \(D=1\) at empty positions.
[Original table](http://www.prothsearch.com/OriginalGFNs.html) ·
[Additional factors](http://www.prothsearch.com/GFNfacs.html)

Through \(m=70\) the replay independently proved primality for all 1,096
distinct listed factors and checked their products modulo each normalized
parent, confirming 1,272 incidences. At the first three levels
\(j=m-m_0\), the numbers of parents with factors are 31, 28 and 23 out
of 41 each. The proof below needs only the recorded widths above this
range, so it avoids expanding the higher powers. The tables supply
divisor records. A remaining cofactor still needs a primality test.

Let H denote the normalized parent. For any \(E\mid D\) with \(E\mid H\),
the quotient \(H/E\) contains \(R=H/\gcd(H,D)\) as a divisor. Every
leading base is at least 6 at \(m_0=27\), or at least 3 at \(m_0=28\),
using 4 as the leading base in the special case. Hence
\(H\ge6^{2^{27+j}}/2\). Since \(6^2>2^5\) and
\(10(m+1)\le290\cdot2^j\),
\[
 \log_2 R> (5\cdot2^{26}-1-290)2^j=335544029\cdot2^j.
\]
Thus **only R** can be prime among all the quotients. The argument
covers any subset of listed factors, even if a recorded factor was in
error or overlaps another record.

For a sensitivity calculation, assign every such R the rate of a
random integer of that size screened through \(2^{m+64}\), even at
levels with no work recorded. The rough-number approximation gives
\(e^\gamma(m+64)/\log_2 R\). This is a modeling assumption about sparse
deterministic sequences. Summing the assigned probabilities needs no
independence. Over all 41 ratios and all \(j\ge0\) the sum is below
\[
 \frac{41e^\gamma}{335544029}\sum_{j=0}^\infty
 \frac{28+64+j}{2^j}
 =\frac{41e^\gamma\cdot186}{335544029}<0.0000405.
\]
Under this model replacing 64 with an additional bit allowance would
need at least 1,148,718 bits just for this upper estimate to reach
50%. This calculation concerns these 41 base ratios, their listed
divisors and the stated rate model.

A single low-priority offline replay used 1.25 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B grid_reuse_inventory.py
~~~
