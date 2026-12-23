# A fixed M521 seed and a 24-bit sieve

A signed short-power condition rejected **350,439** candidates from the [M521 grid](grid_reuse_construct.md) after its original screen. Completing ordinary trial division through \(2^{24}\) rejected **10,849,476** in total, including those 350,439. This leaves **15,249,360 unresolved**. No full-length primality powers were needed for these exclusions. [Replay](grid_m521_fixed.py)

## An 87-bit check on a prize-size label

Write \(P=2^{521}-1,\ e=318803,\ k=128180j,\ N=1+k^2P^{2e}\). At \(j=69,430,978\), the earlier screen through 16,381 passed. Here \(k=8,899,662,760,040\), and
\[
   \gcd(P^{637606}+1,k^2-1)=6,071,113.
\]
This divides N because \(N-(P^{2e}+1)=(k^2-1)P^{2e}\). The replay used modular powering at the 87-bit modulus \(k^2-1\). The corresponding prime divides every label with \(k=\pm1\bmod 6,071,113\).

More generally choose \(|r|<e\), a sign \(s\in\{1,-1\}\), and put
\[
 A_{r,s}=\begin{cases}
 1+s k^2 P^{2r},& r\ge0,\\
 P^{-2r}+s k^2,&r<0.
 \end{cases}
\]
Then
\[
 \gcd(N,A_{r,s})=\gcd(P^{2(e-r)}-s,A_{r,s}).
\]
Indeed subtract \(sP^{2(e-r)}A_{r,s}\) from N for nonnegative r, or \(sP^{2e}A_{r,s}\) for negative r. In both cases the result is \(1-sP^{2(e-r)}\). The auxiliary integer has \(0<|A_{r,s}|<N\) since \(1<k<P\). Thus any prime label must give gcd one. Even at \(|r|=64\), the auxiliary modulus needs at most \(88+1042\cdot64=66,776\) bits. This bound uses the grid's integer \(k<2^{44}\).

## Shared calculation over the grid

For each possible new trial prime q, look for \(P^{2e}=sP^{2r}\bmod q\). When such an r exists, the strike classes are \(kP^r=\pm\sqrt{-1}\bmod q\) for positive s, and \(kP^r=\pm1\bmod q\) for negative s. Negative r uses modular inverses. Selecting the first match by increasing \(|r|\) gave 514 positive and 287 negative signs. With positive signs alone there were 540 matches, including 26 with an earlier negative match.

| Maximum \(\lvert r\rvert\) | New trial primes selected | Survivors |
|---:|---:|---:|
| Original cutoff | 0 | 26,098,836 |
| 0 | 8 | 26,095,049 |
| 1 | 30 | 26,080,923 |
| 2 | 55 | 26,060,274 |
| 4 | 76 | 26,052,122 |
| 8 | 110 | 26,035,369 |
| 16 | 192 | 26,002,999 |
| 32 | 434 | 25,896,995 |
| 64 | 801 | 25,748,397 |
| All eligible primes through \(2^{24}\) | 537,822 | 15,249,360 |

Only \(q=1\bmod4\) can divide a label, since \(kP^e\) would be a square root of minus one modulo q, and N is odd. When \(q\mid128180\), every label is one modulo q. For all other eligible q, the two roots determine exactly two residue classes of j because the slope is invertible. The full sieve applies these classes to the entire interval \(68,622,976\le j<137,245,952\). The signed recurrence recovers a subset of the same exclusions. Finding the relevant q here still required scanning the trial primes.

## Sanity checks and estimate

* At the actual P with smaller exponents \(e=2,3,5\), the short gcd agreed with a full gcd in 204 comparisons, including 29 nontrivial results.
* The old mask reproduced the published count and digest. The full sieve checked both strike classes by direct substitution at the original exponent for every eligible prime. A separate vector calculation tested 65 evenly spaced j values directly against all eligible primes without inverses or square roots. All agreed, with 15 survivors.
* Two low-priority runs produced the same final mask. The second included the direct-substitution checks and used 5.596 CPU seconds. For one byte per j in ascending order, one meaning survivor, the final SHA-256 is `7fc015fb5abd1ecc52a315c35c907748dd6a0f18a950dcf2d5cfbbdc107fac1e`.

Under the original grid's independent rough-number model, a cutoff B gives a per-survivor prime probability of
\[
 u_B=\frac{1}{332192812\log2}\prod_{p\le B}\frac p{p-1}.
\]
Moving from 16,381 to \(2^{24}\) raises the model rate from \(7.51316\cdot10^{-8}\) to \(1.28679\cdot10^{-7}\). The modeled trial count for a 50% chance falls from 9,225,778 to **5,386,642**. Charging the [scalar schedule](grid_reuse_recognize.md) of 335,380,940 products at the Mersenne reference rate of 6.689922 ms each gives about **383,240 T4-years** versus 656,381. These projections use unverified prime-density and hardware assumptions. The sieve removes 41.57% of the prior survivors while retaining every prime. It leaves the full verification cost per survivor in place.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_m521_fixed.py
~~~
