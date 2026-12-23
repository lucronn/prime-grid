# A base-three certificate for the dense Proth row

At the [first survivor after archive reuse](grid_parallel_pelldiskmiddensereuse.md),
\(j=24\), an untrusted residue suffices to verify primality using
**83,058,396 squarings** if it passes. Each of two full-size steps
agreed across two implementations, taking about 0.8 CPU seconds
per step in each. A reduced 1,048,693-bit trial of the
[scaled verification loop](grid_parallel_pelldiskmiddenseproof.py)
took **1.223 ms per square** against 3.299 ms with the FLINT loop
in the [existing verifier](suffix.py). This 2.70× CPU ratio measures
the inner loop at reduced size.

## Why the certificate proves primality

Write \(C=2^q,\ k=1+30j,\ N=1+kC\), with \(q=332192812\) and
\(0\le j<2^{27}\). Then \(k<2^{32}\) is odd and \(N=17\bmod120\).
For prime N, quadratic reciprocity gives \((3/N)=-1\), so
\[
                  3^{(N-1)/2}=-1\bmod N .
\]
Conversely, this forces order divisible by C at each prime divisor,
which proves primality since \(C>\sqrt N\).

For a shorter independent check use the
[odd-multiplier descent](suffix.md#divisor-exclusion). Take
\(b=\mathrm{bitlength}(k)\). With \(h=4s-q\), require an integer
\(L\ge1\) satisfying
\[
    6+(2L+1)b\le h\le s,\qquad L(h-1-2b)\ge q-3s+b+2.
\]
Under these sufficient conditions a proper divisor greater than one
congruent to one modulo \(2^s\) would require \(kC\) to be a cube.
Its two-adic valuation q is one modulo three, excluding that case.

Accept a canonical residue \(0\le w<N\) only if
\[
                         w^{2^{s-1}}=-1\bmod N .
\]
The order at every prime divisor is then exactly \(2^s\), forcing
each divisor into the excluded class. The verifier recomputes s
from q and j. To generate w, use the ordinary binary expansion of k
to compute \(3^k\), then square \(q-s\) times. Save the canonical
residue and continue for \(s-1\) squares to check the full Proth test.
Only a passing result supplies a certificate.

| Label | k | b | s | L | h | Minimum h | \(L(h-1-2b)\) | Required |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| First before reuse | 301 | 9 | 83,057,873 | 2,148 | 38,680 | 38,679 | 83,043,828 | 83,019,204 |
| First after reuse | 721 | 10 | 83,058,397 | 2,038 | 40,776 | 40,776 | 83,058,690 | 83,017,633 |
| Last index | 4,026,531,811 | 32 | 83,066,437 | 1,139 | 72,936 | 72,934 | 83,000,069 | 82,993,535 |

| Label | Through w | Through full test | Independent check | Combined squares |
|---|---:|---:|---:|---:|
| First before reuse | 249,134,947 | 332,192,819 | 83,057,872 | 415,250,691 |
| First after reuse | 249,134,424 | 332,192,820 | 83,058,396 | 415,251,216 |
| Last index | 249,126,406 | 332,192,842 | 83,066,436 | 415,259,278 |

The last row bounds the combined count since the minimum sufficient
s is nondecreasing with b. The prefix also needs one tripling per set
bit of k after the first, four at \(k=301\) and at most 31 for the row.
For the largest combined count a 365-day budget would allow an average
75.943 ms per square before selection, setup, tripling and I/O.

## Two different signed reductions

The producer keeps an ordinary signed representative \(v\) with
\(|v|<N\). Write
\[
 v^2=HC+r,\qquad H=kt+u,\qquad 0\le r<C,\quad 0\le u<k.
\]
Then
\[
                  v'=r+uC-t=v^2-tN .
\]
As \(|v|\le kC\), \(t\le kC\) and \(r+uC<kC\), so \(|v'|<N\).
The first split uses a power of two. The second divides by a single
32-bit multiplier. A prefix tripling takes the signed remainder.

The independent verifier uses the [scaled representation](grid_parallel_pelldiskproof.md#short-multiplier-and-signed-update)
\(v=Cx\bmod N,\ |v|<N\). For the initial witness write \(w=ka+d\),
\(0\le d<k\), giving \(v=dC-a\). This has the required magnitude
because \(0\le a\le C\). Again write \(v^2=HC+r\), then compute
\[
 Y=H-kr,\qquad D=\lfloor\lfloor Y/C\rfloor/k\rfloor,\qquad
 v'=Y-(Dk)C-D .
\]
Since \(CY=v^2-rN\), this represents \(Cx^2\bmod N\).
Now \(-kC<Y\le k^2C\), so the numerator \(\lfloor Y/C\rfloor\)
has at most 64 magnitude bits and \(-1\le D\le k\). Subtracting
\(DkC\) leaves a remainder in \([0,kC)\), hence \(-k\le v'\le kC\).
The endpoint is \(-C\bmod N\). Neither loop needs a full-width
division by N for each square.

## Two full-size Proth steps

For \(j=24,\ k=721\), the exact integer \(3^{721\cdot 2^{18}}\)
has 299,567,144 bits and fits below N. Start the producer there and
convert the same input to scaled form. After each of the next two
squarings the replay checks the magnitude bounds and
\(v_{\rm ordinary}+721v_{\rm scaled}=0\bmod N\). This checks the
entire result because \(721C=-1\bmod N\). The columns below give
CPU seconds per operation and the low 64 bits of the canonical result.

| Step after \(3^{721}\) | Producer input bits | Producer | Scaled | Low 64 bits |
|---:|---:|---:|---:|---|
| 19 | 299,567,144 | 0.809764 | 0.822145 | 7cc20a43a9223baf |
| 20 | 332,192,821 | 0.803261 | 0.791027 | d44ca5b6c858542b |

Holding the second row's rates fixed gives 10.54 CPU-years for
332,192,820 producer and 83,058,396 verification steps on one label.
This extrapolation excludes selection, triplings, checks and I/O.
Only the two steps above were timed at full size. The
[GPU traffic estimates](grid_parallel_pelldiskmiddensetime.md)
still require an actual GPU measurement. To include these two steps,
append the option --full-size to the replay command below.

## Reduced checks and timings

For \(q=328,400,484\), the replay uses the first 64 and last 64
labels at each exponent. Direct GMP powers agreed on all 384
witnesses and final residues. FLINT primality, the original suffix
verifier and the scaled verifier agreed on all decisions, including
eight primes. Negating the witness modulo N preserved each decision
and one always failed. Another 414 signed states checked conversion,
both update identities and the range bounds at edge and random inputs.

Each entry gives median CPU microseconds per square over four trials
rotating the method order. Every method starts from the same dense
residue, with conversion, setup and result checking outside the timer.
The GMP column times one power with exponent \(2^{\mathrm{steps}}\),
including its internal setup. FLINT times explicit squares followed
by remainders. Each reduced q matches the target modulo 64.

| Bits of N | j | Steps | FLINT | GMP power | Signed producer | Scaled verifier | FLINT / scaled |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8,245 | 10 | 128 | 8.27 | 7.14 | 2.89 | 2.70 | 3.06× |
| 32,821 | 10 | 64 | 74.47 | 53.26 | 19.91 | 18.40 | 4.05× |
| 131,125 | 10 | 32 | 366.86 | 419.36 | 132.95 | 127.77 | 2.87× |
| 524,341 | 10 | 16 | 1,528.34 | 2,231.72 | 626.81 | 619.06 | 2.47× |
| 1,048,693 | 10 | 12 | 3,299.21 | 5,064.54 | 1,264.37 | 1,222.54 | 2.70× |
| 1,048,716 | 134,217,727 | 12 | 3,303.46 | 5,094.04 | 1,279.54 | 1,244.92 | 2.65× |

One single-thread replay took 1.84 CPU seconds after imports.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenseproof.py
~~~
