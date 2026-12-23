# A 17,110-bit exact prime test from an ordinary circle count

Every [quartic grid](grid_inspector_union.md) label N with no prime
divisor through 2,279,113 satisfies the following test. Count the
[normalized points](grid_inspector_cube_circle.md) on \(x^2+y^2=N\),
or equivalently take half the [triangular coefficient](grid_inspector_signedsmall.md#an-exact-triangular-reduction)
at \((N-1)/4\). Write this integer as \(C=\tau(N)/2\). Then
\[
 \boxed{\,N\text{ prime}\ \Longleftrightarrow\ C=1\bmod M,\qquad
 M=\prod_{p\le12011,\ p\ {\rm prime}}p\,}.
\]
Only the ordinary count is needed, without a primitive-point
restriction, a signed weight or any distribution assumption.
For a modular computation of the triangular coefficient use modulus
\(2M\) before the exact division by two.

A packed vector of **6,125,347** remainders occupies **13.10 GB**
or about 12.20 GiB. This fits within 16 GiB for the output vector.
The count can also be tested one small prime at a time. Direct
enumeration already permits stopping on the second point. This
precision saving matters for calculation by addition and subtraction,
where partial terms can cancel. The [paired calculation](grid_inspector_cube_joint.md)
still takes exponential work at full size.

[Proof replay](grid_inspector_cube_precision.py) ·
[Cutoff and false positive for periodic substitutes](grid_inspector_cube_periods.md) ·
[Earlier power-free correction](grid_heritage_257extract.md)

## Exponent budget

For a positive integer z, define
\(w(z)=\sum_{p^j\parallel z}j(p-1)\).
This is additive under multiplication, and \(w(z)\le z-1\)
since \((a-1)+(b-1)\le ab-1\). Write \(\Omega\) for the
number of prime factors counted with multiplicity. Since N is
a nonsquare and \(\tau(N)=\prod_{p^j\parallel N}(j+1)\),
\[
 w(C)=w(\tau(N))-1\le\Omega(N)-1
 \le\left\lfloor\frac{332436920}{\log_2 2279113}\right\rfloor-1
 =15,740,352=:E .
\]
At a prime C is one. Suppose a composite passes for a primorial M,
and let t be the first prime omitted from M. Then \(C=Mh+1\)
for a positive integer h. Every prime factor p of C is at least t.
The function \((\log p)/(p-1)\) decreases, so
\[
                    C\le t^{E/(t-1)} .
\]
At \(t=12263\) the right side is smaller than the preceding
primorial, which has **17,449 bits**. This already gives a
certificate. An independent arithmetic check obtained the same
threshold. The following refinement removes another 339 bits.

## Ruling out all remaining multiplicities

Take \(t=12037\), so M includes the first **1,440** primes.
Let \(k=\Omega(C)\). Then \(1\le k\le\lfloor E/(t-1)\rfloor=1307\).
The sum of its k prime factors including repetitions is at most
\(E+k\). With \(E=k b+r,\ 0\le r<k\), balancing integer factors yields
\[
 h\le H_k=\left\lfloor\frac{(b+1)^{k-r}(b+2)^r-1}{M}\right\rfloor .
\]
Only 51 of the 1,307 heights are positive.

For each surviving k and prime \(p\ge t\), divisibility of C by
\(p^j\) would require
\[
                  h=(-M)^{-1}\pmod{p^j}.
\]
If the least positive representative exceeds \(H_k\), the
multiplicity is at most \(j-1\). The replay starts at the first
power exceeding \(H_k\). Each earlier power has a representative
within the height. Higher solutions reduce to lower ones, so
the first impossibility gives a valid cap.

Fill the k positions with the cheapest primes respecting these
individual caps. This relaxes the requirement that the same h
work for all of them. It therefore gives a lower bound on \(w(C)\).
Once even charging all remaining positions at the current price
exceeds E by 20,000, that lower bound suffices. The smallest
margin over E was **19,272**, at \(k=1284\). Thus no positive h
works. A 17,110-bit modulus suffices.

## Checks and scale

The replay also checked the multiplicity formula against complete
height scans on 72 small cases. For every even n from 2 through
2,048 it counted the points on \(1+16n^2\) by independent integer
square roots. Of the 1,024 labels, 222 passed parity. Exactly 181
passed modulo six in this sample. Those 181 were precisely the
primes according to FLINT. The exact proof at the target size uses
all the stated primes through 12,011.

The previous ordinary count bound would reserve 12,531,764 bits per
counter. The new precision uses about 732 times fewer bits. This
ratio measures the counter widths. Neither method yet supplies
the coefficient in the required 5.15 seconds per label.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_cube_precision.py
~~~
