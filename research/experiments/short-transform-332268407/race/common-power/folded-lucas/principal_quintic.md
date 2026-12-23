# Quintic reciprocity for Mersenne factors of the form 10p+1

In the fixed interval \(335544235\le p\le500000000\), the test found
**66,338 additional composite Mersenne numbers**. None of these exponents
was excluded by the earlier factor sweep or the December reports.
The prior list of 7,736,217 positions fell to **7,669,879**, a reduction
of 0.8575%. The combined sweep now covers all prime factors smaller
than \(14p+1\). The next multiplier \(12p+1\) is 5 modulo 8 for odd p,
so it cannot divide \(2^p-1\).

[Quintic sieve and two power checks](principal_quintic.py) ·
[Original interval and report exclusions](principal_mersenne.md) ·
[Earlier sieve](principal_mersenne_sieve.py)

## Decisions and timing

There were 658,783 pairs of primes \(p,q=10p+1\). Exactly 329,862 had
\(p=3\bmod4\). Both independent power calculations agreed with the
norm test on every pair. The norm test produced each successful pair
once. Of the 66,338 factors, 28,102 exceeded \(2^{32}\).

| Operation | CPU seconds |
|---|---:|
| Sieve both primes | 0.3213 |
| Enumerate and match quintic norms | 0.2954 |
| Direct vectorized powering with centered residues | 0.1269 |
| Direct Python integer powering | 2.5657 |
| Independent FLINT primality checks of both primes | 0.5094 |
| Reconstruct and intersect the prior list | 1.7398 |
| Entire replay | 5.5584 |

The first development run took 0.3016 seconds for the norms and 0.1269
seconds for centered powering. The vectorized comparison handles even
the pairs ruled out by the congruence modulo 8. In each square it uses
\(\min(x,q-x)^2\bmod q\), whose numerator stays below \(2^{63}\).
An ordinary unsigned 64-bit square of a residue can overflow here.
The norm test was about 2.3 times slower than centered powering in the
replay. These inexpensive factors may already be known to other searches.
The count measures the change to this particular list.

## Why the norm test works

For an odd prime p and a prime \(q=10p+1\), divisibility requires
\(2^p=1\bmod q\). Thus 2 must be a square, restricting p to 3 modulo 4.
For these p, q is 7 modulo 8 so 2 is indeed a square. In the cyclic
group of order \(10p\), a square is a fifth power exactly when its
order divides p. Also \(p=1\bmod3\) since otherwise q would be divisible
by 3 in this interval. Consequently every hit has \(p=7\bmod12\) and
\(q=71\bmod120\).

Let \(\zeta=\zeta_5,\ K=\mathbf Q(\zeta)\) and
\(\tau=(1+\sqrt5)/2=1+\zeta+\zeta^{-1}\). The integer ring is
\(\mathbf Z[\zeta]\) and the absolute discriminant is 125. The Minkowski
bound \((4!/4^4)(4/\pi)^2\sqrt{125}<2\) gives class number one.
The prime q splits completely. Choose a generator \(\alpha\) of a
prime above q, so \(N_{K/\mathbf Q}(\alpha)=q\). Multiply by a power
of \(\zeta\) to make it primary, meaning congruent to an integer modulo
\((1-\zeta)^2\). Eisenstein reciprocity gives

\[
             (2/\alpha)_5=(\alpha/2)_5 .
\]

The left side is one precisely when 2 is a fifth power modulo q. Since
2 has order four modulo 5, the residue field at 2 is \(\mathbf F_{16}\).
The right side reduces to \(\alpha^3\) in this field. It is one precisely
when \(\alpha\bmod2\) belongs to \(\mathbf F_4^\times\). Conjugation acts
as the fourth power, so the whole test is
\(\alpha=\bar\alpha\bmod2\).
[Related use of Eisenstein reciprocity](../../cofactor/reuse/transfer/phase.md)

Write \(\alpha=\sum_{i=0}^4 n_i\zeta^i\). The coefficients are unique up
to a common translation. Put \(S=\sum_i n_i\), which is nonzero modulo
5 since q differs from 5. Multiplication by \(\zeta^h\) increases
\(\sum_i i n_i\bmod5\) by \(hS\). There is exactly one such rotation
making this weighted sum zero, the primary condition. The sign and
common translation now give \(S=1\) or 2 uniquely. Conjugation modulo
2 requires \(n_1=n_4,\ n_2=n_3\bmod2\), since the zeroth coefficient
is fixed. Hence use

\[
 (n_0,n_1,n_2,n_3,n_4)=(S-2a-2b,\ a+c,\ b+d,\ b-d,\ a-c),
 \qquad c+2d=0\bmod5.
\]

For the remaining units put \(A=|\alpha(\zeta)|^2\),
\(A'=|\alpha(\zeta^2)|^2\), so \(AA'=q\). Every unit is a root of unity
times \(\tau^k\). Its relative norm to \(\mathbf Q(\sqrt5)\) is a
totally positive unit, hence \(\tau^{2k}\), and the remaining unit has
all conjugates on the unit circle. The real unit \(\tau\) preserves
primarity and the condition modulo 2. Scaling by a power of \(\tau\)
chooses exactly one value of A satisfying

\[
       \sqrt q/\tau<A<\tau\sqrt q,\qquad A+A'<\sqrt{5q}.
\]

The two displayed restrictions are equivalent. Equality would put
\(\sqrt q\) in \(\mathbf Q(\sqrt5)\), impossible here. The four conjugates
rotate \((c,d)\) by quarter turns. Exactly one has \(c>0,\ d\ge0\),
since \(c=d=0\) would give a square norm. These restrictions explain
the absence of duplicates at prime q.

## Enumeration

Put \(x=5(a+b)-2S,\ y=a-b\). The full inverse conditions are
\(x=1,3\bmod5\) and \(x=y\bmod2\), since x determines S and then
\(a+b=(x+2S)/5\). Multiplication by the conjugate gives

\[
 T=A+A'=\frac{x^2+5y^2}{2}+5(c^2+d^2),\qquad
 D=\frac{A-A'}{\sqrt5}=c^2+4cd-d^2-xy,
 \qquad 4q=T^2-5D^2 .
\]

The scaling restriction is now \(T>5|D|\). For example,
\((x,y,c,d)=(-282,-100,46,97)\) gives \(T=122387,\ D=-17645\),
\(q=3355461911,\ p=335546191\). The next two exponents with factors
were 335556583 and 335557099.

The inequalities \(2\sqrt{q_{\min}}\le T<\sqrt{5q_{\max}}\) bound
both halves of the search. There are 88,853 real pairs and 4,969
imaginary pairs. Sort the real pairs by \((x^2+5y^2)/2\). Group the
imaginary pairs by their contributions to T and D modulo 48, which
determine the corresponding squares modulo 96 after adding the real
parts. We require \(T^2-5D^2=92\bmod96\) since \(q=23\bmod24\).
Restricting to these groups and the permitted trace interval leaves
9,465,360 norm evaluations. The interval and unit normalization retain
2,587,162 rows before filtering for both primes.

The two prime progressions are sieved through
\(\lfloor\sqrt{5000000001}\rfloor\). Every accepted prime pair is also
checked with FLINT. The earlier sieve counted 8,287,943 prime exponents,
551,259 with a factor, and 476 set aside from the archive, nine of
which already had a factor. The new hits cannot overlap those earlier
factor checks. At \(p=7\bmod12\) both \(2p+1\) and \(8p+1\) are divisible
by 3, and \(6p+1=3\bmod8\). A separate direct power check on all 476
reported positions found no match.

## Replay

The replay checks the previous survivor digest and the updated one.
All digests use increasing exponents as little-endian unsigned 32-bit
integers.

| List | SHA-256 |
|---|---|
| Quintic hits | `77afb40b384a8921461653019c35664cf383d5d5ce4933dabfdd4b1f3c508aff` |
| Survivors | `d59eea1dbcf23181080fb1a6bba1e358373a389a4bd13d57af4a9b0ff68c0279` |

The remaining exponents sum to 3,202,350,618,923,803. Even a single
dense residue of the pooled Lucas calculation would still take about
400 TB. The four-coordinate enumeration grows linearly in the factor
cutoff for proportional intervals, as each coordinate scales with its
fourth root.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_quintic.py
~~~
