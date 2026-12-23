# Recovering the exponent from one line in a Mersenne group

The [2,328,329 candidates](grid_inspector_mersenne_packet.md) fit one
streaming calculation. It reports the exact prime bits in exponent order
after one pass over rational directions. A typical line can check every
exponent with up to three individual tests and just two possible
perpendicular coordinates. No loop over the list of exponents is needed
on that line. Even on the exceptional lines the number of intervals grows
at most logarithmically.

The scheme uses polynomial space and \(2^{P/3}\operatorname{poly}(P)\)
bit operations with P the largest exponent. It avoids the exponential
storage of the [dual walk](grid_inspector_mersenne_multiorbit.md).
At P = 449,999,947 its outer loops alone still visit
\(2^{149999982}\) pairs. The [budget and spacing calculation](grid_inspector_mersenne_spacing.md)
cuts this to \(2^{145014356}\) at the modeled median by shortening
the interval. Explicit enumeration is impractical at either size.
[Replay](grid_inspector_mersenne_lines.py)

## Assigning one direction to each point

Let A and P be odd, \(A\le P\), \(m=\lceil P/6\rceil\), \(A\ge4m+1\).
For all odd p in this interval count positive solutions of
\[
               x^2+6y^2=2^p-1.
\]
Both coordinates are odd. After keeping \(\gcd(x,y)=1\), the
[primitive count](grid_inspector_mersenne_multiorbit.md#primitivity-without-replaying-a-hit)
modulo two is the exact primality indicator. Toggle that exponent's
output for each such point.

Use \(B=2^m\) and the Euclidean algorithm on \(B^2\) and
\(t=y/x\bmod B^2\). Stop at the first remainder \(r\le B\),
including t itself. If \(r=b t\bmod B^2\) with the signed coefficient
given by Euclid, then \(1\le |b|\le B\). Indeed the preceding
remainder times \(|b|\), plus the current remainder times the absolute
preceding coefficient, is \(B^2\). The last nonzero remainder is
one. Divide the pair \((|b|,\operatorname{sign}(b)r)\) by its
common divisor g to get the canonical \((u,v')\). With \(h=\nu_2(g)\)
the two reduced entries are odd, since the original entries are
congruent up to an odd unit modulo \(2^{2m}\). Put
\[
 v=|v'|,\quad \ell=\lceil\log_2\max(u,v)\rceil\le m-h,\quad s=m+\ell.
\]
Thus \(uy-v'x\) is divisible by \(2^{2m-h}\), hence by \(2^s\).

Use signed coordinates X and Y from x and y, first choosing
\(X=x,\ Y=\operatorname{sign}(v')y\), then reversing both if needed
so that \(C>0\) below. The quantities are
\[
 D=u^2+6v^2,\quad C=uX+6vY,\quad W=uY-vX,\quad
 C^2+6W^2=D(2^p-1).
\]
Here C is odd, \(2^s\mid W\), \(D=7\bmod8\). Consequently
\[
  C^2=-D\bmod2^{2s+1},\qquad 0<C<\sqrt{D\,2^P}.
\]
This uses \(p\ge 2s+1\). The possible C occupy two opposite classes
modulo \(2^{2s}\). For any two odd roots, one of their sum and
difference has valuation exactly one, proving completeness. Newton
lifting starts with one modulo eight and replaces r by
\(r+(-D-r^2)/(2r)\) in the dyadic integers. Precision b of the
square agreement rises to \(2b-2\).

The sweep enumerates positive odd coprime u and v below B and these
two progressions for C. At level \(\ell\) there are at most \(2^{2\ell}\)
directions. Each progression contains fewer than
\(1+3\cdot2^{m-\ell}\) entries, by \(P\le6m\) and \(D\le7\cdot4^\ell\).
Hence the total through level J is below \(2^{m+J+5}\). No stored
list of lines is needed.

## Removing the loop over exponents

Put \(E=(C^2+D)/2=2^e E_0\) with \(E_0\) odd. The remaining equality is
\[
                       3W^2=D2^{p-1}-E .                     \tag{1}
\]
If \(p-1<e\), division by \(2^{p-1}\) requires the right side to
be three modulo eight. Only \(e=p+1\) works. At \(p-1=e\) a direct
test covers every possibility including zero. For \(p-1>e\), e
must be even and \(W=2^{e/2}w\) with w odd. In all cases e is even.
At \(p=e+3\) the normalized equation requires \(E_0=1\bmod8\).
At \(p\ge e+5\) it requires \(E_0=5\bmod8\).
Test the three boundary exponents \(e-1,e+1,e+3\) when in range
and feasible. For the remaining branch start at \(L=\max(A,e+5)\).

The linear relation \(uW+vC=DY\) gives one odd modulus. Set
\[
 g_0=\gcd(u,D)\in\{1,3\},\quad H=D/g_0,\quad
 d=\lfloor\log_2(D/g_0^2)\rfloor .
\]
C must be divisible by \(g_0\). In particular when three divides u,
the congruence gives W modulo \(D/3\). In the other cases it gives
W modulo D. Let \(b=L-1-e\ge4\) and use both constraints
\[
 \frac{u}{g_0}2^{e/2}w=-v\frac C{g_0}\bmod H,\qquad
 w^2=-E_0/3\bmod2^b .
\]
The first has an invertible coefficient. The second gives two
opposite classes modulo \(2^{b-1}\). Combine by the Chinese
remainder theorem. For
\[
                  L\le p\le T=\min(P,d+2L-e-4)
\]
each class gives just its centered representative. Indeed
\[
       4w^2<\frac43 D2^{p-1-e}\le\frac23 H^2\,2^{2b-2}.
\]
Thus both possible w values are available before choosing p.
For each compute \(V=3w^2+E_0\), set \(p=1+e+\nu_2(V)\), and
require p odd and in the interval and \(V=D2^{\nu_2(V)}\).
The oddness test is essential. An early control also admitted two
points at the even exponent 34 before that condition was applied.

Continue at the next odd L above T. Since \(d\ge0\), the positive
quantity \(L-e-3\) at least doubles at each continuation. If
\(d\ge P-A-1\), one interval covers all remaining exponents.
For A = 332,237,683 and P = 449,999,947 the estimate
\(d\ge2\ell-6\) suffices from level **58,881,135**. All smaller
levels together contain fewer than \(2^{133881131}\) lines.

Finally try both signs of each distinct \(|W|\) and keep integral
\[
             X=(uC-6vW)/D,\qquad Y=(vC+uW)/D .
\]
Recompute the canonical direction from \((|X|,|Y|)\) and require
\((u,\operatorname{sign}(XY)v)\). This makes each point appear
once, as its relative sign and the global sign of C are now forced.
A line can supply several exponents. For \(u=v=1,\ C=181\),
the points \((-29,35)\) and \((355,-29)\) have \(W=64,-384\)
and exponents 13 and 17 respectively.

## Validation

Seven overlapping ranges from 9 through 47 reproduced all 92
point occurrences from independent integer square loops, without
duplicates within any range. Direct Lucas–Lehmer tests after checking
the exponent matched every primality bit. The replay also generated
a point for each of 13 published primes from p = 31 through 4,423,
then recovered the point and p using its line in two windows.
Five of these 26 checks exercised the reduced odd modulus.
The planted tests supply a direction and constant, so they verify
the inner calculation only.

| Odd exponents | Lines | Scalar line/exponent visits | Boundary visits | CRT intervals | Shared CPU s | Scalar CPU s |
|---|---:|---:|---:|---:|---:|---:|
| 13–17 | 59 | 177 | 17 | 8 | 0.000119 | 0.000073 |
| 29–41 | 11,668 | 81,676 | 5,724 | 1,773 | 0.016213 | 0.016344 |
| 33–47 | 45,902 | 367,216 | 22,914 | 6,982 | 0.066954 | 0.070029 |
| 37–53 | 183,715 | 1,653,435 | 92,576 | 28,258 | 0.472003 | 0.460939 |

Both arms include line construction. A scalar visit can reject a
negative radicand immediately. The reduced runs show no consistent
timing advantage. The largest run took slightly longer despite the
reduction in visits. The full replay used 1.656 CPU seconds and
52,985,856 bytes peak resident memory.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_lines.py
~~~
