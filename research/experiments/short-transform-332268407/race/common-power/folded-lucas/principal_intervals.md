# Testing an interval of factors across the whole Proth list

One integer lattice and one rational approximation reduce an interval of trial divisors to at most \(d+1\) individual checks, shared by **all** multipliers \(2\le k\le K\). The interval can begin at any integer A meeting the size bound below. In particular, at the prize exponent the calculation with \(d=1\) leaves at most **two odd integers** to check in a window of length \(2^{55365425}\) starting anywhere in the specified 166,096,403-bit band.

The largest of three timed small comparisons took 0.0355 CPU milliseconds for two intervals, versus 7.939 milliseconds for a sieve followed by individual residue tests. This is a 224-fold speedup on that interval task. Covering just the one large band by the guaranteed width still takes \(2^{110730977}\) windows. This does not provide the required discovery speedup.

A separate exact formula below certifies an entire family of empty intervals at prize size. The [4,798,574 eligible labels](principal_euler.md) are still unresolved. [Implementation, measurements and checks](principal_intervals.py)

## Derivation

Let \(W=2^m\). We want all odd integers \(p=A+t\) in \(0\le t\le L\) that divide any \(1+kW\), with \(2\le k\le K<A\). Choose \(d\ge1\) with \(A^{d+1}\le W\). For an integer h and integer coefficients \(v_j\) let \(V(t)=\sum_{j=1}^d v_jt^j\). Find a short vector in the following lattice of dimension \(d+1\):
\[
 z_0=h\left(\frac{WL^{d+1}}{A^{d+2}}+\frac1{2A}\right),\qquad
 z_j=L^j\left(v_j+(-1)^j\frac{hW}{A^{j+1}}\right).
\]
Scale by \(2A^{d+2}\) for integer LLL, then verify exactly that \(0<\eta=\sum_j|z_j|<1/(4K^2)\). A nonzero vector that short must have \(h\ne0\), so make h positive. As \(W/A^{d+1}\ge1\), the final coordinate gives \(|v_d|\ge h\).

If p divides the label, \(q=(1+kW)/p\) is an integer. The rational
\[
 y=V(t)+hq/k
\]
has reduced denominator at most K. In the geometric expansion of \(hW/(A+t)\) the terms of degrees 1 through d cancel the approximants in V up to the errors \(z_j\). The absolute remainder is at most \(hWL^{d+1}/A^{d+2}\). Also \(h/(kp)\le h/(2A)\), so
\[
 |y-hW/A|\le\eta.
\]
Two distinct reduced fractions of denominator at most K differ by at least \(1/K^2\). If the closest one to \(hW/A\) is outside this interval then the entire block is empty. Otherwise write it as \(a/b\). Every possible match lies on the same polynomial
\[
 g(t)=(A+t)(bV(t)-a)+bhW=-bh/k.
\]

The leading coefficient is \(bv_d\), hence \(|g(t)/(bv_d)|\le1/2\). By factoring over the complex numbers, t lies within \(2^{-1/(d+1)}\) of at least one root. Its real part suffices. A certified absolute error below \(1/(4(d+1))\) still gives a distance strictly below one, since \(1-2^{-1/r}\ge1/(2r)\) for \(r\ge1\). Each root thus nominates at most one t with \(A+t\) odd. For each proposal test the integer quotient \(k=-bh/g(t)\), the range and the original divisibility. The last test discards any spurious match from multiplying by h. For a valid pair in the actual search, the index is \(t_{\rm label}=(k-2)/3\) and the eligibility mask can be applied.

This construction uses only \(d+1\) lattice coordinates. The [earlier quarter-power method](proth_eta_quarter.md) uses a bivariate polynomial for divisors in one residue class and can need a root calculation per label. The two methods cover different sets in an individual call.

## Sufficient width

The unscaled determinant is
\[
 \det=\frac{W L^{(d+1)(d+2)/2}}{A^{d+2}}
        +\frac{L^{d(d+1)/2}}{2A}.
\]
For \(K\le2^c\) and \(A\ge2^s\) put
\[
 J=2c+3+\lceil d/4\rceil+\lceil\log_2(d+1)/2\rceil .
\]
Take the largest nonnegative integer \(\ell\) satisfying both
\[
 \ell(d+1)(d+2)/2\le(d+2)s-m-(d+1)J,\qquad
 \ell d(d+1)/2\le s-(d+1)J .
\]
If one exists, \(L=2^\ell\) gives \(\det<2^{1-(d+1)J}\). The standard LLL first-vector bound \(\sqrt{d+1}\,2^{d/4}\det^{1/(d+1)}\) on the 1-norm is below \(1/(4K^2)\). The replay also checks the resulting norm by integer arithmetic.

For the table use \(m=332192807,\ c=28\) and all integer centers in \([2^s,2^{s+1})\), with \(s+1=\lfloor m/(d+1)\rfloor\). The final column counts a uniform cover using half-open steps of length L. These are bounds, independent of any assumption about factor frequencies.

| d | Center bits | log₂ L | Maximum individual checks per window | log₂ windows to cover band |
|---:|---:|---:|---:|---:|
| 1 | 166,096,403 | 55,365,425 | 2 | 110,730,977 |
| 2 | 110,730,935 | 18,455,124 | 3 | 92,275,810 |
| 3 | 83,048,201 | 8,304,794 | 4 | 74,743,406 |
| 4 | 66,438,561 | 4,429,216 | 5 | 62,009,344 |
| 8 | 36,910,311 | 820,216 | 9 | 36,090,094 |
| 16 | 19,540,753 | 127,709 | 17 | 19,413,043 |
| 32 | 10,066,448 | 17,939 | 33 | 10,048,508 |

Starting at \(A=2^{10000000}\), the 33-dimensional version gives \(\ell=13912\). This is near the [modeled depth needed for a small number of final tests](proth_eta_stages.md). Even at this depth, reaching the end of the next band by that uniform schedule takes \(2^{9986088}\) calls. Searching these windows serially is not viable. No full-size LLL timing is inferred from the table.

## Symbolic exclusion at the actual exponent

Put \(B=2^{55365467}, H=4B^3\), so \(W=2H^2\), and \(K=2^{28}\). For every integer
\[
 1\le u\le 2^{13841359}
\]
there is **no divisor of any label** in the interval
\[
 H+uB^2\ \le p\le\ H+uB^2+\left\lfloor B/(64uK)\right\rfloor .
\]
The first interval has width \(2^{55365433}\), and the shortest has width \(2^{41524074}\). Centers are spaced by \(B^2\). The proof checks all these intervals together without materializing a large label.

Indeed let \(f(z)=2z+W/z\), \(C=H+uB^2\). Division gives
\[
 f(C)=4H+u^2B/2-u^3/8+\frac{u^4}{8(4B+u)}.
\]
On the stated interval \(0\le f'(z)\le4(z-H)/H\le 2u/B\). Since \(Ku^4\le B\), it follows that
\[
 0< k f(p)+1/p-k(4H+u^2B/2-u^3/8)
 \le 1/32+1/32+1/H <1/8.
\]
The first two terms \(k f(p)+1/p=2kp+(1+kW)/p\) would be an integer for any divisor. The subtracted quantity is a multiple of one eighth, a contradiction. Scaled versions at \(B=2^{14},2^{18},2^{22}\) and \(K=16\) passed independent scans on all 28 intervals, including checks of both endpoints at every k.

## Measurements

A direct scan solves \(k=-2^{-m}\bmod p\) for every odd integer in the window. The faster comparison first removes multiples of all primes through 4,096 and uses FLINT for the surviving inversions. At exponent 97 all 162 length-128 intervals agreed with exhaustive scanning. The 34 containing the known factor 286,039,436,467,069 of \(1+11\cdot2^{97}\) included both endpoint cases. All 128 other starts gave empty intervals.

Each row below times two windows. One contains the listed prime factor and one starts at a pseudorandom position. All three interval methods reported precisely the pair in the table. The solver time is the mean over 100 repetitions. The two scans are single runs. The last column times complete base-three tests on all \(k=2\bmod3,\ 2\le k\le K\), averaged over 100 repetitions. Only the last column decides primality over the entire small list.

| m | K | L | k | Known factor | Solver ms | Odd scan ms | Sieved scan ms | Proth ms |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 153 | 15 | 65,536 | 11 | 103619899436615956771129 | 0.0355 | 54.705 | 7.939 | 0.0943 |
| 155 | 31 | 2,048 | 17 | 17865403246826875111601 | 0.0406 | 1.953 | 0.412 | 0.1910 |
| 161 | 31 | 16,384 | 29 | 437319012535925232799693 | 0.0411 | 13.628 | 2.140 | 0.2050 |

Six higher-degree controls at each \(d=1,2,3,4,6,8\) used \(K=2^{28}-1\). With \(x=2^r\) for even r, the two odd exponents \(u=2d+1,\ v=2d+3\) are coprime. The planted divisor \((x^u+1)(x^v+1)/(x+1)\) divides \(x^{uv}+1=1+2\cdot2^{ruv-1}\) by the cyclotomic factorization. These deliberately constructed examples exercise the arithmetic outside the eligible pool. All 36 calls recovered the prescribed divisor, up to 2,800 bits, including offset zero and offset L. The full replay took 1.26 seconds elapsed with a peak below 39 MB on a single low-priority CPU thread.
