# A primality criterion from interleaved Pell signs

Inserting a trace halfway between consecutive Pell measurements gives
a row of signs with an exact polynomial identity at every Mersenne
prime. Even the identity reduced modulo the candidate proves
primality. Three approaches to reading it cheaply ran into limits.

* Two 334-member batches agree on 256 signs, including all 128
  measured across the archive. Only one contains a known prime.
* Across all possible starting traces at a prime, every pattern of
  the \(p-1\) signs at successive doubling steps occurs exactly once.
  Tests relying solely on this general identity need extra information
  about the chosen starting value.
* In a shorter polynomial certificate, putting just one nonzero term
  at odd positions forces over seven eighths of all even positions to
  be nonzero at the target size.

[Offline replay](grid_census_conference.py) · [Original 64 measurements](grid_census_stream.md) · [Cost model](grid_census.md)

## Exact criterion

Let p be odd and at least three, \(N=2^p,\ M=N-1,\ t=2^{(p+1)/2}\).
Work modulo M with \(V_0=2,\ V_1=t,\ V_{j+2}=t V_{j+1}+V_j\).
Define \(s_j=(V_j/M)\) by the Jacobi symbol and put
\(S(X)=\sum_{0\le j<N}s_jX^j\).
Then the following are equivalent.

1. M is prime.
2. \(S(X)S(-X)=M\) over the integers modulo \(X^N+1\).
3. \(S(X)S(-X)=0\) modulo both M and \(X^N+1\).

At a prime, 3 is a nonsquare, \(t^2=2\) and
\(\beta=(1+\sqrt3)/t\) has norm −1. Thus \(\beta^N=-1\) and
its order is \(2N\). Its conjugate is \(-\beta^{-1}\), so
\(V_j=\mathrm{Tr}(\beta^j)\) and \(V_{2j}\) is the original Pell
trace. The signs change sign after N steps, \(s_{-j}=(-1)^j s_j\),
and their unique zero in the row is at \(H=N/2\).
For the zero claim, trace zero requires
\((M-1)j=N\bmod 2N\), equivalent to \(j=H\bmod N\).

The first N powers of \(\beta\) represent all lines of the quadratic
extension as a two-dimensional vector space over \(\mathbf F_M\).
Indeed the cyclic subgroup intersects the base field in just \(\pm1\).
For \(0<d<N\), the linear forms \(\mathrm{Tr}(x)\) and
\(\mathrm{Tr}(\beta^d x)\) are independent by the nondegenerate trace
pairing. The character of their product is invariant under scaling
by a nonzero scalar. On the projective line it sums to zero, by
normalizing the first form to one and summing the character of the
second. Thus \(\sum_{j=0}^{N-1}s_js_{j+d}=0\), including the minus
sign on wraparound. At shift zero the sum is M. Since
\(S(X^{-1})=S(-X)\) modulo \(X^N+1\), this proves the integer identity.

For the converse, take a proper prime divisor q of a composite M.
Let \(a=\max(v_2(q-1),v_2(q+1))<p\). Repeated squaring gives
\(q^{2^{p-a}}=1+N\bmod 2N\) by lifting the exponent. For every root
\(\lambda\) of \(X^N+1\) over the algebraic closure of \(\mathbf F_q\),
\(-\lambda\) is therefore a Frobenius conjugate of \(\lambda\).
The modular identity forces \(S(\lambda)=0\) for all N distinct
roots. This contradicts degree below N and constant coefficient one.
In fact the converse allows arbitrary coefficients with constant
coefficient one.

Full polynomial multiplication checked both identities for every
odd p from 3 through 19. Both passed exactly at 3, 5, 7, 13, 17, 19.
The complete row at the smallest prize exponent would have
\(2^{332192807}\) positions.

## The extra measurements on the archive

The odd indices have \(V_{2k+1}=t u_k\) with \(u_0=1,\ u_1=5\),
\(u_{k+2}=4u_{k+1}-u_k\). The factor t has Jacobi sign +1.
The first 64 odd terms have a 3,165-bit LCM with 130 distinct prime
divisors. The [same finite order check](grid_census_raw.md#what-the-divisibility-test-can-see)
shows no zero at any of these positions for any prime exponent
at least 100,000. The even terms give the original 64 measurements.

The new sweep across 2,329,806 labels took 6.31 CPU seconds.
A separate FLINT implementation using the integer recurrence for
\((1+\sqrt3)^n+(1-\sqrt3)^n\) and a direct product reproduced all
64 added signs in a run of 11.86 CPU seconds including data loading.
Minus signs are ones, with the earliest time in the low bit.

| Measurements | Packed bits |
|---|---|
| Odd positions 1 through 127 | 0x3625aa37f6091268 |
| Even positions 2 through 128 | 0xd4a5d100b9e50d70 |
| Interleaved positions 1 through 128 | 0xa7348c33e6460515df96a86301a63e40 |

Using the [archived controls](grid_census_raw.md#matching-every-multiplicative-binary-character),
one historical positive at 136,279,841 can be exchanged against an odd
subset of negative controls, splitting the latter to balance the sizes.
Shared endpoints are 100,000,223 and 400,000,283. The rank of 272
switchable pairs on 256 positions is 253. Positions 1 and 2 are always
positive and positions 4 and 6 differ by the parity of the batch size.
These are the only missing pivots. An even-size batch can therefore
realize the measured 128 signs and every continuation to 256 signs.
Both 334-member examples use all plus signs for the continuation.
The replay remeasures all 256 positions separately for both groups.
These are controls at historical and prize sizes. The unmeasured
archive continuation and its actual prime count are unknown.

## What short tests of the identity can decide

### Using the identity modulo eight

Assume a reflected sign row with the specified zero, \(s_0=1\).
Write \(f_i=[s_i=-1]\), with \(f_H=0\), and \(K=N/4\).
Every assignment to \(f_1,\ldots,f_K\) has **exactly one** completion
satisfying the norm identity modulo eight.

To see it, set \(Y=X^2,\ J=1+Y+\cdots+Y^{H-1}\),
\(C=(1+X)J-Y^K\) and \(S=C-2F\) with
\(F=\sum f_iX^i=E(Y)+X O(Y)\). The product \(C(X)C(-X)\)
is \(4\sum_{j<K}Y^j-1\) modulo \(X^N+1\). Expand the norm,
subtract M, divide by four and reduce modulo two. At coefficient
\(0\le k<H\) this gives
\[
 [k<K]+\sum_i f_i+f_{(2k+H)\bmod N}+f_k+f_{k+H}=0 .
\]
The sum is one modulo two by reflection, since the \(K-1\)
even-index pairs have opposite signs. Equations at 0 and K follow
automatically, and k and \(H-k\) give the same relation. For
\(r=K-1,\ldots,1\), set \(f_{H-r}=r+f_r+f_{H-2r}\bmod2\).
Reflection supplies the rest. Enumeration at lengths 8, 16 and 32
gave exactly 4, 16 and 256 solutions.

### Using the full integer identity at varied starting traces

At a prime replace \(\beta\) by \(\beta^a\) for \(1\le a<2N\)
with \(a=1\bmod4\). These are representatives of conjugate pairs
of all norm −1 elements, since conjugation exchanges a and \(N-a\).
Every such row satisfies the full integer norm.

For each \(j=0,\ldots,p-2\) choose any odd \(d_j\) and observe the
sign at \(d_j2^j\). There are \(2^{p-1}\) starting traces and
**every one of the \(2^{p-1}\) sign words occurs once**. Indeed two
different representatives differ by \(2^v\) times an odd number,
\(2\le v\le p\). At \(j=p-v\) their powers differ by the factor
\(\beta^N=-1\), flipping a nonzero sign. This proves injectivity.
The argument also works for an adaptive order of queries and
multipliers, using each valuation just once. Two identical transcripts
use the same queries. Completing a partial tree gives exactly
\(2^{p-1-k}\) traces per k-sign transcript.

The replay verified two full choices of multipliers at all six small
primes, including 262,144 different words for each choice at p = 19.
A separate enumeration by starting trace found exactly 256 occurrences
of every eight-bit doubling prefix at p = 17. Even fixing the first
two signs to the seed's values leaves every combination of the rest.
Fixing the numerical trace t itself removes the freedom to vary a.
A test that uses additional arithmetic specific to that trace lies
outside this conclusion.

For a different set of s distinct indices \(1\le n_i<M\), every
sign pattern still occurs whenever
\[
 2^{s+1}(2+\sum_i n_i)(\sqrt M+1)<M .
\]
Write \(V_n(x)\) for the same recurrence with trace x. Admissible
traces have \(x^2+4\) nonsquare. All the polynomials \(V_{n_i}(x)\)
and \(x^2+4\) are independent modulo squares over the algebraic
closure. For the largest n in any product containing a trace, put
\(x=z-z^{-1}\) and choose \(-z^2\) of order \(2n\).
Then \(V_n=z^n+(-1)^n z^{-n}\) has a simple zero shared by no
smaller trace. The substitution is unramified there. Expand the
product of the \(s+1\) signed character indicators. The usual Weil
bound for a nonsquare polynomial of degree d gives at most
\((d-1)\sqrt M\) in absolute value per nonconstant sum, with at most
\(2+\sum_i n_i\) excluded roots in total. The inequality makes the
result positive. At prize size it covers 100 million distinct indices
up through \(2^{66000000}\). As above, the starting trace varies.

## A compressed certificate and its cost

For prime exponents \(p\ge13\), put \(h=\lceil p/4\rceil\),
\(D=2^h,\ m=D/2\). The [quarter-length divisor classification](../../cofactor/reuse/transfer/quarter.md#divisor-classification)
excludes any proper prime divisor equal to \(\pm1\bmod D\).
Thus the same Frobenius argument works with D replacing N. Look for
\(S(X)=B(X^2)+X\), where B has degree below m and
\[
 B(Y)^2=Y\bmod(M,Y^m+1).
\]
The coefficient of X is one, enough for the contradiction at a
composite. This also describes any witness with only one odd term
having a unit coefficient, after scaling and shifting by an even
exponent.

At prime M take a primitive \(2D\)-th root \(\zeta\) over the
quadratic field, and put \(\eta=\zeta^2\). At \(\eta^{2i+1}\) choose
\(B(\eta^{2i+1})=\epsilon_i\zeta^{2i+1}\). Frobenius inverts
\(\zeta\), so \(\epsilon_{m-1-i}=-\epsilon_i\) is the exact condition
for interpolation over the base field. There are \(2^{m/2}\) roots.
For \(G(Z)=\sum_{i<m}\epsilon_i Z^i\), inversion gives
\[
 m b_j=\zeta^{1-2j}G(\eta^{1-2j}).
\]
If t coefficients vanish, then
\[
 M^t 2^{m-1}\ \le\ m^{m/2}.
\]
Indeed multiplication by G in the integer ring modulo \(Z^m+1\)
has nonzero determinant by irreducibility. Its rank modulo M is
at most \(m-t\) by the distinct vanishing evaluations. Its rank modulo
two is one since G reduces to \((Z-1)^{m-1}\). The determinant is
therefore divisible by \(M^t2^{m-1}\), while Hadamard's inequality
bounds its magnitude by \(m^{m/2}\). In particular
\(t/m<1/8\) since \(\log_2 m=h-1\) and
\(4(h-1)\le p-1<\log_2 M\).
At p = 332,268,407 this forces over \(7\cdot 2^{83067098}\)
nonzero coefficients. This bound concerns a literal sparse list.
A more general circuit or a witness with both parities unrestricted
would require a different argument.

At D = 64 the replay enumerated all 65,536 roots for each of four
Mersenne primes. Minimum support out of 32 was 28, 30, 32 and 32
for p = 7, 13, 17 and 19 respectively. Direct polynomial squaring
verified each minimum witness. The replay also tests smaller D.

## Offline replay

Run in this directory with the archived data, GMP, a C compiler and cached packages.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_conference.py
~~~
