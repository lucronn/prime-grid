# A prime count from two shifted Bernoulli polynomial values

For every denominator interval inside \(1\le j\le2^{64}\), a 60-bit
residue counts the prime labels. One 184-bit residue also gives the sum
of their denominators and identifies a singleton. This covers all
divisors of \(2^b+1\) in that interval, including those outside the
[original two boards](grid_parallel_pellfirst.md).

The [replay](grid_parallel_pellshift.py) checked 17 reduced windows.
At full size it checked the bounds. Computing the ordinary rounding
of the expression combining the two endpoints remains open.

## Why an interval can include nondivisors

Set
\[
 s=125436326,\quad b=206756550,\quad R=2^s,\quad D=1+2^b,\quad A=RD .
\]
More generally take \(1\le j<\min(R,2^{2s-b})\). Suppose a prime
\(p=1+Rd\) divides \(A+j\). Its positive cofactor is \(j+Re\) for
some integer \(e\ge0\), since \(j<R\). Hence
\[
 D=jd+e+Rde .
\]
If \(e\ge1\), then \(D\ge R+2\), forcing \(b>s\). Write \(C=2^{b-s}\).
Now \(de<C\) because \(D=1+RC\) and \(jd+e\ge2\). Thus
\(d+e\le de+1\le C\), giving
\(2\le jd+e\le jC<R\). This contradicts \(jd+e=1\bmod R\).

Consequently \(e=0\), \(j\mid D\) and \(p=N_j=1+A/j\).
Here \(2s-b=44116102\), so the full 64-bit interval satisfies the
bound. Every hit exceeds \(2^{332192812}\). The
[base-three certificate](grid_parallel_pellfirst.md#why-one-test-gives-every-prime)
applies to any identified hit, using the same exclusion above.

## One increment in the Bernoulli index

Let \(B_n(x)\) be the Bernoulli polynomial, \(B_n=B_n(0)\). For
\(0\le u<v\le2^{64}\) put
\[
 \Delta=B_{A/2}-B_A,\quad H(t)=\frac{B_{A+1}(A+t+1)}{A+1},\qquad
 F=\Delta\big(v-u-H(v)+H(u)\big).
\]
By Faulhaber's identity \(H(v)-H(u)=\sum_{u<j\le v}(A+j)^A\).
Thus only two endpoint values enter the formula for the power sum,
even without a list of divisors of D.

By von Staudt–Clausen, \(\Delta\) is congruent modulo one to the sum
of \(1/p\) over primes with \(p-1\mid A\) and \(p-1\nmid A/2\).
They satisfy \(p=1\bmod R\). Fermat's theorem gives
\(1-(A+j)^A=[p\mid A+j]\bmod p\). The interval argument selects
only prime labels. Conversely every prime label qualifies because
\(j\mid D\) is odd. For the set J of hit denominators in \((u,v]\),
\[
 F=I+\sum_{j\in J}1/N_j,\qquad I\in\mathbb Z .
\]

## Count and address

For \(n=A,A/2\), Bernoulli duplication gives
\[
 (1-2^n)B_n=\sum_{i=0}^{n-1}\binom ni 2^{i-1}B_i.
\]
The constant term is \(1/2\). For \(i\ge1\), the valuation of the
summand is at least \(v_2(n)-v_2(i)+i-2\ge v_2(n)-1\), using
\(v_2(B_i)\ge-1\). Hence \(B_n-1/2\) has valuation at least
\(v_2(n)-1\), so \(\Delta\) and F vanish modulo \(2^{s-2}\).
Each \(N_j^{-1}=1\bmod R\), giving \(I=-|J|\bmod 2^{s-2}\).
This also gives the [screened count](grid_parallel_pellmoment.md)
directly as \(-\operatorname{round}(F)\bmod2^{25}\) when using that
selection's power sum. It uses the local residue of F in addition to
the ordinary rounding.

Write \(k=|J|,\ z=\sum_{j\in J}j\). Every prime divisor of D is one
modulo four since \(2^b\) is a square. Thus \(j=1\bmod4\) and
\(7\nmid j\). Also \(A=2\bmod3\) and \(A=1\bmod7\), so primality
requires \(j=2\bmod3,\ j\ne6\bmod7\). This leaves the five classes
\(5,17,29,53,65\bmod84\). Therefore
\[
 k\le5\lceil 2^{64}/84\rceil=1098020480577949505<2^{60},
 \qquad z<2^{124}.
\]
The two ordinary nearest-integer formulas are
\[
 \boxed{\ -\operatorname{round}(F)\bmod2^{60}=k\ },\qquad
 \boxed{\ \operatorname{round}((2^{60}A-1)F)\bmod2^{184}=k+2^{60}z\ } .
\]
Indeed the first rounds to I before negation. For the second,
\(A/N_j=j-j/N_j\), and the total rounding correction has magnitude
at most \((k+2^{60}z)/\min_{j\in J}N_j<2^{-332192628}\) for nonempty
J. The integral contribution from I is \(-I\bmod2^{184}\).
If \(k=1\), z identifies the denominator. For several hits, bisecting
an occupied interval requires at most 64 further count queries to
isolate one.

## Checks and remaining cost

* At \((b,s)=(2,4),(2,6),(6,4),(2,8)\), all 11 windows gave the same
  power sum from direct integer powers and independently evaluated
  Bernoulli polynomials through degree 1,281. The six windows at
  \((2,8)\) also tested packing with one low count bit. The returned
  words were zero for empty intervals and 11 for the hit at \(j=5\).
* At \((6,8)\) six more windows used direct powers and exact Bernoulli
  numbers. The interval \((0,65]\) returned two hits and sum 70 by
  separate count and address roundings. FLINT confirmed 3,329 and 257
  at \(j=5,65\). The full degree-16,641 polynomial was unnecessary
  for this control.
* Outside the stated bound, at \((b,s)=(6,4)\), the shift 14 gives
  a term \(1/17\bmod1\) since \(17\mid1040+14\), although
  \(14\nmid65\).

The 184 bits measure the answer. Direct evaluation of the polynomial
would require degree \(A+1>2^{332192876}\). The 2-adic calculation
alone gives zero on every unrounded F, leaving the full-size count
and the time to compute it unknown.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellshift.py
~~~
