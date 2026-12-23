# A sieve on the length of a repeated word

Start at \(v_0=(1,1,1,1)\) and take an all-plus word of length \(2h\)
in the [palindrome construction](../palindrome/proof.md). Let \(X_h\)
be the first coordinate and write \(N_h=2^{2h+3}-X_h^2\). Each number
has a known primitive palindrome and two additional quadratic
representations. Every prime divisor is 1 or 7 modulo 48.

A prime can divide members of this sequence on at most four
progressions of \(h\), except that 7 is handled directly.
The [sieve](sieve.py) solves for those progressions, screening
134,217,728 different heights starting at 166,096,404. Trial primes
through 1,048,576 leave **18,912,669 candidates**, each with over
100 million digits. The [independent checks](check.py) account
for every progression. This calculation screens for factors.
Identifying one prime cheaply remains open.

## A spectral identity including arbitrary prefixes

Use \(A=A_+\) and \(Q,R,S=Q^{-1}R\) as in the
[prefix determinant calculation](../pal-unique/proof.md).
Start with any prefix of length \(r\) and vector \(v=(a,b,c,d)\).
For \(j\) further plus signs before reflection put
\[
 B=2^{r+3},\qquad x_j=v^\top R A^{2j}v/8,\qquad
 u=a+c,\quad w=b-c+2d ,
\]
\[
 T=5u^2+2uw+3w^2,\quad F=3u^2+4uw-w^2,\quad
 \Delta=u^2-2uw-w^2.
\]
Let \(s=\sqrt{-7}\), \(\lambda=(1+s)/2\), and set
\[
 f_j=14x_j-F2^j,\quad z_j=-(2f_{j+1}+3f_j)/7.
\]
Then
\[
 f_j+s z_j=(f_0+s z_0)\lambda^{2j},\qquad
 2(f_j^2+7z_j^2)=(7B-T)^2 4^j .                         \tag{1}
\]
Indeed the characteristic polynomial of \(A\) is
\((x^2-2)(x^2-x+2)\). The minimal polynomial of \(A^2\)
divides \((x-2)(x^2+3x+4)\). Expanding
\(x_2+3x_1+4x_0=F\) using \(A,v,R\) gives the first identity by
the second-order recurrence and \(\lambda^2=(-3+s)/2\).
For the second, put \(V=a^2+b^2+2c^2+4d^2=B\).
Substituting the quadratic expressions for \(x_0,x_1,T,F\) gives
\[
 2\{7f_0^2+(2f_1+3f_0)^2\}=7(7V-T)^2 .
\]
Multiplication by \(\lambda^2\) multiplies the norm by 4.
All quantities except \(s,\lambda\) in (1) are integral since
\(2f_{j+1}+3f_j\) is divisible by 7.

With \(N=2^{2(r+j)+3}-x_j^2\), expansion using
\(T^2-2F^2=7\Delta^2\) gives the additional square identity
\[
  2z_j^2=4^j(\Delta^2-2BT)+8F x_j 2^j+56N.             \tag{2}
\]
For each odd divisor of \(N\), \(t=x_j/2^{r+j+1}\) is a
square root of 2. Consequently
\(\Delta^2-2BT+2BFt=(t z_j/2^j)^2\) in that residue ring.
The checker tests both identities by direct word evaluation at
3,315 combinations of prefix and suffix.

## The all-plus case

Here \(r=0,\ B=8,\ T=40,\ F=24,\ \Delta=-8\).
For \(p=2h+3,\ Y=2^h\) let \(U_p=(\lambda^p-\bar\lambda^p)/s\).
Equation (1), or the first three values and the recurrence, gives
\[
 7X_h=12Y+\lambda^p+\bar\lambda^p,\quad
 X_0=1,\quad X_1=5,\quad X_{h+2}=24\cdot2^h-3X_{h+1}-4X_h .
\]
As \(\lambda\bar\lambda=2\), we obtain
\[
 U_p^2=-7X_h^2+24X_hY-16Y^2,\qquad
 N_h=U_p^2+6(X_h-2Y)^2,\qquad
 4N_h=U_p^2+3(X_h-4Y)^2 .                              \tag{3}
\]
Both representations are primitive at odd primes. If \(q\mid N_h\)
then neither \(X_h-2Y\) nor \(X_h-4Y\) vanishes modulo \(q\),
by \(X_h^2=8Y^2\bmod q\). Also \(3\nmid N_h\) because 2 is a
nonsquare modulo 3. Thus \(-3\) is a square modulo \(q\) and
\(q\equiv1\bmod3\). Since \(\Delta=-8\), the prefix criterion gives
a primitive word. The quartic splitting rule forces \(q\equiv1,7\bmod16\).
Combining gives precisely the necessary classes \(1,7\bmod48\).

For size, \(|X_h|/Y\le(12+\sqrt{32})/7<18/7\), so
\(4^h<N_h<8\cdot4^h\). If two heights differ by at least 2
the bounds separate them. For adjacent heights, equality would imply
\((X_{h+1}-X_h)(X_{h+1}+X_h)=3\cdot2^{2h+3}\).
One factor has 2-adic valuation 1 and the other would be at least
\(2^{2h+2}\) in magnitude, larger than their bound \(54\cdot2^h/7\)
for \(h\ge2\). At the first tested height the input has a factor
6,337. At every subsequent height the lower bound exceeds
\(10^{100000000}\), certified with real intervals.

## Solving one small equation per trial prime

For a prime \(q\equiv1,7\bmod48,\ q>7\), work in the two-dimensional
algebra over \(\mathbf F_q\) given by \(s^2=-7\). Conjugation negates
\(s\). The norm-one group is cyclic of order \(q-(-7/q)\), either
the multiplicative group of the base field in the split case or the
kernel of the quadratic field norm. Put
\[
 W=\lambda^2/2=(-3+s)/4,\quad Z=W^h .
\]
Then \(N_h=0\bmod q\) exactly when, for one of \(t^2=2\bmod q\),
\[
 \lambda^3 Z^2+(12-14t)Z+\bar\lambda^3=0.
\]
Solving gives four possible targets
\[
 Z=\frac{-6+7t+t(t-1)b s}{\lambda^3},\qquad
 t^2=2,\quad b^2=-3 .
\]
Each has norm one by substitution. Compute the order \(m\) of \(W\)
by removing prime factors from the group order. A target lies in
the generated subgroup exactly when \(Z^m=1\). A baby-step giant-step
lookup gives the corresponding single residue of \(h\bmod m\).
At \(q=7\), the scalar recurrence and \(2^3=1\bmod7\) give period
21 for \((X_h,X_{h+1},2^h)\) from the initial state. The forbidden
heights are exactly \(0,1,3,4\bmod7\).

The independent count writes \(Z=a+b s\) and solves
\[
 7b=14t-12+5a,\qquad
 32a^2+10(14t-12)a+(14t-12)^2-7=0 .
\]
For \(z\) of norm one, the scalar trace \(z^m+z^{-m}\) is 2
precisely when \(z^m=1\). The algebra is reduced because \(q>7\).
The checker uses the trace recurrence alone to verify the period,
its minimality and the number of valid roots for each prime.
The original four-coordinate matrix confirms every listed solution.

| Progressions per prime | Number of primes |
|---:|---:|
| 0 | 2,686 |
| 2 | 1,534 |
| 4 | 5,994 |

There are 27,044 forbidden progressions from the 10,214 eligible
primes. An exact primorial gcd check of the first eight survivors
through 65,536 was clear. Direct evaluation and gcds through the
full bound agreed at each of the 1,490 heights 11 through 1,500.
The first 110 of those heights contained seven primes by FLINT.
[Scan and bitmap hash](sieve.json) · [Independent checks](check.json)

## Scale of the remaining search

Let \(\alpha=\prod_{q\le2^{20}}(1-1/q)\) over primes. Giving each
survivor the heuristic weight \(1/(\alpha\log N_h)\), and treating
successes as an independent Poisson process, the sum over the full
batch is about 1.486. The corresponding modeled chance of a prime
somewhere in the batch is about 77%. Counting actual survivors in
blocks of 65,536 consecutive heights and using the size bounds at
each end puts the first cumulative weight \(\log 2\) between tests
7,442,832 and 7,452,142 in height order. The one-year budget
would allow about 4.24 seconds per checked survivor. The density
and independence assumptions beyond the cutoff are unverified.
The sieve alone does not supply those checks or a proof.

Replay from this directory with Python FLINT. The checker calls
the sieve and checks its saved output before doing the independent work.

~~~sh
nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B check.py
~~~
