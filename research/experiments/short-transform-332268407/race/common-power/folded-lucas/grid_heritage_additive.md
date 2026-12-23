# A 23-bit prime count and the cost of shifting its divisor series

The 6,292,830 surviving labels admit one exact prime count modulo \(2^{23}\). I tested the formula on 1,023 reduced selections. The proposed shortcut used a short linear recurrence in the horizontal shift of the grid. Even after substituting the full polynomial in t and summing over the actual survivor mask, the recurrence would need order **greater than \(2^{166647697}\)**. Computing just the count at shift zero remains open.

[Replay](grid_heritage_additive.py) · [Screen through \(2^{41}\)](grid_heritage_shift.md) · [Earlier Lambert construction](grid_parallel_sqlambert.md)

## The count

Use \(W=273992304024574539740328983693440\), \(D=2^{21}\), \(M=2D\), \(L=2^{41}\) and
\[
     X_t=(Wt^2)^{D/2},\qquad N_t=1+X_t^2.
\]
Let T be any nonempty selection from the screened multipliers. Use positive d whose prime divisors all exceed L, including \(d=1\). Define
\[
 u_d(x)=[d\mid N_x,\ \gcd(d,N_x/d)=1],\quad
 U_t(s)=\sum_{d\le X_t} u_d(t+s),\quad
 C(s)=\sum_{t\in T}U_t(s)^{23}\pmod {2^{23}}.
\]
The cutoff \(X_t\) stays fixed when s changes. At \(s=0\) the screen ensures that every divisor is allowed. Each prime power in \(N_t\) goes wholly to one side of a coprime split. Complementation therefore gives exactly \(2^{\omega(N_t)-1}\) unitary divisors on the lower side, since \(X_t=\lfloor\sqrt{N_t}\rfloor\). By Mihăilescu's theorem the only consecutive perfect powers greater than one are 8 and 9. Here the smaller number is a square, so \(N_t\) cannot be a proper power. Hence \(U_t(0)=1\) for a prime and is even for a composite. Raising to 23 kills the even values modulo \(2^{23}\). Thus **\(C(0)\) equals the exact prime count** as the number of labels is below the modulus.

The multiplication here is pointwise in s. For each \(a\mid\operatorname{rad}(d)\), the term \(\mu(a)[ad\mid N_x]\) in \(u_d(x)\) has an additive series
\[
 \frac{\sum_{0\le r<ad,\ N_r=0\bmod ad} z^r}{1-z^{ad}}.
\]
This already substitutes the nonlinear index \(1+W^D x^{2D}\). A shift by t rotates each numerator by \(-t\) modulo its period. The full sequence for d has period dividing \(d\operatorname{rad}(d)\). Reducing C modulo two removes the pointwise power, leaving the sum of these shifted series over the finite masks.

## Which poles survive the shifts?

Write \(X=\max_{t\in T} X_t\). Any contributing prime q satisfies \(q=1+Mj\) and \((W/q)=(-1)^j\). This follows from the order of \(Wx^2\) and the [sign test](grid_heritage_density.md). Take such a q above L satisfying
\[
 e=\lfloor\log_q X\rfloor\ge1,\qquad X/q^e<L,\qquad
 2^{q-1}\ne1\bmod q^2 .
\]
Set \(P=q^{e+1}\). A period \(d\operatorname{rad}(d)\) divisible by P requires \(q^e\mid d\). Only \(d=q^e\) can work since any additional prime factor exceeds L. Its contribution is
\[
 [q^e\mid N_x]-[q^{e+1}\mid N_x].
\]
Only the second term can have a pole at a primitive P-th root \(\zeta\) over \(\overline{\mathbf F}_2\). The denominator \(1-z^P\) has simple roots since P is odd. Write R for the roots \(r\bmod P\) of \(N_r=0\bmod P\). At \(\zeta\) the combined numerator factors as
\[
   \left(\sum_{r\in R}\zeta^r\right)
   \left(\sum_{\substack{t\in T\\X_t\ge q^e}}\zeta^{-t}\right).
\]

Both factors are nonzero. The multiplicative order of two modulo P is \(q^e\operatorname{ord}_q(2)\) by lifting the exponent and the condition at \(q^2\). Consequently \(\zeta\) has degree \(q^e\) over \(\mathbf F_2(\zeta^{q^e})\). The active sign gives M distinct roots modulo q, each with nonzero derivative and hence a unique lift to P. Their exponents are distinct modulo \(q^e\), so reducing each exponent to that range gives a nonzero polynomial of degree less than \(q^e\) over the smaller field. For the other factor, the suffix contains at least the largest t. After multiplication by the largest power \(\zeta^t\) from that suffix, its degree is at most \(2^{23}-1<q^e\).

Every primitive P-th root therefore survives as a pole. Different q give disjoint sets. An eventual monic linear recurrence over \(\mathbf Z/2^{23}\) reduces to a binary recurrence of at most the same order. Its binary generating function has denominator degree at most this order. Thus the order is at least \(\sum_q(q-1)q^e\) over any set of q satisfying the displayed conditions.

## Actual interval

The last survivor is \(t=50363415\). The first active prime above L is \(q=2199081975809\). Its Fermat quotient is 1,437,201,851,635. It gives \(e=4064572\) and the suffix \(t\ge50362791\) with 480 survivors. This one prime forces a degree above \(2^{166647649}\).

In \(2^{41}<q<2^{42}\) the replay found 36,605 primes in the progression, 18,287 active and 18,039 meeting the pole conditions. At 160-bit interval precision, summing \((q-1)\exp(e\log q-\log X)\) and restoring \(\log X\) gave
\[
 \log_2\left(\sum_q(q-1)q^e\right)
       =166647697.024575374257740\ \text{within }10^{-15}.
\]
Here \(2^{42}\) bounds the search for possible periods using small modular powers. The candidate screen used \(L=2^{41}\).

The bound applies to linear recurrences for this entire sequence of shifts. For example, direct substitution showed that the first q above divides none of the 480 corresponding \(N_t\) at shift zero. Its large pole set contributes zero there. A method exploiting only that one coefficient would need separate analysis.

## Reduced checks

Use \(N_t=1+16t^4\), \(L=2\), \(q=17\). For \(t=3,4\) the only possible active primes up to the largest lower cutoff are 17 and 41. The additive expansion agreed with direct unitary-divisor enumeration at every one of 3,958 shifts for both labels. Berlekamp–Massey gave binary recurrence degree 1,912 against an upper bound of 1,971. Its polynomial contained all 272 primitive \(17^2\)-th roots.

For \(5\le t\le14\) the prime positions were 8, 10, 12 and 14. The 23-bit count agreed with FLINT on every nonempty subset. For each subset the actual \(17^e\) indicator over its entire period gave a numerator coprime to the binary cyclotomic polynomial of order \(17^{e+1}\). There were 15 subsets at \(e=1\) and 1,008 at \(e=2\). The full replay took 0.79 CPU seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_additive.py
~~~
