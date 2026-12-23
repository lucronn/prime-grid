# Can a norm pattern safely eliminate prime candidates?

The small-divisor screen proves compositeness. The two-frequency norm conditions rule out specific certificates. Using those conditions as a prime filter would have discarded **491 of 623 proven primes** in a fresh reduced sample. For a structured progression of 100,000,001-digit integers, 28 polynomial checks also rule out the proposed high-amplitude certificate for every exponent. [Replay](grid_pell_normbands.py)

## Check with a known answer at every position

Take \(s=148,\ u=1+10i,\ 0\le i<65536\), and
\[
 b=2^su,\quad N=1-44b^2+21296b^6,\quad
 m=2s-1,\quad R=2^m,\quad L=R/2,\quad h=11u^2,\quad
 \kappa=h((4Rh)^2-1),\quad N=1+8R\kappa .
\]
Here \(m\) has the same residue modulo 12 as on the original grid. Every label satisfies \(12(8h)^6<R\), so the [base-five proof](grid_pell_six.md) applies. I screened through \(2^{16}\) and classified every survivor by the exact test \(5^{(N-1)/2}\equiv-1\bmod N\).

The rule under test keeps a label if \(d=h\bmod16\) and \(\kappa\equiv-d\bmod d^2\) for \(d=3\) or 11. These are necessary conditions for the [original norm formula](grid_pell_normlift.md) with \(1<j<L/2\).

| After screening | Composite | Prime | Total | Prime fraction |
|---|---:|---:|---:|---:|
| Passes the rule | 4,408 | 132 | 4,540 | 2.91% |
| Fails the rule | 17,389 | 491 | 17,880 | 2.75% |
| All | 21,797 | 623 | 22,420 | 2.78% |

An independent check formed the polynomial directly in i modulo each prime through 65,536 and struck its roots. It classified the survivors using \(A=22(2^{148}u)^2,\ N=2(A^3-A)+1\). After a probable-prime screen, it proved all 623 positives by the Euler equality with a base of Jacobi symbol −1, trying bases from 7 upward. Only 7 and 10 were needed. The order argument in the base-five proof applies to either witness. Counting with the explicit residue classes of u modulo 8, 9 and 11 reproduced all four cells.

A uniform selection without replacement of 4,540 survivors has mean 126.16 primes. The observed 132 is +0.59 reference standard deviations using the hypergeometric variance. The comparison measures the size of the difference against random selection in this sample. It gives no evidence of a large ranking advantage. There is also a reason to expect similar rates. The rule depends only on residues modulo \(16\cdot9\cdot11\). Primes dividing this modulus never strike, and conditioning on any one of these classes preserves the six-root counts at every striking prime by invertibility of the new step.

At \(u=831\) and \(2011\) both FLINT and Python modular powering verified the Euler equality. Both labels fail \(\kappa\equiv-d\bmod d^2\) for **each** of 3 and 11, so even extending those two formulas to all integer exponents misses these primes.

On the original grid of \(s=55365436,\ u=1000000001+10i,\ 0\le i<2^{25}\), the lower-half rule admits 928,674 survivors for \(d=3\) and 759,532 for \(d=11\). The two counts are disjoint. Among all 8,357,520 survivors, **6,669,314** thus fail this particular rule. All 8,357,520 remain unresolved by the screen.

## New progression and computational cost

Put \(B=7382062,\ X=2^B,\ s=(13B+2)/2=47983404,\ u=Y=X+c\). This gives \(m=95966807,\ L=X^{13}\). Assume
\[
 27\le c<2^{70852},\qquad Y\equiv1\bmod10,\qquad \gcd(Y,210)=1 .
\]
The leading term of N is \(2^{45B+10}11^3(1+c/X)^6\). Its decimal logarithm is 100000000.26778382786 to the stated precision. The omitted terms alter it by less than \(2^{-90}\). Each label has **100,000,001 digits**, and \(12(8h)^6<R\) follows from \(12B+58<m\). Both the base-five test and the [general rational norm criterion](grid_pell_normlift.md) apply.

The replay constructs \(c=c_0+Wi,\ 0\le i<2^{25}\), with \(0\le c_0<W\). W uses all primes through 7,000 and every further prime of the form \(x^2+11y^2\) through \(2^{18}\), replacing 3 by 81. The 4,561 coprime moduli give a 70,827-bit step and a largest offset of 70,852 bits. Set \(Y=1\bmod 2,5,\ Y=22\bmod81,\ Y=2\bmod11\). At each other modulus choose the first positive residue avoiding zero in both N and \(\kappa\).

The [viewer](<../../../../../../Explore Prime Grid.html>) supplied 295,947 trial primes through \(2^{22}\). A byte sieve checked the list. The six-root calculation agreed with an independent direct sextic-root calculation of the new survivor mask.

| Grid | Candidates | Proven composite through \(2^{22}\) | Unresolved | Modeled chance of at least one prime |
|---|---:|---:|---:|---:|
| Original | 33,554,432 | 25,196,912 | 8,357,520 | 62.69% |
| New progression | 33,554,432 | 6,091,648 | 27,462,784 | 96.08% |

New mask SHA-256, one byte per position with 1 for unresolved

~~~text
c7ccf911bef6d25b6ecfb8033fe13d4fbe85a2cd0cc125ed51ebd242708e5b98
~~~

The chance column assumes independent trials and the [Bateman–Horn estimate](grid_pell_six.md). The additional fixed residues remove all strikes through \(2^{18}\) before the scan. The progression's modeled prime density and its survival fraction both increase by the reciprocal of the product of \(1-6/p\) over the pinned striking primes. These factors cancel for a screened candidate. Both pools give approximately **one prime per 8,476,423 survivors** in the model. The prime counts of the two fixed sets are unknown.

For a modeled 50% chance, 5,875,409 tests require an average of **5.37 seconds per completed test** over 365 days. This is a throughput target. The [power ladder](grid_pell_jump.md) has \(6s+3=287900427\) shift squarings on the new grid, but h now has \(2B+4\) bits. Three ordinary binary powers by h add \(3(2B+3)=44292381\) squarings, bringing the total to 332,192,808 plus multiplications. The [110,663 T4-year projection](grid_parallel_sqjointgoldsanity.md) used a different Mersenne benchmark. Full-size Pell throughput is unmeasured.

## Necessary conditions on the formula

For a primitive R-th root \(\zeta\) set \(T_j=\zeta^j+\zeta^{-j},\ U=1+T_1,\ V=T_j/U\) and
\[
 Z_d(j)=\operatorname{Norm}_{\mathbf Q(T_1)/\mathbf Q}(1+16dV).
\]
U is a unit of norm −1. Since \(Z_d(j)=1\bmod16\), an absolute match to N requires \(Z_d(j)=N\). By symmetry reduce to \(0\le j\le L\). Reflection \(j\mapsto L-j\) negates \(T_j\).

Write \(M_n\) for the normalized trace of \(V^n\), the constant coefficient modulo \(z^L+1\). In this ring the coefficients \(a_i\) of \(U^{-1}\) repeat \((-1,1,0)\) for \(0\le i<L\), as multiplication verifies. Thus \(M_1=2a_j\) for \(j<L\), and \(M_1(L)=2\). The second moment is even. Indeed the constant coefficient of the square modulo two gets contributions only from the constant and middle coefficients of V. The first is even and inversion symmetry makes the middle one zero.

The [logarithm expansion](grid_pell_normlift.md) gives
\[
 \frac{Z_d(j)-1}{8R}\equiv dM_1/2-4d^2M_2\pmod {16}.
\]
The higher log terms have valuation at least \(4n-5-\nu_2(n)\) for \(n\ge3\), and the nonlinear terms from exponentiating vanish at this precision. For odd d the ordinary norm expansion also gives
\[
 \frac{Z_d(j)-1}{8R}\equiv dM_1/2\pmod {d^2},
\]
since \(8R\) is invertible there. In particular even d cannot work. For \(d=3,11,h\), matching \(\kappa\equiv5\bmod8\) forces \(M_1=-2\), hence \(j=3x\).

For \(j=3x\) the exact second moment is
\[
 M_2=\begin{cases}
 (8L+4)/3-4x & j<L/2,\\
 (10L+2)/3-8x & j>L/2.
 \end{cases}
\]
To see this, extend \(a_{i+L}=-a_i\) and sum \(g_r=\sum_{i=0}^{L-1} a_i a_{i-r}\). Splitting at \(i=r\) gives \(g_r=(2L-r+1)/3\) for \(r=0\bmod3\) and \(g_r=(2r-L)/3\) for \(r=2\bmod3\), with \(0\le r\le L\). Use \(M_2=2g_0+2g_r\) for \(r=2j\) below half and \(r=2L-2j\) above. The midpoint has \(T_j=0\). Below half, \(4\mid M_2\), giving \(h=d\bmod16\). On the original grid the odd congruence then requires \(u=\pm1\bmod9\) for \(d=3\) or \(u=\pm1\bmod11\) for \(d=11\).

For the new progression the replay verifies \(\kappa=18\bmod81,\ \kappa=77\bmod121\), and every other prime through 7,000 is coprime to \(\kappa\). If d is supported on those small primes, a match forces \(d\mid\kappa\) and \(\kappa/d=\pm1\bmod |d|\). Thus each prime of d occurs with its full valuation in \(\kappa\). Reflection leaves only \(d=1,9,11,99\) to check. The first fails modulo eight. The three other quotients give 2 modulo 9, 7 modulo 11 and 2 modulo 11 respectively. None works.

## Excluding the high-amplitude formula for every exponent

For \(d=ah,\ 0<|a|<Y^2-1\), divide the odd congruence by h and reduce modulo \(Y^2\). It gives \(-1=a M_1/2\bmod Y^2\), forcing \(a=\pm1\). Reflection reduces this to \(d=h\).

Let \(e_n\) be the elementary symmetric functions of the \(R/4\) conjugates of V. Use
\[
 e_0=1,\qquad e_n=\frac R{4n}\sum_{k=1}^n(-1)^{k-1}M_k e_{n-k},\qquad
 Z_h=\sum_n(16h)^ne_n .
\]
Divide \(Z_h-N\) by \(128Rh^2\). Its constant term in h equals \(x-(L+2)/6\) below half and \(2x-(2L+1)/6\) above. Thus equality requires \(4j=2L+\delta\bmod Y^2\), with \(\delta=4,1\) respectively.

Suppose \(e=qj-tL\) has \(|e|\le18,\ 1\le q\le9\). Then \(0\le t\le q\) and \(L=(Y-c)^{13}\) gives
\[
 4e=(4t-2q)c^{13}+q\delta\bmod Y .
\]
The magnitude of the difference is below Y by the bound on c. Equality in the integers is impossible for \(2t\ne q\) since \(c\ge27\). Otherwise \(j=L/2+\delta/4\), either on the wrong side or nonintegral. This removes all boundary cases including the endpoints.

Between successive reduced fractions of denominator at most nine in \([0,1]\), after removing the boundary cases, the ceilings of \((n+a+(n-2k)j)/L\) are constant for \(n\le9,\ 0\le a,k\le n\). The replay uses the [exact constant-term formula](grid_pell_normlift.md#exact-reduction-to-short-polynomials), retaining L in every polynomial. Each \(M_n\) has total degree at most \(n-1\) in \(x,L\). The replay checked all nine moments by direct negacyclic multiplication at \(L=4096\) in each of the 28 intervals.

Use the Newton recurrence through \(n=9\), dividing the upper branch by two so that its initial slope is one. Terms from \(n=10\) onward vanish modulo \(Y^{16}\) because they contain \(h^8\) after division and \(128R\) is a unit there. All remaining denominators have prime divisors in \(\{2,3,5,7\}\). The unit slope gives a unique solution modulo \(Y^{16}\) by iteration in powers of h. Forward substitution verifies the result through degree seven in h. Substituting \(h=11Y^2,\ L=(Y-c)^{13}\) gives
\[
 x=\sum_{i=0}^{15}W_i(c)Y^i\bmod Y^{16}.
\]
The common denominator D is 4,592,700, each rational numerator has at most 91 bits, and each polynomial has degree at most 104. Hence \(|DW_i(c)|<2^{23+91+104\cdot70852+7}=2^{7368729}<Y/32\). Since \(0\le x<L<Y^{13}\), the cleared congruence is an integer equality by magnitude. A nonzero coefficient in position 15 or 14 would dominate all lower terms and \(Dx\). Both must vanish. In each interval the two polynomials have degrees 104 and 103 and gcd one over the rationals. They have no common root.

This rules out the specified formulas even if a label is prime. The general rational norm criterion allows other elements of the field.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_pell_normbands.py
~~~
