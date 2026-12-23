# A 25-bit prime count on the denominator grid

One nearest-integer residue gives the exact prime count on any selection
of the [20,657,534 screened positions](grid_parallel_pellfirst.md). A
degree-five polynomial suffices, and degree four fails for the termwise
counting rule below. The [replay](grid_parallel_pellmoment.py) checked
the decoder on 1,911 reduced positions and evaluated the complete
Bernoulli expression on five tiny selections. Computing the required
rounding at prize size remains open.

## A sum without the product of the labels

Use \(s=125436326,\ b=206756550,\ A=2^s(1+2^b)\). Each selected
denominator \(a=rc<2^{64}\) divides A. Set \(N_a=1+A/a\). With
\(n\) selected cells and ordinary Bernoulli numbers \(B_j\), put
\[
 F=(B_{A/2}-B_A)\left(n-\sum_a(A+a)^A\right).
\]
Then \(F-\sum_{N_a\ {\rm prime}}1/N_a\) is an integer. Indeed,
von Staudt–Clausen gives the first factor modulo one as a sum of
\(1/p\) over primes with \(p-1\mid A,\ p-1\nmid A/2\). Thus
\(p\equiv1\bmod 2^s\) and \(p>a\). By Fermat's theorem the second
factor counts the cells with \(p\mid A+a=aN_a\) modulo p. The
[split exclusion](grid_parallel_pellfirst.md#why-one-test-gives-every-prime)
forces \(p=N_a\). Every prime label qualifies because a is odd.

For a rectangle the coefficient of \(X^{A-j}\) in
\(\sum_{r,c}(X+rc)^A\) is
\(\binom Aj(\sum_r r^j)(\sum_c c^j)\). A mask requires the sum over
its selected pairs. Direct low-degree truncation in a fails even on a
single prime label \(p=N_a\). Through degree \(h<A\) the sum at
\(X=A\) reduces modulo p to
\[
 A^A\sum_{j=0}^h(-1)^j\binom Aj\equiv(-1)^h\binom{A-1}h .
\]
Since \(A-1=(a-1)p+(p-a-1)\), the first zero occurs at \(h=p-a\)
by Lucas's binomial theorem. At prize size this exceeds
\(2^{332192812}-2^{64}\). The bound concerns this direct expansion.

## The degree-five weight

All a equal five modulo twelve. Modulo seven the factors of a
are units since each is one modulo four and prime. Also \(A=1\bmod7\),
so the sieve removes \(a=6\bmod7\). Set
\(m_0=2^{12}3^6,\ m=7m_0=20901888\). Construct T separately modulo
\(m_0\) and seven using the respective sets
\(J=\{5,17,29,41,53\}\) and \(J=\{1,2,3,4,5\}\). Put
\[
 L(X)=\prod_{j\in J}(X+j),\qquad
 T(X)=(X-A)\frac{L(X)-L(0)}{X}\,L(0)^{-1}.
\]
The quotient is a polynomial and each constant is invertible in its
ring. For the first set \(12^5\cdot5!\mid L(-a)\) by the product of
five consecutive integers. For the second set \(7\mid L(-a)\).
Combining coefficients modulo m and taking least nonnegative lifts
gives, in ascending order,
\[
 (7622656,2760233,6818154,11637010,3913861,13796021).
\]
Thus \(m\mid T(A)\). The integer polynomial
\[
 P(x)=x\frac{T(A)-T(-x)}{A+x}
\]
reduces in each ring to \(1-L(-x)/L(0)\), so every selected a gives
\(P(a)=1\bmod m\). The division is exact before reduction. Now
\(T(A)/N_a=P(a)+T(-a)/N_a\). The total absolute correction is below
\(2^{25+348-332192812}=2^{-332192439}\), since
\(|T(-a)|<2^{348}\). The integral part of \(F-\sum 1/N_a\) contributes
a multiple of m. Hence the least nonnegative residue
\[
 \boxed{\ \left\lfloor T(A)F+\tfrac12\right\rfloor\bmod m\ }
\]
is the exact count, since \(n<m\). The 25 bits describe the output.
The power sum and Bernoulli values are still required in this expression.

## Minimal degree for this rule

Require \(P\in\mathbb Z[x]\), \(P(0)=0\), and \(P(a)=1\bmod M\)
at every screened denominator. For any \(d+1\) of them in a set U,
interpolate \(P-1\) at zero when \(\deg P\le d\). Clearing the
Lagrange denominators gives
\[
 M\mid D(U)=\mathop{\rm lcm}_{a\in U}\prod_{c\in U,\ c\ne a}|a-c|
\]
because \(P(0)-1=-1\). Also M is coprime to every a. The replay
checks that 29, 65, 185, 1517, 6437, 20021, 31697 and 25937 belong to
the board and pass both the 4,096 sieve and the extra numerator primes.

| Degree d | GCD of D over all such subsets of the eight | Bound after coprimality |
|---:|---:|---:|
| 4 | 2,488,320 | 497,664 |
| 5 | 78,800,117,760 | 41,803,776 |

Only degree five or higher can cover the whole count range in one
residue by this rule. Replacing \(2^{12}\) by \(2^{13}\) in the
construction attains the degree-five bound.

## Checks

For each reduced grid the replay takes squarefree products below
\(2^{40}\) of the eligible primes through 4,096, keeps \(a=2\bmod3\)
and excludes \(a=-A\bmod7\). It uses the appropriate five nonzero
residues modulo seven. FLINT supplies the prime labels for the
reciprocal sum. Every individual weight and error bound is also checked.

| b | s | Labels | FLINT primes | Decoded |
|---:|---:|---:|---:|---:|
| 330 | 186 | 143 | 0 | 0 |
| 630 | 320 | 1,266 | 12 | 12 |
| 450 | 250 | 326 | 2 | 2 |
| 210 | 112 | 176 | 2 | 2 |

At \((b,s)=(6,8),(2,6),(2,8)\) the replay evaluates F exactly.
For these small tests \(12\mid A+4\) and
\((A+4)/N_a=a+(4-a)/N_a\). The summed correction has magnitude below
one half and \(5a=1\bmod12\). Thus \(5\lfloor(A+4)F+1/2\rfloor\bmod12\)
gives 1, 1, 2, 0 and 1 on the respective selections \((3329)\),
\((257)\), \((3329,257)\), \((65)\) and \((257)\). The first zero
prefix degrees in the three prime singleton tests are 3,324, 192 and 252.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellmoment.py
~~~
