# A degree-eight test for the third CM level

## Protocol before counting reduced passes

Test whether the two congruences
\[
         z^2=2,\qquad t^8-396t^4-4=0\pmod n
\]
detect composites inside the [twelve-sign groups](proth_diffusion_fareyboxwalk.md).
For \(n=1+58(2^u s)^2,\ s=3073+6i\), use 4,096 consecutive
indices per block, starting at 0 for \(u=18\) and at 72,233 for
\(u=23\). Sieve through 257 and drop any zero among the twelve
signs. Assign every remaining label by base-three Proth and
check by FLINT. Use full factorizations to measure the information
available if the root-existence decisions were free. Check the
degree-eight condition by arithmetic modulo each actual prime
divisor. Compare it with the [CM chain](proth_cm58.md) and
Cornacchia reduction. Count passes through six levels as well.

Within a block, count every pair sharing the same twelve signs
with one prime and one composite. Measure the fraction of these
pairs separated at level three. This is descriptive, since pairs
can reuse a label. Require zero prime rejections and separation
of at least half the unlike pairs on both blocks to pursue a
faster decision. Compare a factorization-free polynomial
Frobenius test with the direct Proth calculation on the same
input lists. Cost is decisive even at complete separation.
[Replay](proth_cm58octic.py)

## Results

Across 5,156 screened inputs the two root decisions retained
**all 914 primes and 122 composites**. Within the old sign
groups they separated 471 of 486 unlike pairs. This establishes
an arithmetic distinction beyond those signs. The root
decisions used supplied factorizations. The separate test we
could run directly took 11.2 times the CPU time of Proth.

| Block | First | Second |
|---|---:|---:|
| Bits | 66–72 | 90 |
| Eligible after sieve | 2,574 | 2,582 |
| Verified primes | 537 | 377 |
| Passing the third level | 602 | 434 |
| Precision among passes | 89.2% | 86.9% |
| Pairs separated | 271 / 282 | 200 / 204 |
| Separation | 96.10% | 98.04% |

Neither block had a zero among the starting twelve signs.
The number of passes at each depth is below. Each prime in
these blocks passes through level six.

| Level \(k\) | First | Second |
|---:|---:|---:|
| 0 | 1,274 | 1,119 |
| 1 | 861 | 682 |
| 2 | 678 | 488 |
| 3 | 602 | 434 |
| 4 | 571 | 406 |
| 5 | 549 | 387 |
| 6 | 542 | 383 |

One composite at \(u=23\), index 74,174, reaches level eight.
It is \(22\,801\,969\cdot35\,943\,327\,739\,471\,637\,201\).
A pass requires a final proof. These finite samples have much
higher prime rates than the prize interval.
[Conditional extrapolation and limitations](proth_cm58depth.md)

## Reducing the curve chain to a fixed octic

Let \(p\mid n\). Then \(-58\) is a square modulo \(p\) and
\(p\) avoids 2, 3, 7, 11, 13 and 29. Work first over this field.
All quantities below with nonzero norm supported on those primes
are units. Take \(z^2=2,\ D^2=58\). Having both roots is equivalent
to having \(z\) and \(\sqrt{29}=D/z\). It also gives a square
root of \(-1\). Write
\[
 \lambda=(5+D/z)/2,\quad
 A=1+99z\lambda^3=1+6930z+1287D,\quad
 V=10+130D+693z .
\]
From the [CM criterion](proth_cm58.md), the first additional
radicand after \(z\) is \(16A\). Direct expansion gives
\[
 V^2=2(5-D)^2(7+D)A,\qquad
 (10+130D)^2-2\cdot693^2=(100+13D)^2 .
\]
Thus a second step requires precisely \(R^2=7+D\).
We may choose \(x=\sqrt A=V/(z(5-D)R)\) and \(r_1=4x\).
In general the recursion satisfies
\[
          B_{j+2}=(r_{j+1}/r_j)(r_{j+1}+4r_j)^2 .
\]
This follows by eliminating \(A_j\) from the two successive
radicands. In particular \(B_2=32zx(x+z)^2\) has the square
class of \(zx\).

For nonzero elements write \(\sim\) for equality up to a square.
The identity \((V+100+13D)^2=2(110+143D)V\) gives
\[
 zx=\frac{V}{(5-D)R}
 \sim \frac{11(10+13D)}{(5-D)R}
 =-\frac{268+25D}{R}
 \sim \frac{38+5D}{R}.
\]
Here \(2\) and \(-1\) are squares and
\((268+25D)(7+D)=(38+5D)(17-D)^2\).
All cancellations are legitimate. For instance the norm of
\(100+13D\) is 198, and that of \(110+143D\) is
\(-198\cdot77^2\). Finally
\[
             (38+5D)^2/(7+D)=198+26D .
\]
Consequently a third step provides \(t^4=198+26D\), giving
the displayed octic. Conversely a root \(t\) gives
\(D=(t^4-198)/26\), \(R=(38+5D)/t^2\).
Together with \(z\) these supply the preceding roots and make
\(B_2\) a square. Every choice works by the local CM criterion.
All required roots lift to powers of \(p\) and combine by CRT.
For the octic, the two fourth-power targets have product \(-4\)
and differ by \(52D\), so they are distinct units and all roots
are simple.

Thus the two congruences hold if and only if **every prime
divisor** has form \(p=x^2+3712y^2\). The reduced replay used
the fourth-power test at the factors, actual successive square
roots modulo the whole label assembled by CRT and independently
the valuation from Cornacchia reduction. Another implementation
computed the gcd of the octic with \(X^p-X\) for all 3,300
split primes below \(2^{16}\). The octic had roots at 411,
and exactly 201 also admitted \(z\). These matched an independent
form enumeration. It also checked 3,216 individual curve branches.

## One polynomial of degree sixteen

With \(F(T)=T^8-396T^4-4\), expand \(F(X+2z)=A(X)+zB(X)\)
using \(z^2=2\). Here the polynomial names are local to this
section. The test is existence of one root of
\[
 \begin{aligned}
 A&=X^8+224X^6+4084X^4-4672X^2-21252,\\
 B&=16X^7+896X^5+4000X^3-17152X,\\
 H&=A^2-2B^2 .
 \end{aligned}
\]
Given \(z,t\) use \(X=t-2z\). Conversely no prime dividing
the label divides
\[
 |\operatorname{Res}(A,B)|=
 2^{50}3^7 5^2 7^3 11\cdot23\cdot409^2 1987^2 8293^2 .
\]
Each odd prime there is inert in \(\mathbf Q(\sqrt{-58})\).
At a root \(X\), the value \(B(X)\) is therefore invertible.
Recover \(z=-A(X)/B(X)\) and \(t=X+2z\).
The alternative \(X=t-z\) has exceptional split primes 61
and 317. Exhaustion on seven small rings, including \(59^2\),
agreed on all 32 roots. On all 3,300 split primes below
\(2^{16}\), \(\gcd(H,X^p-X)\) had degree sixteen at exactly
the 201 represented primes and zero elsewhere.
[Polynomial replay](proth_cm58combine.py)

This degree is minimal for a **fixed nonconstant polynomial over
the rationals** giving this local decision on all but finitely
many split primes. The class calculation at \(f=8\) in the
[prime-sum proof](proth_cm58depth.md) gives relative density
\(1/16\) among split primes, in the logarithmically weighted
sense. Equivalently take the density on prime ideals of
\(K=\mathbf Q(\sqrt{-58})\), since inert primes have norm \(p^2\)
and bounded harmonic mass. For a polynomial of degree \(d\),
Chebotarev applied over \(K\) gives the average number of
distinct roots as the average number of fixed points of the
Galois action, away from finitely many bad reductions.
By the orbit-counting lemma this is at least one. A root
density \(1/16\) therefore forces \(d\ge16\). This argument
allows coefficients in \(K\) when the decision is required
at both orientations. It concerns uniform local decisions,
leaving finite-archive specializations open.

## A computation without factors

For prime labels every root of \(F\) is in the prime field,
so \(X^n=X\bmod(n,F)\). Since \(X\) is a unit and \(n=1\bmod4\),
putting \(T=X^4\) gives the equivalent calculation
\[
        T^{(n-1)/4}=1\bmod(n,T^2-396T-4).
\]
The norm of \(T\) is \(-4\), so this also implies
\(2^{(n-1)/2}=1\bmod n\). This power test is a different
necessary condition for prime labels. At composites its
outcome can differ from existence of a root. It retained
precisely the primes on both blocks. A direct octic powering
cross-check agreed at every pass and every seventeenth case.
The generic multiplication chain for the quadratic power starts
at exponent one and needs at least \(332\,192\,805\)
multiplications at the prize exponent just by doubling the
largest exponent. This counts ordinary powering and permits
other methods specialized to the quotient.

| CPU milliseconds | First | Second |
|---|---:|---:|
| Base-three Proth | 4.853 | 6.362 |
| Quadratic power | 56.603 | 69.190 |
| Full factorization | 1,341.261 | 4,631.044 |
| Local tests with supplied factors | 138.766 | 125.752 |

The primary nice-19 single-thread M4 replay used 6.560524
internal CPU seconds, 7.15 elapsed and 66,404,352 peak resident
bytes. The degree-sixteen replay used 0.409492 internal CPU
seconds, 0.49 elapsed and 27,705,344 peak resident bytes.
Independent checks and development were additional. GPU and
Colab use was zero.

SHA-256 of the protocol through the replay link with final
newline, the main program, then the two lists of minimum
local depths plus one as bytes in survivor order follow.

~~~text
e99a4e412bcc90f768b6dc4e4ae42af66e154832e90ca66a5972727e20f38c96
5dc8aa9a87066a37c1c45c95d10c4e8ac1e1504a7abc73266fc3344e6f799712
8346a4b9fe72aebd884ae3f38588a041b3b3db5e52b0d88e93d0f0f100d368e0
e9a061c94263ee243414d1a8df332b6288250da37690d4e61616904c1df1f19c
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58octic.py
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58combine.py
~~~
