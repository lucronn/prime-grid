# Can Fourier summands skip the initial square roots?

One Fourier expansion of the [primitive parity calculation](principal_orbit_sampler.md) has a quantitative limit at the prize exponent. Across a consecutive range containing over 60% of its possible even coordinates, representing each frequency by a sum of R products of functions of the low and high digits requires
\[
                         R>2^{55\,365\,456}
\]
for relative root mean square error at most one quarter across the entire table. This allows a different decomposition at every frequency. It includes the varying circular boundary, the congruence on k and the primitive gcd condition.

The result concerns approximation of the summands before adding frequencies, with the digit split defined below. Early cancellation, a direct parity calculation or a different choice of variables could bypass this representation. It places no time bound on an algorithm computing only the final sum. The calculation uses the whole multiplier range before trial division. [Numerical and integer checks](principal_orbit_fourier.py)

## The summands

Put \(m=332192807,\ K=3\cdot2^{26}-1,\ T=1+K2^m,\ Q=2^{m-4}\). Seek primitive positive points \(x^2+y^2=1+k2^m\) with x odd, \(k=2\bmod3,\ 0<k\le K\). Each candidate's count modulo two indicates primality by the [Gaussian factorization proof](principal_orbit_sampler.md). This expansion sums the counts across labels. Recovering an individual label would require retaining the multiplier or using further restrictions.

Take \(y=4t,\ 3\nmid t\). Since \(x^2=1\bmod16\), choose the unique sign of x with \(x=1\bmod8\) and write \(x=1-8v\). The norm congruence becomes
\[
     v=f(t)\bmod Q,\qquad f(t)=t^2+4f(t)^2\bmod Q.
\]
Iteration from zero gains at least two bits at every step, giving a unique solution. Use the sets
\[
 W_t=\{v\in\mathbb Z:(1-8v)^2+16t^2\le T,\ v\ne2\bmod3\},\quad
 U_t=\{v\in W_t:\gcd(1-8v,t)=1\}.
\]
Excluding that residue ensures \(3\nmid x\), which gives \(k=2\bmod3\) when m is odd. With \(\zeta=\exp(2\pi i/Q)\) define
\[
 A_d(t)=\sum_{v\in W_t}\zeta^{d(f(t)-v)},\qquad
 C_d(t)=\sum_{v\in U_t}\zeta^{d(f(t)-v)} .
\]
Averaging C over \(0\le d<Q\) gives the number of primitive hits at t.

## The digit split

Put
\[
 L=55\,365\,470,\quad a=L+3,\quad c=2L+3,\quad p=c+L=166\,096\,413,
 \qquad n=2^L,\quad B=2^p,\quad H=8B.
\]
Then \(m=2p-19,\ 383B^2<T<384B^2\). For either \(q=1,2\) consider the table
\[
 t=q+3(i+2^c j),\qquad 0\le i<2^c,\quad 0\le j<n .
\]
The two tables contain the first B positions in each allowed residue class. Their union covers over 60% of all t in the disk since \(4t\le\sqrt T<20B\). In this range \(4t<12B\), so \(\sqrt{T-16t^2}>15B\). The underlying integer interval for v in \(W_t\) has between \(15B/4-1\) and \(5B+1\) integers, and \(|v|<3B\). After the congruence restriction,
\[
                        H/4\le |W_t|\le H .
\]

Fix q and suppose \(D_d(i,j)\) has matrix rank at most R for each d and
\[
      \sum_d\|D_d-C_d\|_F^2\le\frac1{16}\sum_d\|C_d\|_F^2 .
\]
A formula with R separable terms, each a function of i times a function of j, satisfies the rank restriction. The argument works for each q and also for the combined error of the two tables.

## Exact cancellation of mixed terms

Partition rows by their residue modulo \(2^a\), giving square blocks of n rows and n columns since \(c-a=L\). In a block write \(i=b+2^a h\) for fixed b. For distinct \(h,h'\) and distinct \(j,j'\), the mixed difference
\[
 \Delta=f(t_{hj})-f(t_{h'j})-f(t_{hj'})+f(t_{h'j'})
\]
has precisely
\[
 \nu_2(\Delta)=1+a+c+\nu_2(h-h')+\nu_2(j-j').
\]
Indeed the fixed point iteration expresses f modulo Q as \(t^2+4P(t)\) for an integer polynomial P. A mixed difference of P with steps s and u is divisible by \(su\), while the difference of the square is \(2su\). The valuation ranges from \(p+4\) through \(p+4+2(L-1)\), below \(\log_2 Q\). Thus the distance of \(\Delta\) from the nearest multiple of Q is at least \(16B\).

Use the positive frequency weight
\[
               g_d=1+H^2|1-\zeta^{3d}|^2 .
\]
It has Fourier support at \(0,\pm3\). Consequently the sum over d of
\[
 g_d A_d(h,j)\overline{A_d(h',j)}\overline{A_d(h,j')}A_d(h',j')
\]
is zero. Upon expansion the exponent is \(\Delta\) plus four signed v values and a shift of at most three, with total perturbation below \(12B+3<16B\).

## From cancellation to rank

For a single entry, \(|A_d|\le H\) and \(|(1-\zeta^{3d})A_d|\le4\) by telescoping the two progressions of step three. Orthogonality gives \(\sum_d |A_d|^2=Q|W_t|\). Hence
\[
                    \sum_d g_d |A_d|^4\le 17QH^3 .
\]
In a square block, expand \(\sum_d g_d\|A_d A_d^*\|_F^2\). Only terms with equal rows or equal columns remain, at most \(2n^3\). Each sums to at most \(17QH^3\) by Cauchy–Schwarz. Also
\[
 \sum_d g_d^{-1}\le 1+2\int_0^\infty\frac{dx}{1+(4Hx/Q)^2}
                =1+\frac{\pi Q}{4H}<\frac QH .
\]
Here multiplication by three permutes the residues and \(2\sin(\pi x/Q)\ge4x/Q\) for \(0\le x\le Q/2\).

For any rank-R approximation, the energy it can capture on a block is at most the sum over d of the largest R squared singular values. The latter is at most
\[
 \sqrt R\sum_d\|A_d A_d^*\|_F
 \le \sqrt{34R}\, QHn^{3/2}.
\]
Total squared norm on a block is at least \(QHn^2/4\). Adding over blocks preserves the bound on the fraction captured, \(4\sqrt{34R/n}\), since restriction to a block never raises rank. Thus on the whole table
\[
             \frac{\|D-A\|^2}{\|A\|^2}\ge1-4\sqrt{34R/n},
\]
where the norms combine all entries and frequencies.

## Restoring primitivity

By orthogonality, the fraction of energy \(\rho=\|C\|^2/\|A\|^2\) equals the fraction of pairs \((t,v)\) retained, and \(\|A-C\|^2=(1-\rho)\|A\|^2\). A removed pair has a common prime divisor \(r\ge5\) of t and \(1-8v\). There are at most \(B/r+1\) choices of t in the given residue class, and \(6B/r+1\) choices of v by \(|v|<3B\). The number removed for each q is bounded above by
\[
 \sum_{5\le r\le20B,\ r\ {\rm odd}} (B/r+1)(6B/r+1)
 \le \frac{42}{50} B^2+7B(1+\log(20B))+20B < B^2 .
\]
The enlarged sum over odd integers uses \(\sum_{r\ge5,\ r\ {\rm odd}}r^{-2}\le1/25+1/10\). There are at least \(2B^2\) pairs. Thus \(\rho>1/2\). The assumed approximation gives
\[
   \|D-A\|/\|A\|\le\sqrt{1-\rho}+\sqrt{\rho}/4\le5/(4\sqrt2).
\]
Combining the two error inequalities yields
\[
   R\ge\frac{49}{32^2\cdot16\cdot34}n>2^{L-14}.
\]

## Checks

The [replay](principal_orbit_fourier.py) tested 256,837 exact mixed differences across five smaller sizes. At \(m=17,\ K=11\), it computed every one of 8,192 frequencies in 32 blocks, checked the weighted fourth moment against just its diagonal terms, and measured maximum absolute mixed residual divided by the sum of term magnitudes below \(1.62\cdot10^{-14}\). It retained 21,623 of 23,735 pairs before enforcing the congruence modulo Q. These numerical controls test the identities at smaller sizes. The bound at the target follows from the integer inequalities above.

On three complete small disks, direct enumeration using odd x and an integer square test reproduced all 78 primitive points at 52 labels. Parities agreed with independent base-three Proth testing, including all six primes. The replay took 0.32 user CPU seconds and about 41 MB resident memory on one low-priority thread using Python 3.12 and NumPy 2.5.5.
