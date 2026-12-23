# Two binary prime grids and a faster repeated square

At **332,192,839 bits**, the specialized square and reduction took **0.837 and 0.858 CPU seconds** in two paired trials. Directly squaring and taking a GMP remainder took 4.245 and 4.322 seconds. For an entire 24,535-bit Euler exponent the specialized chain took 0.352 seconds against 0.797 for GMP modular exponentiation. The large trials measure individual arithmetic steps. A complete prize-size test still calls for **332,192,809 squarings** after setup.

The two grids have 7,872,924 and 6,661,680 survivors of a screen through \(2^{26}\). Primality at full size remains open. Both grids have a deterministic base-three test, with a shorter independent check if a witness is supplied. [Sieve and polynomial checks](grid_parallel_pellbinary.py) · [Sparse arithmetic and benchmarks](grid_parallel_pellfast.py) · [Previous pooled test](grid_parallel_pellpool.md)

## Full-size screen

Use \(h=6i+5\) for \(0\le i<2^{26}\), and \(N_h=1+hA\). The step A is fixed within each grid.

* For the diagonal grid set \(m=13841367,\ r=2^m,\ t=r^2\). Extend the [polynomial](grid_parallel_pelldiagonal.md#a-power-of-five-in-the-order) to even t by taking \(4A=t^4(t^4D+E)\), where \(D=9t^4+216t^3+1902t^2+6744t+5009\) and \(E=-12288t^3+3068t^2+1360t-516\). Here \(v_2(A)=8m\).
* For the sparse grid set \(s=110730958\) and \(A=2^{3s-64}+2^s=2^{332192810}+2^{110730958}\). The 64-bit offset leaves room for three exact cancellations in a repeated square and gives the valuation contradiction below.

In both cases \(A=2\bmod3\) and \(N_h=5\bmod12\). For each prime \(5\le p\le2^{26}\) with \(p\nmid A\), strike exactly the indices \(i=-(1+5A)/(6A)\bmod p\). The Python replay evaluates the diagonal using the polynomial and both original coordinates in \(2Y^2-z^2\). An independent single-thread C++ recount used \(x^2+8y^2\), the Gaussian sum of squares and Euclidean inverses. On the sparse grid the two implementations separately computed the exponents. For each grid the two packed masks had the same SHA-256 digest.

| Measurement | Diagonal | Sparse |
|---|---:|---:|
| Decimal digits | 100,000,001–100,000,009 | 100,000,001–100,000,009 |
| Prime-position incidences | 141,975,575 | 151,728,317 |
| Distinct proven composites | 59,235,940 | 60,447,184 |
| Survivors | 7,872,924 | 6,661,680 |
| First and last surviving h | 11 and 402,653,087 | 5 and 402,653,177 |
| Set bits in A | 55,365,493 | 2 |
| Squarings to check a supplied witness | 96,889,568 | 88,584,759 |

Survivors within a grid are pairwise coprime. A common prime would divide \(6(i-j)\) since every member is coprime to A. The index difference has magnitude below \(2^{26}\). The two rows also have different exact valuations of \(N_h-1\), so they cannot contain the same integer.

## Cost and decision

As a sensitivity calculation assign a survivor the reference density of ordinary integers of this size that have cleared the same prime cutoff,
\[
 \rho=\frac{\prod_{p\le2^{26}}(1-1/p)^{-1}}{332192837\log 2}
 \simeq1.3940150\cdot10^{-7}.
\]
Assuming independent outcomes gives 66.63% for the full diagonal grid and 60.49% for the sparse grid. This heuristic has no guarantee for either fixed progression. Even under these assumptions a 50% chance needs **4,972,308 tests**. A 365-day budget allows **6.342 seconds per test**, or **19.09 nanoseconds per square** before setup. Charging only one write of 332,192,812 bits per squaring at a sustained 320 GB/s would take over **6,796 years** across these tests. A combined dense modulus has the same write problem. Borrowing the [measured Mersenne rate](grid_census.md#costs-and-assumptions) for each step would yield about 350,400 T4-years. There is no GPU timing for the sparse algorithm.

The CPU timing gain applies to division and squaring on this family. It cannot be applied as a multiplier to the optimized Mersenne timings. A direct pass over either new grid exceeds the budget even in the write-only model.

## A common test and a much smaller period

For the diagonal grid let \(f=7m\). For the sparse grid put \(f=\lceil(4s-32)/5\rceil\). In each case \(F=2^f\mid A\). The two proofs below show that **one prime divisor equal to one modulo F implies primality of the whole member**. Consequently
\[
 N_h\text{ prime}\quad\Longleftrightarrow\quad
 3^{hA/2}=-1\bmod N_h.
\]
A prime has \((3/N_h)=-1\) since it is five modulo twelve. The reverse implication follows from the order of three at any prime divisor. A supplied witness \(w=3^{hA/F}\bmod N_h\) needs only \(f-1\) squarings to check \(w^{F/2}=-1\bmod N_h\), as any such witness has order F at each prime divisor.

Let \(Q\) be the product of any selected members. An unrestricted function \(z\mapsto\gcd(Q,z+1)\) has least positive period Q since it returns Q at exactly one class modulo Q. The structured function
\[
 x\longmapsto\gcd(Q,x^{F/2}+1)
\]
has least period equal to the product of just the prime members. Indeed any contributing prime divisor has the required order, so composite members contribute nothing. Each prime member has roots by cyclicity, and also nonroots. Its individual nonconstant indicator has prime period, and the gcd output reveals that indicator. Thus all these primes divide every period.

On geometric inputs \(x=3^{vA/F}\), \(v=2k+1\), let \(\delta_h\) be the order of \(-3^{A/2}\) at a prime member. Then \(\delta_h\mid h\) and
\[
 G(k)=\gcd(Q,3^{(2k+1)A/2}+1)=
 \prod_{\substack{h:\ N_h\ {\rm prime}\\ \delta_h\mid 2k+1}}N_h.
\]
The least period in k is exactly the least common multiple of the \(\delta_h\), taking one for the empty list. Each contribution peaks simultaneously at \(2k+1=\operatorname{lcm}\delta_h\). A shift by any period must preserve every contribution at that peak and all \(\delta_h\) are odd. With at most two primes, the least period is below \(2^{58}\). Given a multiple v of all the odd orders, itself odd, the product is available at a single index. The sum of its successful multipliers equals \((G(k)-1)/A\bmod A\) as an ordinary small integer since the sum is below \(2^{55}\). The short period depends on the unknown successful members. Computing even the first power or the period cheaply remains open.

The replay classified all 1,364 diagonal controls at \(m=112,113\), \(5\le h<4096\), \(h=5\bmod6\). FLINT and the order proof agreed on exactly one prime per row, at h equal to 3,473 and 3,311 respectively. In seven-member subsets including each prime, the geometric orders were 3,473 and 3,311. In a separate illustrative row at \(m=6\) outside the proof range, the orders at three primes were 395, 59 and 7 for multipliers 395, 413 and 4,025. The product formula agreed at 401 sampled inputs including the simultaneous maximum at \(v=163135\).

## Fast reduction for the sparse grid

Represent a residue x by a signed \(v=Rx\bmod N_h\) with \(|v|<N_h\), \(B=2^s,\ R=B^3>4N_h\). For an integer z set \(b=z\bmod B\) in \([0,B)\). Each cancellation is
\[
 L(z)=\frac{z-bN_h}B=\lfloor z/B\rfloor-hb-(hb)2^{2s-64}.
\]
After three cancellations \(L^3(z)=(z-cN_h)/R\) for \(0\le c<R\). For \(0\le z<N_h^2\) the result lies strictly between \(-N_h\) and \(N_h\). Thus \(L^3(v^2)\) supplies the next signed state. This specializes the [earlier three-block method](grid_record_redc.md) to a positive constant term and two shifts. It needs a single large square and three small multipliers.

Start with \(3^h R\bmod N_h\). Square \(2s-64\) times and multiply by the saved seed, normalizing to a nonnegative representative before the multiplication. Square another \(s-f\) times to reach the supplied witness. The final \(f-1\) squarings give the Euler decision. These stages use 221,461,852, 22,146,198 and 88,584,759 squares respectively. The seed, one multiplication and conversions cost extra.

| Modulus bits | Measurement | Specialized seconds | GMP seconds | Ratio |
|---:|---|---:|---:|---:|
| 24,509 | Median of 100 squares | 0.000014 | 0.000043 | 3.07 |
| 98,263 | Median of 20 squares | 0.000089 | 0.000323 | 3.63 |
| 332,192,839 | One square, first run | 0.836657 | 4.245274 | 5.07 |
| 332,192,839 | One square, repeat | 0.857821 | 4.321582 | 5.04 |
| 24,535 | Median of three complete powers | 0.351742 | 0.797247 | 2.27 |

The square trials use deterministic pseudorandom residues, identical across replays. The reference is x squared followed by the GMP remainder, with an independent rescaling check outside the timing. The complete-power reference is GMP powmod. The specialized complete power includes seed generation, conversions and witness extraction. Both full-size timings use the last surviving \(h=402653177\). The control set deliberately includes one prime for each of \(s=820,828,1032\), their two neighbors and 16 small multipliers per row. On all 57 cases the full chains, extracted witnesses, direct powering and FLINT agreed. The prime multipliers were 2,543, 4,193 and 881.

## Sparse order proof

Suppose s is even, \(s\ge800,\ s\ne2\bmod3,\ 0<h<2^{29},\ h=5\bmod6\). Define
\[
 f=\lceil(4s-32)/5\rceil,\quad a=s-f,\quad e=5f-4s+64,\quad
 F=2^f,\quad U=h2^{3a-64},\quad V=h2^a .
\]
Then \(a\ge160,\ 32\le e\le36,\ F=2^{4a+e-64}\), and \(N_h=1+VF+UF^3\). If a prime divisor is one modulo F and \(N_h\) is composite, the complementary divisor is also one modulo F. Write the split as \((1+Fu)(1+Fv)\) with \(1\le u\le v\). For an integer j,
\[
 u+v=V+jF,\qquad uv=UF-j.
\]
Since \(V<F\), j is nonnegative. Zero would require \(V^2\ge4UF\), impossible. The inequality \(u+v\le uv+1\) gives \(j\le U\). As \(v>jF/2\), we have \(u<2U/j\).

Set \(k=ju-U\). Then \(Fk=u^2-Vu-j\ge -V^2/4-U>-F\), so \(k\ge0\). At zero the rational \(d=u/2^a\) would satisfy \(d^2(d-h)=h/2^{64}\). The negative valuation on the right forces \(v_2(d)<0\), hence the left valuation would be \(3v_2(d)\), which cannot equal \(-64\).

For \(k\ge1\), \(u>\sqrt F\). Introduce
\[
 C=U^2/F=h^2 2^{2a-64-e},\quad D=UV/F=h^2/2^e,\quad
 G=2U^3/F^2=h^3 2^{a-63-2e},\quad \ell=j^2k-C+Dj.
\]
Here C and G are integers. Substitution gives
\[
 F\ell=k(2U+k-Vj)-j^3,\qquad
 F(j^2\ell-G)=2U(\ell-Dj)+j^2k^2-Vj^3k-j^5.
\]
The script verifies these polynomial identities including the residual of the original product equation.

From \(U<2^{3a-35}, V<2^{a+29}\) and \(C<2^{2a-38}\) obtain
\[
 j<2U/\sqrt F<2^{a-18},\qquad k<4C/j^2<U,\qquad Vj<U.
\]
Writing \(y=v_2(j)\) gives \(v_2(\ell)=y-e\) since both \(2y\) and \(2a-64-e\) exceed \(y-e\). In particular \(\ell\ne0\). Since \(j^3/F<2^{-a-22}\) and \(\ell\in2^{-e}\mathbb Z\), the first identity forces \(\ell>0\). Also \(\ell<3Uk/F<6G/j^2\), so \(j^2<6\cdot2^eG<2^a\).

The absolute value on the right of the second identity is at most \(40U^4/F^2+6VCj+j^5\). Dividing by \(F/2^e=2^{4a-64}\) bounds its relative size by
\[
 40h^4\,2^{-64-2e}+2^{58-a/2}+2^{64-3a/2}<1 .
\]
Thus \(j^2\ell=G\) because the difference is a multiple of \(2^{-e}\). Equating valuations gives \(3y=a-63-e=5s-6f-127\). This contradicts \(s\ne2\bmod3\). For the full input the right side is 22,146,103, equal to one modulo three. This proves the sparse criterion.

## Diagonal order proof

This adapts the [original order argument](grid_parallel_pellorder.md) to an even parameter and arbitrary odd multipliers \(h=5\bmod6\). Require \(r=2^m\ge2^{64}h^4\). Here \(t=r^2,\ F=r^7\). A composite with the stated divisor again gives a split \((1+Fu)(1+Fv)\) with \(1\le u\le v\). For an integer M,
\[
 4(u+v)=MF+hrE,\qquad 4uv=hr^2 D-M.
\]
Since \(E<0,\ D<10t^4,\ u+v\le uv+1\), we get \(0<M<11hr^3\). Put \(j=M-12288h\). Then \(4(u+v)=jF+hr(3068t^2+1360t-516)\) and the tail divided by F is below \(3069h/r^2<1\), so \(j\ge0\). At \(j=0\) the discriminant \((u-v)^2\) would equal
\[
 h^2r^2(767t^2+340t-129)^2-hr^2D+12288h=2\bmod3,
\]
which is impossible. For \(j>0\), \(v\ge jF/8\) gives \(W=ju<20hr^3\). Define
\[
 L=(jt+3068h)u-hr(9t^2+216t+1902),\quad
 Z=W-9hr^3-216hr,\quad K=jZ+27612h^2r.
\]
The identities are
\[
 L=h(6744r-1360u)/t+h(5009r+516u)/t^2+(4u^2-M)/(rt^2),
\]
\[
 tZ=1902hr-3068hu+L,\qquad tK=hr(1902j-662688h)+jL-3068hZ .
\]
Consequently \(|L|\le7000h/r+30000h^2r/j+1600h^2r/j^2\) and \(|Z|\le2000h/r+62000h^2r/j\).

If \(j<r/(2^{14}h)\), substitution gives
\[
 |K|\le1902hj/r+692688h^2/r+7000hj/r^3+
 1600h^2/(jr)+6136000h^2/r^3+190216000h^3/(jr)<0.117.
\]
So \(K=0\) and \(T=W-9hr^3\) satisfies \(|T|\le27828h^2r\). Multiplying the K identity by \(j/r\) now gives
\[
 0=1902hj^2-674928h^2j+84713616h^3+324h^2+\mathcal E,
\]
\[
 \mathcal E=6744hj^2/t-1360hjT/(rt)+5009hj^2/t^2+
 516hjW/(rt^2)+[4T(W+9hr^3)-Mj^2]/(r^2t^2).
\]
Using the bounds for \(W,T,M,j\), its absolute value is below
\[
 \frac{6744}{2^{28}h}+\frac{37846080h^2}{2^{14}r}+
 \frac{5009}{2^{28}hr^2}+\frac{10320h}{2^{14}r}+
 \frac{3228048h^3}{r^2}+\frac{11}{2^{28}hr}<1.
\]
Yet the integer part is four modulo eight, since \(4\mid M\) and \(4\mid j\).

Otherwise \(j\ge r/(2^{14}h)\). The integer \(I=767L-340Z\) satisfies
\[
 rI=4525968h-340L/r+767h(5009+516u/r)/t+767(4u^2-M)/(r^2t).
\]
The bounds on \(L,u,M\) make each of \(340|L|/r,\ 767h(5009+516u/r)/t,\ 767M/(r^2t)\) less than one. The positive term \(3068u^2/(r^2t)\) is below \(1227200h^2r^2/j^2\le1227200\cdot2^{28}h^4\). Thus \(0<rI<2^{50}h^4<r\), the last contradiction.

## Replay

The first script verifies the polynomial identities, tests the reduced controls and repeats the two full-size screens. The second also times a full-width square and its independent check. Both use a single low-priority CPU thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellbinary.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellfast.py
~~~
