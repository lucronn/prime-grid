# Can we keep the shared Lucas calculation small by changing groups?

For **any 1,523,750 or more distinct prime exponents between 332,192,807 and 1,000,000,000**, keeping the original seed-four integer is optimal through step 36 under the cost rule below. Even free regrouping at each step needs **130,564,849,860 bits at step 36**. That takes 16,320,606,233 bytes when packed, before working space. A separate argument proves optimality through step 32 on the 39,197 archived exponents.

[Replay and exact arithmetic](principal_trace_partition.py) · [Dyadic certificate calculation](principal_trace_dyadic.py) · [Measured shared words](principal_trace_carries.md) · [Discovery assumptions](grid_scan_sanity.md#time-estimate)

## What we charge

Put \(C_0=4,\ C_{j+1}=C_j^2-2,\ M_p=2^p-1\). At any step j split the labels into arbitrary groups. Every group stores one signed fraction \(u/v\) with positive denominator invertible modulo all its \(M_p\) and
\[
                   u\equiv C_j v\pmod{M_p}.
\]
Charge just the bit length b of \(\max(|u|,v)\) for the group. Allow group selection, conversion and finding the fractions for free. Sum b over the groups. The one-group choice \(C_j/1\) costs its bit length L. The calculation below bounds this same cost for unshifted, explicit fractions. Different encodings, extra per-label rotations, recomputing on demand or skipping a checkpoint fall outside the calculation.

The modeled 1,546,929 trials give a pool size to compare against. Existence of that many candidates with the benchmark odds is a separate assumption. Counting only iterations, even all 36 steps for free remove at most \(36/(332192807-2)\), or **0.00001084%**, of an ordinary Lucas–Lehmer run on this interval. Our GPU timing baseline uses a base-three probable-prime test. These results give no measured change to that time.

## Two basic inequalities

Write \(C=C_j\). If a group represents C exactly over the rationals it already costs at least L. Otherwise, for each group S the nonzero integer \(u-Cv\) is divisible by \(\prod_{p\in S} M_p\) since these moduli are pairwise coprime. Thus
\[
                \sum_{p\in S}(p-1)< L+b+1. \tag{1}
\]
Through step 27 we have \(L\le255009473\). If all groups cost less than L, (1) forces each group to be a singleton costing more than \(\min p-L-2\). This suffices for either population.

For the second inequality work with a window of k distinct exponents, centered at an integer c. Let \(z_i=2^{c-p_i}\), congruent to \(2^c\) modulo \(M_{p_i}\) even if a denominator occurs. Let \(u_i/v_i\) be the fraction assigned to that label. Seek integer polynomials U,V of degrees at most A,B respectively, \(A\ge B\), with coefficients of absolute value below \(2^H\), satisfying
\[
                  v_iU(z_i)-u_iV(z_i)=0.
\]
After multiplying by \(2^{A\max(0,p_i-c)}\) each row is an integer linear form. For coefficients chosen in \([0,2^H)\), its number of possible images is at most
\[
   2^{H+b_i+A|p_i-c|+\operatorname{bitlength}(A+B+2)} .
\]
This follows by bounding the range using the sum of the absolute coefficients of the linear form. A collision over all rows gives a nonzero polynomial pair by subtraction. For such a pair,
\[
           \prod_i M_{p_i}\mid U(2^c)-C V(2^c). \tag{2}
\]

## The actual archive

Take the 34,961 archived labels through 334,199,999 in sorted order. A bound on this subset also applies to the full archive. Let \(m=332237359,\ k=\lfloor L/m\rfloor+1,\ A=k-1,\ B=0\). Use disjoint full windows of size k with upper median c. For each window take
\[
 H=\min(L-Ac-4,\ \sum_i(p_i-1)-L-3).
\]
These H are positive. V cannot vanish identically for a nonzero pair, as U would have k distinct roots. With constant V, \(|U(2^c)|<C\), and the absolute difference in (2) is below the product. Hence such a collision is impossible. The domain of the coefficient map has \(2^{(k+1)H}\) points. Comparing image counts yields
\[
 \sum_i \min(b_i,H)\ \ge\
 H-A\sum_i |p_i-c|-k\,\operatorname{bitlength}(k+1).
\]
If any charge reaches H the inequality already holds. Otherwise the single-row count applies directly.

For a group with s selected labels its capped sum is at most kb if \(s\le k\). For \(s>k\), (1) gives \(b>s(m-1)-L-1\). The replay verifies \(sH_{\max}\le k(s(m-1)-L-1)\) at \(s=k+1\) and verifies the slope inequality. Thus summing the window bounds above kL certifies optimality.

| Step | L | k | Summed lower bound | kL |
|---:|---:|---:|---:|---:|
| 28 | 510,018,945 | 2 | 2,735,899,549,984 | 1,020,037,890 |
| 29 | 1,020,037,890 | 4 | 176,850,456,938 | 4,080,151,560 |
| 30 | 2,040,075,780 | 7 | 202,092,301,184 | 14,280,530,460 |
| 31 | 4,080,151,559 | 13 | 217,577,709,459 | 53,041,970,267 |
| 32 | 8,160,303,117 | 25 | 215,786,958,452 | 204,007,577,925 |

## One certificate for steps 28 through 36

Let \(t=216000064,\ D=2^t,\ h=108000000\). Compute \(r=C_{36}\bmod D\) with 36 truncated squares. Take a fraction P/Q in \([(r-1)/D,(r+1)/D]\) using FLINT's simplest-fraction routine. The verifier forms \(a=rQ-PD,\ b=Q\) and checks
\[
       a\equiv rb\pmod D,\qquad
       2^h(|a|+b)\le D,\qquad
       b/\gcd(a,b)\ge2^h .
\]
For any other congruent pair \((u,v)\) with \(|u|,|v|<2^h\), the determinant \(av-bu\) is divisible by D and smaller in magnitude than D. Parallelism and the last inequality force \(u=v=0\). This argument allows even denominators.

The computed a and b both had 108,000,032 bits in absolute value, with gcd one. The following SHA-256 digests use signed little-endian bytes of length \(\lfloor(\operatorname{bitlength}(|x|)+8)/8\rfloor\).

| Value | SHA-256 |
|---|---|
| r | 5431273a9bbcb353264276ea1d6febe69422e2a5f37771c6e2586dd50541c756 |
| a | 386b589380ba4952255b2a09d3817ade0014dd82c10cda515a43eaca614a80bf |
| b | 9d7482a56c4c4091a466bc64b4d4b84225ae32b4e43e68c1ab62faaeb786187b |

At step j use \(H=\lfloor h/2^{36-j}\rfloor-2\). Any nonzero pair smaller than \(2^H\) satisfying \(u\equiv C_j v\bmod D\) advances by \((u,v)\mapsto(u^2-2v^2,v^2)\). This preserves nonzeroness and replaces the exponent bound H by \(2H+2\). Iteration contradicts the certificate at step 36.

Consequently (2) cannot hold by equality over the integers for any nonzero pair of these polynomials with \(c\ge t\). Take the first coefficient index at which U or V is nonzero, cancel the corresponding power of \(2^c\) and reduce modulo D. The resulting coefficients would contradict the preceding bound.

## Any sufficiently large pool in the interval

Split the inclusive interval into 191 cells of at most 3,500,000 consecutive integers. In a cell starting at x with diameter w put
\[
 q=x-1,\quad Z=216000000,\quad R=\lceil L/x\rceil,\quad
 k=\left\lceil\frac{(R+12)q}{q-Z}\right\rceil,\quad A=k-7,\quad B=A-R.
\]
Use all sliding windows of k successive selected exponents within the cell. Choose the lower median c. For every cell the replay checks \(0\le B\le A,\ A+B+2<2^{12}\) and
\[
       \lfloor k/2\rfloor w+k+H+4\le(k-A)x.
\]
Indeed \(\sum (p_i-1)\ge k(c-1)-\lfloor k/2\rfloor w\), and \(Bc+L\le Ac\). The difference in (2) therefore has magnitude below the product. The certificate rules out equality. This reasoning also works when some rows require both \(U(z_i)=0\) and \(V(z_i)=0\).

Let \(G=\max_{\rm cells}(H+Bw+12)\). Use a single row when \(b_i<G\). For \(b_i\ge G\), impose the two zero equations instead, clearing their denominators separately with degrees A and B. Their combined image count is bounded by \(2^{2H+(A+B)|p_i-c|+24}\). In both cases the logarithm of the number of images is at most \(H+\min(b_i,G)+A|p_i-c|+24\). Counting the coefficient vectors gives
\[
 \sum_i \min(b_i,G)\ge(A+B+2-k)H-A\sum_i|p_i-c|-24k .
\]

Weight each label by \(p-1\). Every group with charge b contributes at most \((L+G+1)b\) by (1), using \((L+b+1)\min(b,G)\le(L+G+1)b\). For a lower bound within each cell multiply the window inequalities by \(q/k\), since a label occurs at most k times. The sum of median distances over all windows is at most \(\lfloor k^2/4\rfloor w\). Each gap between adjacent exponents contributes its length at most \(\sum_{r=1}^{k-1}\min(r,k-r)\) times. Also \(q(A+B+2-k)\ge kZ\).

Thus for N labels the total weighted capped charge is at least
\[
 (N-\sum_{\rm cells}(k-1))(ZH-24\cdot10^9)
 -
 \sum_{\rm cells}\left\lceil q A\lfloor k^2/4\rfloor w/k\right\rceil .
\]
This accounts even for empty cells. If this exceeds \(L(L+G+1)\), every partition avoiding the exact rational C costs more than L.

| Step | L | Sufficient population |
|---:|---:|---:|
| 28 | 510,018,945 | 379,453 |
| 29 | 1,020,037,890 | 233,254 |
| 30 | 2,040,075,780 | 163,127 |
| 31 | 4,080,151,559 | 145,380 |
| 32 | 8,160,303,117 | 171,199 |
| 33 | 16,320,606,233 | 252,917 |
| 34 | 32,641,212,465 | 430,808 |
| 35 | 65,282,424,930 | 793,819 |
| 36 | 130,564,849,860 | 1,523,750 |

At step 36 the boundary term is 75,498, G is 2,767,999,250 and the summed distance penalty is 16,376,184,309,413,913,882,794. With 1,546,929 labels the weighted lower bound is 17,949,322,108,583,894,117,206 against 17,408,583,425,583,749,474,460 required. Two independent integer calculations agreed on these constants.

## Controls and replay

The exact widths use \(C_j=\alpha^{2^j}+\alpha^{-2^j}\) with \(\alpha=2+\sqrt3\). Starting at j = 10, the correction to \(2^j\log_2\alpha\) is positive and less than \(2^{-100}\). Arb interval arithmetic verifies that both endpoints give the same floor.

For 4,949 small residue classes I checked the minimum fraction width by enumerating all denominators that could improve it. A second check ran all 255 nonempty subsets on each of three eight-label pools at each of 15 steps. A dynamic program minimized over every partition. The first improvement over the raw integer occurred at steps 7, 8 and 10 respectively.

| Exponent range | Step | Raw integer | One best fraction | Separate fractions | Best grouping |
|---|---:|---:|---:|---:|---:|
| 31–61 | 7 | 244 | 186 | 183 | 178 |
| 101–137 | 8 | 487 | 464 | 461 | 455 |
| 257–293 | 10 | 1,946 | 1,097 | 1,090 | 1,086 |

The certificate calculation took 35.26 CPU seconds and peaked at 1.72 decimal GB on one low-priority Mac thread. The archive, reduced comparisons and population inequalities took another 0.39 CPU seconds. The large certificate is a separate replay. The default certificate command checks three small cases by direct search.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u principal_trace_dyadic.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u principal_trace_dyadic.py --large
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u principal_trace_partition.py
~~~
