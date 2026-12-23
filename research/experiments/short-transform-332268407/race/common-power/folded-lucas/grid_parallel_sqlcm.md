# Removing all duplicate factors from a shared power

The least common multiple of the [7,146,174 surviving labels](grid_parallel_sqgaps.md) needs **more than 72.00 decimal TB** to store as a binary integer. If the [two exponent groups](grid_parallel_sqjoint.md) use separate least common multiples, the total exceeds **98.41 TB**, even when divided into smaller batches. This bound allows perfect knowledge of every repeated prime power. It uses only candidate counts, the grid geometry and the trial restriction at 13.

At 320 GB/s, writing one full residue after each multiplication in the two independent power chains requires **over 3,239 years** across the survivors. This model excludes reads, arithmetic, construction of the moduli and overhead. The bound applies to the explicit full-width chains. A direct computation of an orbit count or a short output could avoid that representation. [Replay](grid_parallel_sqlcm.py) · [Quarter-length orbit setup](grid_parallel_sqrootbridge.md)

## Why an LCM suffices

In either half, let L be the least common multiple of the selected labels. Use L as the modulus of both gcds in the [prime product formula](grid_parallel_sqjoint.md). At a composite label every prime power contributes equally to both gcds or to neither. This remains true after replacing summed valuations by maxima. Each prime label contributes once to the second gcd and never to the first. Thus the quotient still gives the exact prime product.

On 78 reduced groups comprising 1,088 labels the LCM gave the same answer as the product, the individual endpoint tests and FLINT primality. In 68 groups the LCM was smaller than the product, and 31 contained at least one prime. At height 83, the median CPU times in nine rotated trials over 52 labels were 8.05 ms for the product, 8.11 ms for the LCM and 0.76 ms for separate tests, including construction of each modulus.

## Counting each repeated prime power

Use the notation and grid coordinates from the [gap test](grid_parallel_sqgaps.md). For a subset of n survivors with horizontal span at most W, let P denote their product and L their LCM. For each prime power \(q=p^e\) let \(m_q\) be the number of selected labels divisible by q. A positive integer h gives the bound
\[
 \log_2 P\ \le\ h\log_2 L+
 \sum_{j=h}^{W}\ \sum_{q:\ m_q\ge j+1}\log_2 p .
\]
Indeed each layer contributes \(m_q\log_2p\) on the left, and up to h copies are covered by the first term. Here we use \(h\ge2\). Bound the inner sum separately for collinear and noncollinear sets of hits.

## Collinear layers

Every q-hit satisfies \(A^r B^k=T\bmod q\), where
\[
 A=81/16,\quad B=2^{-8},\quad T=-2^{-4H}/36 .
\]
If all q-hits are collinear, choose the least integer step \((s,t)\) along that line with \(s>0\) and \(A^sB^t=1\bmod q\). Every difference of hits is an integer multiple of this step. If two extreme hits are J steps apart,
\[
   J\ge j,\qquad Js\le W,\qquad J|\beta s-t|<1 .
\]
The last inequality follows since each endpoint has \(0\le\beta r-k<1\). Thus t is the nearest integer to \(\beta s\). Every intermediate integer step lies in the strip by convexity.

At 13, \(A=1,\ B=T=3\), with the order of 3 equal to three. Every position with \(k=1\bmod3\) is excluded. If \(3\nmid t\), every three consecutive steps include such a position. To retain \(j+1\) survivors therefore requires \(J\ge j+\lfloor j/2\rfloor\).

Let \(g=\gcd(s,t)\), \(a=s/g\), \(b=t/g\), \(X=3^{4a}\), \(Y=2^{4a+8b}\). Minimality gives exact order g for \(X/Y\bmod q\). The prime p exceeds 32 million and \(g\le W/2<32{,}000{,}000\). The order modulo p is also g, as reduction from prime powers changes order by a power of p. Consequently q divides the homogeneous cyclotomic value \(\Phi_g(X,Y)\), since it divides \(X^g-Y^g\) and p divides none of its proper-order factors. Multiple layers of the same prime assigned to this step cost at most the log of their largest prime power. All layers at that step together thus cost at most
\[
 \log_2|\Phi_g(X,Y)|\le\varphi(g)\log_2(X+Y)
 \le\varphi(g)\big(\lceil6.34a\rceil+9\big).
\]
Here \(4\log_2 3<6.34\) and \(|b-\beta a|<1/g\).

The program sums this charge over \(1\le s\le W/h\). For \(S=2^{64},\ L_0=5395326771760153551\), the certified interval is \(L_0/S<\beta<(L_0+1)/S\). An exact floor-sum comparison at the two endpoints after adding \(1/2\) certifies every nearest integer. Set
\[
 d=\max(1,\operatorname{dist}(sL_0,S\mathbb Z)-s),\quad
 M=\min(\lfloor W/s\rfloor,\lfloor(S-1)/d\rfloor).
\]
Then \(J\le M\). When \(3\nmid t\) replace M by \(\lfloor(2M+1)/3\rfloor\) for the upper bound on j. Count the charge \(\max(0,M-h+1)\) times.

## Noncollinear layers

The kernel of \((s,t)\mapsto A^sB^t\bmod q\) is a lattice of some index D. The hits are in one coset. A triangulation with at least \(j+1\) noncollinear points contains at least \(j-1\) nondegenerate triangles when all points are included as vertices. Each has area at least \(D/2\). The containing strip has area W. Hence \(D\le2W/(j-1)\).

Define the norm
\[
 f(s,t)=\max\{|6.34s|,\ |4s+8t|,\ |2.34s-8t|\}.
\]
For a nonzero kernel vector choose its sign so \(s\ge0\). Clearing denominators in \(A^sB^t=1\bmod q\) gives a nonzero integer divisible by q with binary logarithm at most \(f(s,t)\). For \(4s+8t\ge0\) take the absolute difference of the two powers. For \(4s+8t<0\) use \(3^{4s}2^{-4s-8t}-1\).

The area of the unit hexagon is \(3/50.72\) by the linear change \((x,y)=(6.34s,4s+8t)\). Minkowski's convex body theorem therefore gives a nonzero kernel vector of norm at most \(\sqrt{4D\cdot50.72/3}\), taking a limit at equality. For
\(u=\lfloor\sqrt{2W/(j-1)}\rfloor\) we can use radius \(r=8.23(u+1)\).

Count each pair of opposite vectors once. For any chosen vector, all layers assigned to it cost at most its norm, as for the collinear case. By convexity, the norm at an integer point is bounded by the integral of the norm over its centered unit square. The squares for all vectors in the radius-r hexagon have disjoint interiors and lie within the radius-\((r+6)\) hexagon. The sum for one sign per pair is at most half the integral over this larger hexagon, or
\[
                         (r+6)^3/50.72 .
\]
The program rounds this up to an integer at each j and groups equal u values.

## Numerical bounds and verification

Each \(N_r-1>2^{332192817}\) by \(N_r-1=36U^4\) and \(U\ge2^{83048203}\). With \(B=332192817\), the total product has log greater than \(7{,}146{,}174B\).

| Grouping | W per group | h | Collinear charge per group | Other charge per group | Lower bound in bits, summed |
|---|---:|---:|---:|---:|---:|
| Whole grid | 52,397,581 | 3 | 626,677,640,508,607 | 19,090,869,420,366 | 576,046,387,301,061 |
| Separate halves | 26,198,790 | 2 | 388,731,070,097,157 | 10,930,390,993,474 | 787,292,374,825,448 |

A separate C++ calculation reproduced both pairs of charges using direct 128-bit products, trial division for totients and a loop over every j. For a partition into smaller batches the product of their LCMs is a multiple of the LCM of the union, so the lower bounds still apply when summing the storage of the batches.

For the explicit chain in each batch the target exponent is a multiple of every \(N_r-1\) in it. Building that exponent from one by addition and subtraction requires at least B steps by doubling. Multiplying the bit bound by B and dividing by \(8\cdot320\cdot10^9\cdot365\cdot86400\) gives the write-only time in years. It is a traffic bound for this implementation model, independent of the probability of any particular label being prime.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_sqlcm.py
~~~
