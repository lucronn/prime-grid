# A prime-only overlap in the Pell sequence

Take odd \(p\ge3\), \(M=2^p-1\), \(L=2^{p-1}\), \(K=L/2\), and write
\[
 \alpha=2+\sqrt3,\qquad a_n+b_n\sqrt3=\alpha^n.
\]
Mark a position x if \(a_n=x\bmod M\) for some \(0\le n<L\). A triple means all three positions \(x,-x,1-2x^2\) are marked. Count each starting x once, allowing coincident positions.

**There are exactly \(L-1\) triples at a prime and zero at a composite.** Even the single choice \(x=2\) suffices. Both \(-2\) and \(-7\) occur exactly when M is prime. This is a grid of Pell residues, distinct from the [ordinary integer spacing experiment](grid_scan_sanity.md).

A signed sum gives an exact way to test the symmetry in \(p-2\) doubling steps. Each step includes the Lucas–Lehmer square and an extra multiplication. The [replay](grid_census_invert.py) took 28.925 ms for the sum versus 14.370 ms for Lucas–Lehmer on 64 small inputs. I dropped this implementation as a speedup.

## What the grid showed

I enumerated every time index for odd p from 3 through 23. Selected rows follow. The mirrored count checks the times directly, while the triple count uses just membership in the set of occupied positions.

| p | Distinct positions | Triples | Mirrored matches | −2 present | −7 present |
|---:|---:|---:|---:|:---:|:---:|
| 9 | 33 | 0 | 0 | Yes | No |
| 11 | 276 | 0 | 0 | No | No |
| 13 | 4,096 | 4,095 | 4,095 | Yes | Yes |
| 15 | 278 | 0 | 0 | No | Yes |
| 17 | 65,536 | 65,535 | 65,535 | Yes | Yes |
| 19 | 262,144 | 262,143 | 262,143 | Yes | Yes |
| 21 | 404 | 0 | 0 | No | Yes |
| 23 | 1,070,904 | 0 | 0 | No | No |

At \(p=9\), \(a_{19}=-2\bmod511\). At \(p=15\), \(a_{530}=-7\bmod32767\). Checking only one of those markers can give a false positive. Checking whether \(3(x^2-1)\) is a square gives 9 and 144 at the two targets for every M. That simple substitute loses all discrimination.

## Why the triple works

For each prime \(q\mid M\), let \(t_q\) be the 2-adic valuation of the order of \(\alpha\) over the field containing \(\sqrt3\). The [fixed-seed argument](grid_census_pell.md#the-fixed-seed-identity) gives
\(\alpha^{(q-\chi)/2}=\chi\), where \(\chi=(3/q)\), and \(q\equiv\pm1\bmod8\) because two has odd order.

If all \(t_q\) have a common positive value t, then M is prime. Indeed \(t=1\) would force every q to be 1 modulo 8, impossible. For \(t\ge2\), split primes are 1 modulo \(2^{t+1}\), and inert primes are \(2^t-1\) there. The latter occur with odd total multiplicity since M is 3 modulo 4. Multiplying gives \(t=p\) and an inert divisor at least M.

Suppose \(x=a_k\), \(-x=a_n\), and \(1-2x^2=-a_{2k}=a_m\) modulo M. We can use positive indices by periodicity. Equal traces give equal or inverse roots of the same quadratic. Hence at every q,
\[
 \alpha^n=-\alpha^{\pm k},\qquad \alpha^m=-\alpha^{\pm2k}.
\]
The signs may vary with q. Each \(t_q\) is positive and
\(v_2(n\mp k)=v_2(m\mp2k)=t_q-1\) for the respective choices.

Put \(s=v_2(k)\). If \(v_2(n)\ne s\), both \(n\pm k\) have the same valuation, giving uniform t. Otherwise one valuation is \(s+1\) and the other is larger, possibly infinite. A mixture of finite t values would require one \(t_q=s+2\) and another \(t_q>s+2\). The first forces \(m=0\bmod2^{s+2}\), the second \(m=2^{s+1}\bmod2^{s+2}\). This contradiction excludes every composite even with unrestricted search times.

Conversely, at a prime the order is \(2^p\). The first L traces are distinct, since equal traces correspond to indices equal up to sign modulo \(2L\). For every \(1\le k<L\) the required partners occur at \(L-k\) and \(|L-2k|\). The missing partner for \(k=0\) is \(-1\). This proves the count. In particular, the markers for \(x=2\) occur only at \(L-1,L-2\) within this range. Any successful triple at a prime uses an index at least K. At the earliest possible endpoint K it uses \(x=0\), exactly the Lucas–Lehmer condition.

## A scalar test that skips enumeration

For \(1\le k<L\) the mirrored sum is
\[
 a_k+a_{L-k}=2a_K a_{K-k}.
\]
At a composite, \(a_K\) is a unit modulo M. Any prime divisor of M dividing \(a_K\) would give \(\alpha\) order \(2^p\) there and would itself be at least M. The other factor never vanishes modulo a composite by the fixed-seed argument, with \(a_0=1\) and \(a_{-j}=a_j\). Thus every prescribed mirror test is exact.

The integral sum \(S=\sum_{n=1}^{L-1}a_n\) satisfies
\[
 2S=a_L-a_{L-1}-1=2a_K(a_K-a_{K-1}).
\]
The first equality telescopes \(a_{n+1}-2a_n+a_{n-1}=2a_n\). The second follows from the addition law. At a composite choose an inert q dividing M, which exists since \((3/M)=-1\). The difference \(a_K-a_{K-1}\) cannot vanish there. That would require either \(\alpha=1\) or \(\alpha^{2K-1}=1\), impossible for an element of even order. Hence \(S=0\bmod M\) exactly at a prime.

Set \(c=2a_n,\ d=a_n-a_{n-1}\). Starting at \((4,1)\), doubling n replaces the pair by \((c^2-2,cd+1)\). After \(p-2\) steps their product is \(2S\bmod M\). Independent quadratic-ring powering reproduced every residue for all 660 odd exponents from 3 through 1,321. The decisions agreed with Lucas–Lehmer. FLINT independently classified each of the 64 inputs in the benchmark at prime exponents 521 through 947, finding exactly 521 and 607. Timings are medians of seven alternating runs on one low-priority CPU thread.

### Can other odd moments shorten the calculation?

For every odd integer polynomial P, \(\sum_{n=1}^{L-1}P(a_n)\) is an integer multiple of \(a_K\). Pair \(K-r\) with \(K+r\) and use divisibility of \(P(x)+P(y)\) by \(x+y\). The middle term is itself divisible by \(a_K\). The replay checked 45 exact odd power sums. This divisibility is a necessary condition at primes. The proof of sufficiency above uses the specific first moment.

Any **nonzero** such exact sum has magnitude at least \(a_K>\alpha^K/2\). Consider a rational formula with input numerators and denominators of at most p bits, using binary addition, subtraction, multiplication and division. For the base-two logarithm H of the largest absolute numerator or denominator, each layer has \(H'\le 2H+1\). Consequently its depth d satisfies
\[
 (p+1)2^d > K\log_2\alpha.
\]
At \(p=332192807\) this requires at least 332,192,778 layers, within 27 of the \(p-2\) Lucas–Lehmer iterations. This compares arithmetic depth only. The bound applies to identities computing the exact sum, including formulas then evaluated by modular reduction. A formula exploiting the specific modulus without a corresponding rational identity lies outside the bound.

## Evaluating only one binary field element

The previous [single-orbit test](grid_census_pell.md#can-one-orbit-give-the-constant-term) missed primes. A one-sided screen instead uses the inversion symmetry directly. Over characteristic two modulo \(X^M-1\), put
\[
 D(X)=\sum_{1\le n<L}(X^{a_n}+X^{-a_n}).
\]
At a prime all terms cancel under reflection. At a composite every term contributes one nonzero opposite pair, since no \(a_n\) vanishes. The odd number of terms leaves an odd number of pairs after cancellation. Thus a nonzero value at any M-th root proves compositeness. A zero at one node can be inconclusive.

At the python-flint generator of the field of size \(2^p\) the value detected all five composites and accepted all six primes for odd p from 3 through 23. At \(p=23\) the direct computation took 1.063 CPU seconds including the table and index generation. It enumerates \(2^{p-1}\) indices. An independent field-power calculation checked the values through \(p=15\).

### A limit on splitting the time index into high and low bits

At a prime M, fix any nonidentity M-th root z. Write \(s_n=z^{a_n}+z^{-a_n}\). For \(p\ge332192807\), \(B=2^{29}\), \(C=L/B\), the matrix
\[
     (s_{r+Bk})_{1\le r<B,\ 0\le k<C}
\]
has field rank **at least 174,841,190**. Any expression of the summands as a sum of products of separate functions of r and k needs that many products. A direct formula for the final XOR or a single binary projection lies outside this argument.

Suppose the rank d is smaller. There are at least \(2d+2\) rows. Some run of \(d+2\) consecutive rows contains two nonzero row relations whose sums of first and last occupied indices differ. Otherwise every such window has a unique endpoint sum. Adjacent windows share a relation on their \(d+1\) common rows, making that sum constant. The first and last disjoint runs of \(d+1\) rows contradict this.

Center that short window at an integer c so each offset i has absolute value at most \(h=\lceil(d+1)/2\rceil\). For \(n=c+Bk\) set \(U=z^{a_n},V=z^{3b_n}\). Each relation is a Laurent polynomial vanishing at these points, with monomial pairs of exponents \(\pm W_i=\pm(a_i,b_i)\), by the Pell addition law.

For extreme offsets j and l the Newton polygon is the convex hull of \(\pm W_j,\pm W_l\). Indeed with \(t=\log\alpha\) the vectors are \((\cosh(it),\sinh(it)/\sqrt3)\). Intermediate vectors are positive combinations of the two extremes with coefficient sum \(\cosh((i-(j+l)/2)t)/\cosh((l-j)t/2)<1\). The edge slopes are \(\tanh((j+l)t/2)/\sqrt3\) and \(\coth((j+l)t/2)/\sqrt3\), with a vertical edge at zero in the latter case. A segment has just the first direction. Thus the two polygons share no edge direction. Newton polygons add under multiplication, so there is no common Laurent factor except a unit.

Clear just the necessary monomials. Both polynomials have total degree at most \(2(a_h+b_h)\) and no common component. The C points and their inverses are distinct, since the Pell parameters at n and \(n+L\) are distinct and z has order M. Both polynomials vanish at all \(2C\) points. Plane Bézout gives
\[
 C\le 2(a_h+b_h)^2 < 2\alpha^{2h}.
\]
But \(h\le87420595\) gives \(\log_2(2\alpha^{2h})<332192776.700\) by interval arithmetic, while \(\log_2 C\ge332192777\).

Small square versions with \(B=C=2^{(p-1)/2}\) including row zero had full rank at every nonidentity node for \(p=3,5,7\) and the generator for \(p=13,17\). The replay expands each field row in a binary basis. Separate direct field elimination reproduced the ranks through \(p=13\).

## Offline replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_invert.py
~~~
