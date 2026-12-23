# A shared binary sequence for the seed-four Mersenne test

For an entire list of odd exponents one binary sequence has a 1 at time n precisely when \(v_2(n)+2\) is on the list and its Mersenne number is prime. This holds for every positive n. The first 17 field evaluations have joint binary rank 466. Given these evaluations, the decoder would locate one to three hits in **at least 52.25%** of runs under the [census model](grid_census.md). All 22 evaluations have rank 829 and identify every set of at most three hits. Computing the measurements cheaply is still open.

Direct enumeration matched all 262,144 coefficients on the small example. A shrinking shared Lucas calculation at 64 inputs took 5.6–5.8 times as long as testing individually. A single orbit of field elements gave errors in both directions in the [constant term test](#can-one-orbit-give-the-constant-term). The [replay](grid_census_pell.py) includes the decoder, the direct field sums, the compression tests and the CPU comparisons.

## The fixed-seed identity

Define \(a_n+b_n\sqrt3=(2+\sqrt3)^n\) over the integers. For every odd \(p\ge3\), with \(M=2^p-1\),
\[
 M\mid a_n\quad\Longleftrightarrow\quad M\text{ prime and }v_2(n)=p-2,\qquad n>0.
\]
Indeed \(2a_{2^j}\) is the Lucas–Lehmer trace starting at 4, at step j.

For a prime \(q\mid M\), the order of two divides the odd number p, so two is a square modulo q. Also \(q\ne2,3\). Put \(\chi=(3/q)\) and \(\alpha=2+\sqrt3\) in the field containing the square root over \(\mathbb F_q\). Since \((1+\sqrt3)^2=2\alpha\), Frobenius gives
\[
                 \alpha^{(q-\chi)/2}=\chi.
\]
In the split case use \((1+\sqrt3)^{q-1}=1\). In the inert case use \((1+\sqrt3)^{q+1}=-2\).

If \(M\mid a_n\), then \(\alpha^{2n}=-1\) modulo every q. The order has 2-valuation \(k=v_2(n)+2\). Thus the split primes are 1 modulo \(2^{k+1}\) and the inert primes are \(2^k-1\) modulo \(2^{k+1}\). Since \(M=3\bmod4\), the number of inert factors with multiplicity is odd. Multiplying gives \(M=2^k-1\bmod 2^{k+1}\), so \(k=p\). One inert prime is already at least M. Conversely at a prime M the order is exactly \(2^p\), which proves the stated equivalence.

## One sequence and arbitrary subsets

For a list S of distinct odd exponents define an ordinary power sum in characteristic two
\[
 h_n=\sum_{p\in S}\ \sum_{x\in\mathbb F_{2^p}^{*}}x^{a_n}.
\]
Each inner sum is one if \(M_p\mid a_n\) and zero otherwise, by summing powers over the cyclic group. Also \(h_0=0\). The time positions of different hits are disjoint. This gives a common test with no restriction on the span of exponents. For any subset B of S, set \(D_B=\sum_{p\in B}2^{p-2}\). Then
\[
 \bigoplus_{n=1}^{D_B}h_n=\#\{p\in B:M_p\text{ prime}\}\bmod2.
\]
The parity of the count of integers through D with valuation k is the XOR of bits k and \(k+1\) of D. The selected bits are all odd positions and the adjacent even bits are zero.

The program directly enumerated finite-field power sums at exponents 3, 5, 7 and 11 and checked the Pell recurrence on every odd exponent from 3 to 19 together. Among 262,144 times, 86,085 gave a 1. All 512 interval endpoints returned the correct subset parity. An independent check using 1,500 times with odd multipliers also matched. A further Lucas–Lehmer control found exactly the five known hits 107, 127, 521, 607 and 1,279 on 189 prime exponents from 107 to 1,321.

## Reading a few field elements

As a formal power series over the binary field,
\[
 H(z)=\sum_{n\ge0} h_nz^n
   =\sum_{p\in S,\ M_p\text{ prime}}
       \frac{z^{2^{p-2}}}{1+z^{2^{p-1}}}
   =\sum_{p\in S,\ M_p\text{ prime}}
       \left(\frac z{(1+z)^2}\right)^{2^{p-2}} .
\]
For \(z\ne1\) evaluate the rational function. A direct finite definition uses \(L=2^{\max S-1}\) and divides \(\sum_{n<L}h_nz^n\) by \(1+z^L\). This avoids any convergence assumption.

Take the prime degrees r from 3 through 61 initially and through 83 for the longer version. In each field of \(2^r\) elements let z be the generator used by python-flint and \(w=z/(1+z)^2\). The r conjugates of w sum to zero since \(w=u+u^2,\ u=1/(1+z)\). The replay verifies rank \(r-1\) in each of the 22 fields. Each census exponent is a prime bigger than r, so its residue modulo r is nonzero. The corresponding \(r-1\) conjugates are independent. A change of basis recovers the parity of the prime count in every nonzero residue class.

The XOR of all bins in each field equals the same total hit parity. After the first field, each additional field contributes at most \(r-2\) new independent coordinates. Thus the joint rank is at most \(1+\sum_r(r-2)\). Binary elimination on the concatenated field columns for just the first 1,024 actual census exponents reaches that bound in both cases. This calculation uses the exponents alone and assumes no prime hits.

| Fields | Stored bits | Sum of individual ranks | Repeated parities | Joint rank |
|---|---:|---:|---:|---:|
| 17 | 499 | 482 | 16 | 466 |
| 22 | 872 | 850 | 21 | 829 |

The earlier figures of 482 and 850 counted the repeated parities. The decoder consumes the original field values. The coverage calculation below uses the actual residue collisions.

One evaluation in the field of size 32 supplies four parities. The four classes contain 571,447, 592,318, 578,926 and 585,658 exponents respectively. Their modeled chance of at least one odd class is 50.5600%. For a class C with independent hit probabilities \(u_p\), the probability of an even count is \((1+\prod_{p\in C}(1-2u_p))/2\). Multiply over the disjoint classes. An odd class permits bisection with more parity measurements. The larger readout below identifies positions directly.

## Locating up to three hits

For the 2,328,349 exponents through 449,999,999 write \(x=(p-p_{\min})/2-W/2\) with \(W=58903596\). Then \(x\in[-W/2,W/2]\). This affine change of variables preserves all collisions at odd r.

Suppose there are at most three hits. An r with any collision divides the product of the pairwise differences of the x values. Its absolute value is at most \(W^3/4\) for three distinct hits by bounding the product of the two inner gaps at a fixed outer gap. The product of the initial degrees is \(0.2869456\,W^3\), so at least one field is free of collisions. The maximum number of odd bins across fields is therefore exactly the hit count.

1. Use the collision-free fields to obtain the sum of the x values by the Chinese remainder theorem. If their product exceeds \(3W\), the signed sum is unique. Otherwise request the extra degrees. The full degree product exceeds \(3W^4\), which guarantees success under the three-hit assumption.
2. When two hits coincide modulo r, their shared residue disappears from the odd bins. Recover it twice as half the difference between the sum and the visible bin sum modulo r. This also works if all three coincide.
3. Multiply the resulting linear factors in each field of residues modulo r and lift the coefficients by signed CRT. For a monic cubic with roots in the stated interval the constant coefficient has absolute value at most \(W^3/8\), and the other coefficients have smaller bounds. The initial degree product suffices. Integer roots recover the exponents. Membership and re-encoding checks follow.

All 176 subsets of up to three entries from a ten-entry test list decoded correctly. The synthetic triple 332,194,529, 352,263,403, 386,593,237 deliberately needed the extra fields. Placing synthetic hits at the first, middle and last real census positions gave 332,211,157, 391,211,371 and 449,999,947 in about 0.33 ms for both decodes together on a single CPU thread with cached field bases. Those timings start with the field values supplied. Four or more hits may alias, so a returned exponent still needs a primality proof.

Under the census assumptions the probabilities of exactly one, two and three hits are 35.7556%, 13.9446% and 3.6256%. The longer readout therefore covers at least 53.3259% of modeled runs. For the initial readout the five degrees 43, 47, 53, 59, 61 alone have product 385,499,687, larger than \(3W\). A failure at three hits needs a collision in at least one of those five fields. Put \(s_p=u_p/(1-u_p)\) and \(P_0=\prod_p(1-u_p)\). A union bound on the total probability of three hits and such a collision is
\[
  \frac{P_0}{2}\left(\sum_p s_p\right)
  \sum_{r\in\{43,47,53,59,61\}}\sum_{j\bmod r}
     \left(\sum_{p\equiv j\bmod r}s_p\right)^2
  =0.01073455\ \text{(rounded)}.
\]
This overcounts repeated indices, which is safe for the upper bound. Subtracting leaves **52.2524%** for the first readout. These percentages concern the information in exact evaluations. There is no measured way yet to obtain them within one year.

## Testing shared computation

Only one representative time \(2^{p-2}\) per exponent needs a check if the time pattern is used. Start with the product of all candidate moduli and trace 4. At each label's terminal step test that component, divide the running modulus by its candidate and reduce the trace for the rest. This is valid even for overlapping factors. The medians below are from five runs on one low-priority CPU thread at the first 4, 16 and 64 prime exponents in 521 through 947.

| Candidates | Individual | Shrinking product | [Previous two gcds](grid_census_detect.md) |
|---:|---:|---:|---:|
| 4 | 0.472 ms | 0.642 ms | 0.676 ms |
| 16 | 2.232 ms | 5.304 ms | 5.871 ms |
| 64 | 16.489 ms | 95.799 ms | 114.017 ms |

A separate run at width 64 gave 14.545, 81.463 and 109.418 ms. Each exponent still pays for \(p-2\) steps of width p in the shrinking product. The earlier dense-write estimate of about 4,448 T4-years applies up to the two terminal steps. The [census timing model](grid_census.md) remains the basis for the discovery forecast.

## Can one orbit give the constant term?

Write \(L=2^{p-1}\) and \(F(X)=\sum_{0\le n<L} X^{a_n}\) over the binary field, reducing exponents modulo \(M=2^p-1\). The constant coefficient is the primality bit. At a prime the unique contribution is \(n=L/2\). At a composite the fixed-seed identity excludes every contribution.

Summing \(F(x)\) over all nonzero elements of the field of size \(2^p\) extracts this coefficient. The term at 1 vanishes because L is even. For a primitive generator z, group indices j of \(x=z^j\) by doubling modulo M. One absolute trace \(\operatorname{Tr}(F(z^j))\) gives the entire orbit sum, as its length divides the odd integer p.

The replay generated the exponents with \(a_{n+2}=4a_{n+1}-a_n\), summed every orbit, and independently checked the first orbit with the two-coordinate Pell recurrence and direct field powers. The XOR over all orbits agreed with FLINT and Lucas–Lehmer at all seven odd exponents from 3 through 15. The first orbit alone missed primes at 3, 5 and 13 and flagged a composite at 15.

| p | Orbits | Orbits returning 1 | First orbit | Full XOR | CPU ms including tables |
|---:|---:|---:|---:|---:|---:|
| 11 | 186 | 94 | 0 | 0 | 1.707 |
| 13 | 630 | 161 | 0 | 1 | 9.533 |
| 15 | 2,190 | 1,088 | 1 | 0 | 78.527 |

There is an exact limit for a fixed linear rule required to work under every choice of primitive generator. Suppose M is prime and \(\sum_x c_x F(x^u)=1\) for every nonzero u modulo M, with arbitrary fixed weights on the M-th roots. Define \(f(k)=\sum_x c_x x^k\). Since \((2+\sqrt3)^L=-1\) modulo M, \(a_{L-n}=-a_n\) there. The identity \(F(X)+F(X^{-1})=X+X^{-1}\) follows by pairing all terms except \(n=0\). Adding the answers at u and \(-u\) gives \(f(u)=f(-u)\). Pairing again leaves only \(n=0,L/2\), so \(f(u)+f(0)=1\).

Thus f is constant off zero. Fourier inversion in characteristic two gives \(c_x=1\) for every \(x\ne1\). This forces all \(M-1\) nonidentity nodes, or \((M-1)/p\) complete doubling orbits. The full sum attains the bound. A rule tailored to one particular generator or a nonlinear calculation lies outside this argument.

## Can a short formula produce the input?

Three restrictions on possible implementations follow from this specific seed.

**Linear recurrence in ordinary time.** If the smallest hit is w, the first nonzero coefficient occurs at \(n=2^{w-2}\). A time-independent linear representation \(h_n=uT^nv\) matching even this finite prefix needs dimension above \(2^{w-2}\) by Cayley–Hamilton. This argument allows an arbitrary field. A direct evaluation at a fixed z or a recurrence indexed only by powers of two is outside this bound.

**Two-variable polynomial.** At a prime \(M=2^p-1\), the pairs \((a_n,b_n)\bmod M\) visit every point on \(a^2-3b^2=1\) exactly once over \(0\le n\le M\). Consider
\[
 F(X,Y)=\sum_{n=0}^{M} z^n X^{a_n}Y^{b_n},\qquad X^M=Y^M=1 .
\]
Setting \(Y=1\) and summing over X gives the required field sum up to the known normalization. Each nonzero translation of the conic intersects it in at most two points by subtracting the quadratic equations. Thus multiplying by any denominator with s nonzero terms after folding leaves at least \(s(M+1-2(s-1))\) nonzero coefficients. Each translate has that many exclusive positions divided by s.

At z of order 31 the coefficient matrix has rank
\[
 (M+1)/2-\lfloor((M+1)/4-1)/31\rfloor.
\]
The two axis blocks contribute one each. Every other block pairs the two signs of each coordinate. For \(0<n<(M+1)/4\) the four exponents of z are \(n,M+1-n,(M+1)/2-n,(M+1)/2+n\). The determinant vanishes exactly when 31 divides \(M+1-4n\).

**One-variable polynomial.** One may instead take just \(0\le n<(M+1)/2\) and \(Y=1\). The exponents \(a_n\) are distinct since equal traces pair inverse powers. The support consists of 1 and the residues x where \(3(x^2-1)\) is a quadratic residue other than zero. For any s distinct shifts with \(1\le s<M\), one chosen translate has at least
\[
              M/2^s-(s-1+2^{-s})\sqrt M-2s
\]
positions outside the others. To see this, prescribe the quadratic character signs of all s shifted quadratics, positive at the chosen shift and negative at the others. The product for any nonempty subset has a simple root. Its factors define edges between the roots \(d-1,d+1\) on the cycle of step two modulo M. Any proper nonempty edge subset has a vertex of degree one. Thus the product has a root of odd multiplicity. In the character indicator expansion, a subset of size j contributes at most \((2j-1)\sqrt M\) in absolute value by the quadratic Weil bound. Averaging these bounds gives \((s-1+2^{-s})\sqrt M\). Discard up to \(2s\) positions at roots.

Even the simpler estimate \(M/2^s-s\sqrt M-2s\) exceeds \(\sqrt M\) for \(s\le\lfloor p/2\rfloor-32\) throughout the census. A rational identity on all M-th roots with such a denominator requires exponentially many numerator terms after folding. At \(p=17\) the one-variable support grew from 65,536 to 120,068 after multiplication by \(1+X^2+X^4+X^6\). The two-variable four-term control gave 524,281 nonzero coefficients and the original rank was 64,479. These bounds concern representing the whole intermediate function. The field sum only needs its constant coefficient.

## Offline replay

Run from this directory with assertions enabled and the existing census snapshot.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_census_pell.py
~~~
