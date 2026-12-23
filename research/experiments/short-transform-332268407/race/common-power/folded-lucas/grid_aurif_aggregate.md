# Testing signed quartics together

The shared calculation recovered exactly the product of the prime labels in 252 disjoint batches covering **2,016 distinct small inputs**. Across the [prize grid](grid_aurif_pixels.md) it reduces the binary squaring count by 41,411×, but each squaring acts on a much wider number. Even allowing arbitrary partitions, the specified calculation needs over **1,921 years** of writes to process all 6,902,298 unresolved labels at 320 GB/s, assuming one full-width write per squaring. This is a cost for exhausting this grid. Discovery odds for this family are unknown.

[Small tests](grid_aurif_aggregate.py) · [Grid counts and bandwidth](grid_aurif_walk.py) · [Modulus size](grid_aurif_lcm.md) · [An alternative using a scaled base](grid_aurif_scaled.md)

## Prime product identity

Use distinct signed inputs \(T_i=\pm 2^{A_i}5^{B_i}\), \(A_i\ge2,\ B_i\ge0\). Set

\[
 N_i=f(T_i)=25T_i^4+25T_i^3+15T_i^2+5T_i+1,\quad
 E_i=(N_i-1)/10,\quad \Phi_{10}(x)=x^4-x^3+x^2-x+1 .
\]

Group by \(g_i=(A_i,1+v_5(E_i))\). The identity
\(E_i=T_i(1+3T_i+5T_i^2+5T_i^3)/2\)
shows \(v_2(E_i)=A_i-1,\ v_5(E_i)\ge B_i\), with equality in the second formula for \(B_i>0\). The prize grid therefore uses one group for the surviving signs at each occupied coordinate. Define

\[
 F_g=\prod_{i\in g}\Phi_{10}(3^{E_i}),\qquad
 W_g=\prod_{i\in g}N_i,\qquad
 H(Z)=\prod_g\big(F_g+(Z-1)W_g\big).
\]

The part of \(\gcd(H(1),H'(1))\) coprime to 5 equals the product of the prime \(N_i\). For any common multiple \(P\) of the labels coprime to 5, one may compute \(\gcd(P,H(1),H'(1))\) using residues modulo \(P\). Both the product and the least common multiple (LCM) qualify.

**Proof.** Let \(q\ne5\) be a prime dividing \(H(1)\). Neither 2 nor 3 can divide any term. A root of \(\Phi_{10}\) modulo \(q\) has order exactly 10. Thus \(3^{E_i}\) having this order implies
\[
 (v_2(\operatorname{ord}_q3),v_5(\operatorname{ord}_q3))=g_i.
\]
Consequently \(q\) divides exactly one \(F_g\). In the product rule only the term \(W_g\prod_{h\ne g} F_h\) can survive modulo \(q\). If the derivative vanishes, \(q\mid N_j\) for some \(j\in g\), and the group gives \(5|T_j|\mid q-1\). The [order theorem](grid_aurif_order.md) forces \(N_j=q\). Its exception \(T_j=-40\) has label \(11\cdot31\cdot61\cdot3001\). Only 3001 meets the congruence and the order of 3 there is 500, whose 2-adic valuation is 2 instead of 3.

Conversely, for prime \(N_j\), the [base-3 prediction](grid_aurif_quintic.md) gives \(3^{E_j}=-(5T_j^2)^k\bmod N_j\), where \(k=4\) or \(2\) according as \(T_j=1\) or \(2\bmod3\). This has order 10, so both value and derivative vanish. The labels are distinct since \(f(-x)<f(x)<f(-x-1)\) for positive integers \(x\). Every label in group \(g\) divisible by \(q\) must equal \(q\) by the same order argument. Hence \(v_q(W_g)=1\). If \(q^2\mid F_g\), the derivative has valuation exactly one. Otherwise the value itself has valuation one. This proves multiplicity one even when other groups have labels divisible by \(q\). When all \(A_i\ge3\), \(4\mid E_i\) also excludes 5 from \(H(1)\).

Two regression cases explain the grouping. The prime 401 divides both comparisons at \(T=\pm80\) and neither label. Similarly 133201 divides both comparisons at \(+8,+40\). Separate factors of \(H\) for those comparisons would cause a spurious derivative zero. Grouping by both valuations removes both errors. A cross-match at 101 between \(20,-2500\) disappears because the derivative is nonzero there.

## Sharing four powers

At the coordinatewise minimum of a batch, let \(X_0=2^{A_0}5^{B_0}\). Start with \(U_1=3^{X_0/2}\), then \(U_{j+1}=U_j^{X_0}\) for \(j=1,2,3\), all modulo \(P\). Raise the four components to \(1,3,5,5\) respectively. Moving from \(X\) to \(RX\) raises component \(j\) to \(R^j\). For components \(V_j\) at the new position,
\[
 3^{E(\pm RX)}=(V_2V_4)(V_1V_3)^{\pm1}\pmod P .
\]
Here \(3\) is a unit because each label is 2 modulo 3. Recursively halve the rows, starting each child at its coordinatewise minimum. Walk across the occupied columns of each row. Accumulate a pair \((v,d)\) starting at \((1,0)\) with updates \((vF_g,dF_g+vW_g)\).

The [mask](grid_aurif_pixels.bits) contains 5,232,173 occupied cells, 3,451,433 positive and 3,450,865 negative signs. The corner is \((a,b)=(95031,5)\), with \(A=625a,\ B=625b+312\). The binary count charges \(\lfloor\log_2 e\rfloor\) squarings for powering to \(e\). It omits multiplies, inversions, derivative updates and setup.

| Operation | Squarings |
|---|---:|
| Independent powers to the \(E_i\) | 2,297,311,765,014,696 |
| Shared starting powers and coefficients | 237,609,424 |
| Branch moves | 3,312,212,437 |
| Horizontal moves | 51,925,612,500 |
| Shared total | 55,475,434,361 |

Two small-field checks used every selected sign. Evaluating \(f(T)\) directly modulo \(10(q-1)\), dividing the reduced \(f(T)-1\) by 10 and multiplying value/derivative pairs gave the same results as the four-component formula and logarithmic derivative. Empty cells contribute no factor. These checks validate the formulas and indexing with small moduli. A prime-product calculation would require a common multiple of the candidate labels.

| Auxiliary prime \(q\) | \(H(1)\bmod q\) | \(H'(1)\bmod q\) |
|---:|---:|---:|
| 65,521 | 65,094 | 61,836 |
| 99,989 | 1,226 | 78,603 |

## What smaller batches cost

Assume each batch starts from scratch and uses its own fixed-width modulus divisible by every label in it. The initial powers cost at least \(4\lfloor\log_2 X_0\rfloor-1\) squarings before coefficient powers. Each nontrivial move has \(u=\log_2 R\ge625\) and costs
\[
 \sum_{j=1}^4\lfloor ju\rfloor
 \ \ge\ 10\lfloor u\rfloor
 \ \ge\ 4\lceil u\rceil
 \ \ge\ 4(\lfloor\log_2(RX)\rfloor-\lfloor\log_2 X\rfloor).
\]
Sum along a path to any occupied cell. The [size bound](grid_aurif_tower.md) gives at least \(4\cdot83{,}048{,}224-1=332{,}192{,}895\) squarings in every nonempty batch. The product of the batch moduli is divisible by the full LCM, so their bit widths sum to at least its bit length.

| Full grid, one full-width write per squaring at 320 GB/s | Product modulus | LCM modulus |
|---|---:|---:|
| Minimum aggregate width in bytes | 286,611,798,660,525 | 58,372,376,412,884 |
| Single batch, years of writes, rounded down | 1,575,571 | 320,886 |
| Any partition, years of writes, rounded down | 9,434 | 1,921 |

One 365-day year permits at most 243,027,955,188 bits of aggregate width under the path bound, enough for at most **731 pairwise coprime labels**. The mask does not establish pairwise coprimality. Any two grid labels sharing a prime divisor are both composite by the [shared-factor proof](grid_aurif_scaled.md#removing-labels-with-shared-factors).

Even allowing arbitrary shared factors, an upper bound is **296,788 labels**. In the [multiplicity-layer notation](grid_aurif_lcm.md#bounding-repeated-prime-powers-across-the-full-grid), every \(D_j\) is at most the bit budget above and at most \(5B(w,r)\) for each partition with fewer than \(j\) boxes. For any current count bound \(m\), sum these upper bounds, taking their minimum at each \(j=1,\ldots,m\). The result bounds the log of the product, which exceeds 332,192,900 times the actual count. Dividing and rounding down gives the successive count ceilings 6,902,298 → 298,828 → 296,801 → 296,788. These are optimistic limits for this particular model. They give no probability of finding a prime.

## Small controls and timings

The literal integer computation on \(\{\pm8,\pm16\}\) gave a 2,213,369-bit value and prime product 116201. On \(\{\pm4,-8\}\) it returned 5021. The original 28 rectangles covered 403 input occurrences, including 202 sharing factors, and 158 distinct labels with 13 primes.

The expanded test used every signed input with \(2\le A\le64,\ 0\le B\le15\) once, shuffled into batches of eight. Of the 252 batches, 237 contained shared factors. Both modular implementations agreed on value and derivative. Every returned product matched FLINT's primality results, covering 61 primes and 1,955 composites.

The tables show median CPU milliseconds over seven alternating-order runs, using both signs of \(X=2^{A_0}5\cdot40^i\). The larger series starts with a prime positive label. All methods construct labels during timing. The batch methods also receive the product modulus prepared in advance. Direct batch powering uses each exponent independently modulo that product. These small GMP examples measure implementation behavior at the stated sizes.

| \(A_0\) | Signed inputs | Product bits | Separate | Direct batch | Shared batch |
|---:|---:|---:|---:|---:|---:|
| 4 | 2 | 60 | 0.003 | 0.003 | 0.009 |
| 4 | 4 | 163 | 0.006 | 0.009 | 0.014 |
| 4 | 8 | 495 | 0.016 | 0.044 | 0.047 |
| 4 | 16 | 1,672 | 0.053 | 0.869 | 0.497 |
| 142 | 2 | 1,164 | 0.092 | 0.273 | 0.147 |
| 142 | 4 | 2,371 | 0.187 | 2.053 | 0.608 |
| 142 | 8 | 4,911 | 0.413 | 14.409 | 2.800 |
| 142 | 16 | 10,504 | 1.054 | 110.691 | 15.021 |

The [short-list bound](grid_aurif_lists.md) limits another way to share exact exponents. Related checks cover [fixed additive formulas](grid_aurif_cubic.md) and [common powers](grid_aurif_lcm.md).

### Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_aurif_aggregate.py
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_aurif_walk.py
~~~
