# Computing a second power from a stream of base-3 checkpoints

For prime exponent \(p\ge5\) put \(M=2^p-1\), \(E=(2^p-2)/(2p)\). We want the [prime and cofactor screen](phase.md) \(Y=3^E\bmod M\) while a standard probable-prime test generates \(R_i=3^{2^i}\bmod M\).

At \(p=337223773\), folding 2,048 raw states including the seed leaves 11 residues, 463,682,692 bytes. The model gives **0.14435% additional arithmetic** for the entire second power, about **693 times less work** than computing it from scratch. It still charges one full ordinary probable-prime run. The following construction requires raw states at particular steps. Ordinary stored proof records have different weights and a separate limitation below.

## Integral splitting

Initialize \(n_0=p,\ c_0=2,\ d_0=2\). For each level \(i=1,\ldots,k\), let
\[
 b_i=2^{n_{i-1}\bmod2},\quad n_i=\lceil n_{i-1}/2\rceil,\quad
 d_i=b_i d_{i-1},\quad X_i=2^{n_i}.
\]
Use \(X_0=2^p\). Choose \(c_i=d_i(p+(2^{n_i-\log_2 d_i}\bmod p))<X_i\). Thus \(d_i\mid c_i\) and \(c_i\equiv X_i\bmod p\). Stop before this size check fails. Put
\[
 t_i=\frac{X_i-c_i}{p d_i},\qquad
 a_i=\frac{c_i^2-b_i c_{i-1}}{p d_i}.
\]
Both quotients are integral because \(X_i^2=b_i X_{i-1}\), \(d_i=b_i d_{i-1}\) and \(p\) is odd. They are positive for these choices. The telescoping identity is
\[
 t_0=E,\qquad t_{i-1}=a_i+(X_i+c_i)t_i.
\]
Define \(A_0=3,\ A_i=A_{i-1}^{X_i+c_i}\bmod M\). Then
\[
 \boxed{Y=A_k^{t_k}\prod_{i=1}^k A_{i-1}^{a_i}\bmod M.}
\]
Only \(t_k\) has a long exponent. The exact arithmetic holds on composite inputs too. The endpoint check \(9Y^{2p}=R_p\bmod M\) detects some errors, though multiplying \(Y\) by 2 also passes it. A matching endpoint alone cannot establish the correct phase.

## A single ordered pass

For the prefix of length \(j\) take all checkpoints at subset sums of \(n_1,\ldots,n_j\). Pair a value \(u\) at step \(r\) with \(v\) at \(r+n_j\) by returning \(u^{c_j}v\bmod M\). This multiplies its exponent by \(X_j+c_j\). Continue with levels \(j-1,\ldots,1\). The root is \(A_j\).

The spans satisfy \(n_i>\sum_{\ell>i}n_\ell\) in the tested schedules. This makes the subset sums distinct and orders them by their inclusion bits with \(n_1\) most significant. One pass over the full list supplies every prefix tree by skipping entries with nonzero low bits. Each tree retains at most its depth in partial values, and the implementation uses a separate stack for every prefix. Eleven stored results suffice once construction finishes. Retaining all 2,048 raw inputs instead would take 86,329,286,656 bytes. Streaming still needs temporary arithmetic and stack space.

In this implementation level \(i\) costs \((k-i+1)2^{i-1}\) powers by \(c_i\) followed by one multiplication each. At depth 11 the model counts 142,562 squares and 61,414 products for construction. Recombination and the endpoint check cost another 165,020 squares and 82,155 products. The direct baseline is 337,223,743 checked steps, granting multiplication by 3 at no extra charge. The product price is the [earlier Mac ratio](../../yields.json) of about 1.2481 square equivalents. Binary powering gives the operation counts. These are arithmetic projections before memory traffic and error checking of the new path. No prize-sized run has supplied the 2,048 checkpoints.

[Implementation](fold.py) · [Cost curves](fold.json) · [Small benchmarks](fold_bench.json) · [Benchmark source](fold_bench.py)

* Integer reconstruction and direct modular powers agreed on 136 input/depth checks. Feeding the recovered \(Y\) into the [giant-step search](giant.py) recovered the full output of all 13 complete and five targeted interval controls.
* On one low-priority Apple M4 CPU thread, two runs per method in direct, folded, folded, direct order used 16 states in memory. At the prime exponent 21,701 the additional power took 0.0711 seconds on average versus 0.7301 seconds from scratch. At exponent 21,713, where the Mersenne number is composite, it took 0.0880 versus 0.8271 seconds. The original chain took 0.833 and 0.937 seconds respectively. The short timings exclude that original chain and the independent Lucas–Lehmer controls. No Colab session was used.

## What conventional PRP proofs contain

For a single group of a [GIMPS v2 proof](<../../../../../../eff-prime-search/verify_prp_proof.py>), let \(h=\lceil p/2\rceil,\ A=2^h\), and let \(c\) be the first 64-bit challenge. Grant the seed, endpoint and first midpoint, with exponents \(1,A^2/2,A\). The verifier forms a new left residue with exponent \(A+c\), so every later midpoint exponent is a multiple of \(A+c\).

Suppose we synthesize the **exact integer exponent** \(E\) from the supplied exponents using binary products, free inversions and parallelism, with depth \(D\). Its expression has sum of absolute coefficients at most \(2^D\) by induction. Write
\[
 E=u+vA+wA^2/2+(A+c)z.
\]
Multiplying by \(4p\) and reducing modulo \(A+c\) shows that
\[
 c^2-4-4p(u-cv)-2pc^2w
\]
is a multiple of \(A+c\). If \(c^2\not\equiv4\bmod p\), this integer is nonzero. Its magnitude is at most \(|c^2-4|+2p\max(2,2c,c^2)2^D\). Thus the depth is at least \(h-\operatorname{bitlength}(p)-132\), regardless of the later challenges. This bound concerns exact exponent combinations from one proof. It leaves open arithmetic using the unknown group order, other auxiliary records and direct field operations.

For multiple sequential groups of lengths \(m_i\) totaling \(p\), write \(H_i=\lceil m_i/2\rceil,\ A_i=2^{H_i},\ B_i=2^{m_i},\ b_i=A_i^2/B_i\), with first challenges \(c_i\). Normalize each group's exponents relative to its starting exponent. Its contribution is
\[
 v_i=u_i+w_i A_i+z_i B_i+(A_i+c_i)y_i .
\]
Assume that each normalized record has size at most \(B_i\). This holds for groups of at least 131,072 squarings and at most 12 rounds. In round \(j\) the midpoint exponent is \(2^{s_j}\prod_{\ell<j}(2^{s_\ell}+h_\ell)\), with \(s_\ell=\lceil m_i/2^\ell\rceil\) and \(0\le h_\ell<2^{64}\). The earlier spans are at least 64, so its binary logarithm is at most \(m_i-m_i/2^j+2j-1<m_i\).

From \(E=\sum_i v_i\prod_{j<i}B_j\) the integer carries satisfy \(T_0=2,\ B_iT_i=T_{i-1}+2pv_i,\ T_{\rm last}=1\). Indeed every prefix numerator is divisible by the corresponding product of \(B_i\)'s after moving the remaining terms to the other side. Each \(|T_i|\le2+2p2^D\) using the shared coefficient budget and the normalized size bound. Every \(T_i\) is nonzero modulo \(p\). Multiplying each carry equation by \(b_i\) and substituting \(-c_i\) for \(A_i\) gives a multiple of \(A_i+c_i\),
\[
 c_i^2T_i-b_iT_{i-1}-2p\bigl(b_i(u_i-c_iw_i)+c_i^2 z_i\bigr).
\]
Modulo \(p\) it equals \((c_i^2-A_i^2)T_i\). Unless \(c_i\equiv\pm A_i\bmod p\), its absolute value is at least \(2^{H_i}\). The carry and coefficient bounds give an upper bound \(2^{132}p2^D\), so \(D\ge H_i-\operatorname{bitlength}(p)-132\) for each such group. The dedicated weights used above deliberately satisfy the necessary congruences. They serve a different purpose from random verification challenges.

## Checks against stored files

[File checker](archivefold.py) · [File hashes and bounds](archivefold.json)

The four local v2 files at exponents 1,279, 1,283, 2,203 and 786,433 all failed the exceptional congruence. At the first three the complete record values matched their advertised powers independently. The midpoint reconstruction agreed with the streamed algorithm at depths 1, 3 and 5. At 786,433 the checker projected all 11 records modulo the independently verified factor 224,919,839. The depth bound from the actual challenge is 393,071 and the ordinary two-block split uses at most 393,217 bits per exponent. Another 720 signed-coefficient checks covered the carry equations.

Of 2,661 exponents in the [archived report pages](../../projections/audit.json), file sizes and metadata were consistent with one group only on 1,780, two only on 359 and both layouts on five. Another 517 had neither qualifying layout. The metadata count establishes neither availability of the underlying records nor the challenge values on those files. The bounds for those files are conditional.

Run in this directory with Python 3.12.

    uv run --no-project --python 3.12 --with python-flint python -B fold.py
    uv run --no-project --python 3.12 --with python-flint python -B archivefold.py
    uv run --no-project --python 3.12 --with python-flint --with gmpy2 python -B fold_bench.py
