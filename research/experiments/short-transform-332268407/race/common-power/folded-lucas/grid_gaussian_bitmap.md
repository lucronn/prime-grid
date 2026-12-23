# Every prime position from one window of a shared gcd

A redesigned family has 8,388,608 distinct integers of **100,000,001 through 100,000,006 decimal digits**. Given the prime-product gcd D defined below, 28 consecutive bits detect whether it contains any prime. A 4,325,376-byte window recovers the entire bitmap for any number of hits, without subdivision. The [previous readout](grid_gaussian_shared.md) identified up to two positions from 213 bits.

The full-size decoder recovered **all 8,388,608 supplied bits in 0.51 CPU seconds** in a synthetic test on one low-priority thread. The actual elliptic sequence, gcd and decoder ran together on 144 smaller labels and recovered all seven primes, including three in one batch. The full-size gcd is unknown. [Replay](grid_gaussian_bitmap.py)

## Construction

Take
\[
 r=20,\quad T=2^r,\quad R=2^{33},\quad s=83090433,\quad F=2^s,
 \qquad W=\prod_{5<p\le 2^{25}}p,\qquad L=FW .
\]
The product for W uses primes. For \(0\le h<8,\ 0\le t<T\) set
\[
 \begin{aligned}
 \beta_h&=30\cdot2^h+(30\cdot2^h+1)i,\qquad d_j=15R^{2^j},\\
 \alpha_{h,t}&=\beta_h\prod_{j=0}^{r-1}(1+i\epsilon_j d_j)=a_{h,t}+ib_{h,t},\\
 \pi_{h,t}&=1+L\alpha_{h,t},\qquad N_{h,t}=|\pi_{h,t}|^2 .
 \end{aligned}
\]
Here \(i^2=-1\) and \(\epsilon_j=+1\) for a set bit j of t and \(-1\) otherwise. Every rotation is one modulo 15, so \(\alpha=i\bmod15\). Also \(L=4\bmod15\), hence \(N=2\bmod15\). Each label is one modulo L. Thus every label avoids every prime through \(2^{25}\).

Write \(C=\prod_j(1+d_j^2)\) and \(H=C\operatorname{lcm}_{h}|\beta_h|^2\). The same odd integer H is a multiple of every \(|\alpha|^2\). Interval arithmetic gives \(\log_2 C=69206106.27562\ldots\), and the digit counts in order of h are
\[
 100000001,\ 100000002,\ 100000003,\ 100000003,\
 100000004,\ 100000004,\ 100000005,\ 100000006 .
\]
The leading terms \(L^2 C|\beta_h|^2\) suffice since the decimal-log corrections are below \(2^{-90}\). In particular \(\log_2 N<332192827<4(s-2)\). Distinctness also follows from the decoder by supplying singleton products.

## A common prime criterion with a larger coefficient range

Use the [elliptic sequence](grid_gaussian_shared.md#computing-the-common-integer) on
\(E:y^2=x^3-225x,\ P=(60,450)\), with the common starting scalar **WH**. Write V for the final recurrence denominator. For primes \(q>5\),
\[
                  q\mid V\quad\Longleftrightarrow\quad [LH/2]P=(0,0)\pmod q .
\]
On a prime label, the [Frobenius argument](grid_gaussian_shared.md#forward-construction-at-a-prime-label) applies with \(C\) there replaced by \(|\alpha|^2\). Enlarging the scalar by the odd integer \(H/|\alpha|^2\) fixes the point of order two. Thus every prime label divides V.

The old sufficient condition \(F>16W^2|\alpha|^2\) fails here. Instead put \(G=F/2\). If \(q\mid V\), all of \(E[G]\) is rational over \(\mathbf F_q\) and q splits in the Gaussian integers. Indeed, \(J=[WH]P\) has order F, and doubling to \((0,0)\) gives the square root of −1. For any relation \([u+iv]J=O\), divide u and v by their common power \(2^e\), then multiply by the conjugate of the remaining Gaussian integer. Its norm has two-adic valuation at most one, forcing \(e\ge s-1\). Hence \(2J,2iJ\) generate \(E[G]\). [Stronger torsion result](grid_gaussian_symbol.md)

Write the Frobenius at q as a Gaussian integer \(\gamma\) of norm q. To see this, orient a Gaussian factor of q to have zero differential and degree q. Its endomorphism is Frobenius up to one of the four Gaussian units. Since Frobenius fixes \(E[G]\), the independence of \(2J,2iJ\) gives \(\gamma=1\bmod G\) in both coordinates. The conjugate satisfies the same congruence. If \(q\mid N\), one of the two divides \(\pi=1+L\alpha\), and the complementary Gaussian factor is also one modulo G. Every nonunit congruent to one modulo G has norm at least \((G-1)^2\). A proper split would imply
\[
                N\ge (G-1)^4>2^{4(s-2)},
\]
which is impossible. The only prime factor shared with V is consequently an entire prime label. A prime label divides no other label, by the same argument and distinctness.

For any subset of positions the exact identity is
\[
             D=\gcd\left(V,\prod N_{h,t}\right)=\prod_{N_{h,t}\ {\rm prime}}N_{h,t}.
\]

## A 28-bit existence test and the full bitmap

Put \(f_{h,t}=1\) if the supplied product contains that prime, zero otherwise. Let
\[
 A_t=\sum_h 2^h f_{h,t},\qquad c_t=\sum_h f_{h,t}.
\]
The following decoding works for **arbitrary** binary selections, using D equal to the product of the selected labels. In particular it applies to the prime product. Since \(s>33T\), expanding modulo \(L^2\) gives the exact window
\[
 Z=W^{-1}\left\lfloor\frac{D}{2^{s+1}}\right\rfloor
     =\sum_{h,t}a_{h,t}f_{h,t}\pmod {R^T}.
\]
The inverse is modulo \(R^T\). Since \(a_{h,t}=30\cdot2^h\bmod R\), there is also a much smaller observable
\[
 (15W)^{-1}\left\lfloor D/2^{s+2}\right\rfloor\bmod 2^{28}
             =\sum_t A_t .
\]
The largest sum is \(255\cdot2^{20}=267386880<2^{28}\). It vanishes exactly for the empty set. It is a weighted sum, so the ordinary count comes from the complete bitmap.

For mask m write \(k=\operatorname{popcount}(m)\), \(J_{mt}=(-1)^{\operatorname{popcount}(m\mathbin{\&}t)}\). In the Gaussian product the coefficient at \(R^m\) selects exactly the factors indicated by the set bits of m. The product of their signs is \((-1)^kJ_{mt}\). Therefore
\[
 Z=\sum_{0\le m<T}R^m\,b_k X_m\bmod R^T,\qquad
 b_k=(-1)^{\lfloor k/2\rfloor}15^k,\qquad
 X_m=\sum_t J_{mt}\big(30A_t+[k\text{ odd}]c_t\big).
\]
All multipliers are odd. \(X_0\le7650T<R\). For \(m\ne0\) each row is balanced, so \(|X_m|\le7658T/2< R/2\). Recover the unsigned first coefficient, then each signed coefficient by centering modulo R. At each step subtract the **entire** \(b_k X_m\) before shifting. The replay streams the 33-bit digits, keeping the carry separately. Newton lifting of the odd inverse cut the measured decoder time from 9.43 seconds to 0.51 seconds on the same synthetic case.

Apply the Walsh transform a second time. Odd-weight frequencies give the antisymmetric part under bitwise complementation, hence
\[
       \frac1T\sum_m J_{mt}X_m=30 A_t+\frac{c_t-c_{T-1-t}}2 .
\]
The error has magnitude at most four and adjacent byte levels are 30 apart. Rounding recovers every byte and identifies every position. All transform intermediates fit signed 64-bit integers. The same singleton product cannot decode to two different indices, proving distinctness.

## Verification

With \(W=323323\) the full gcd and decoder produced the following bytes. Each byte t uses bit h for one label. FLINT classified all 144 labels independently. A separate affine elliptic calculation confirmed the terminal condition on all seven primes.

| r | s | Decoded bytes | Primes |
|---:|---:|---|---:|
|1|71|0, 0|0|
|1|73|2, 0|1|
|1|79|128, 16|2|
|2|141|0, 0, 0, 0|0|
|2|143|1, 0, 0, 0|1|
|2|149|4, 4, 0, 2|3|

The six elliptic runs took 0.366 CPU seconds total excluding the separate checks. For the synthetic full-size test I supplied 4,195,328 hits using Boolean quadratics in disjoint bit pairs. Summing the four signed rotations for each pair built the input window independently of the Walsh decoder. The separately generated bitmap and the decoded bitmap agreed byte for byte, with weighted sum 133,680,640 and SHA-256

~~~text
ea363dc532893df4cfff50fe9a7568d1fde2b2eecf5be291a454cba60bbed6c7
~~~

## How much of the inputs can be identical?

For each actual label \(N=(1+La)^2+L^2b^2\) construct two nearby composites by replacing b with \(b+\delta\), leaving a fixed. Take \(q=33554509,\ u=10659830,\ u^2=-1\bmod q\). Choose \(\delta=30v\) such that
\[
              b+\delta=u(a+L^{-1})\bmod q,\qquad 1\le v\le q .
\]
Use \(30(v-q)\) for the second change. Both labels are divisible by q and still avoid all primes through \(2^{25}\). In the zero-change case the original is already composite. The replay verifies the forced divisibility on all 8,388,608 positions and finds exactly one original hit at \(h=1,\ t=194367\). At this position \(a,b,L\) reduce to 15,574,085, 33,371,320 and 26,964,261 modulo q.

Every change preserves the label modulo \(120L^2\) because b is odd. All controls remain below \((G-1)^4\), so the Gaussian exclusion proves their gcd with the **same V** is one. At reduced size I repeated the construction with \(q=29,\ u=12\) and checked all six control gcds directly.

The perturbations also preserve extensive leading information. Each \(|\alpha|>2^{34603058}\), and \(|\delta|<2^{30}\), so the relative change of a label is below \(2^{-34603025}\). Each b has large magnitude since the product of rotations divided by its leading term differs from one by at most \(\exp(\sum 1/d_j)-1<2^{-35}\), and \(|\operatorname{Im}\beta_h|\ge|\beta_h|/\sqrt2\). The two changes thus bracket each label. In any subset of at most \(2^{23}\) labels, the products of the lower and upper replacements differ from the actual product by less than \(2^{-34603001}\) in relative terms. At least one shares its first **34,603,000 binary digits**, since each deviation is less than half a leading-digit bin. Both share its last **166,180,869 binary digits**.

For any batch containing a prime there is therefore an all-composite comparison with the same V and both indicated ends of the input product. This limits a general method using just those observations. The comparison labels lie outside the eight specified rotations, so a method exploiting the exact index list or additional middle digits remains open.

## Work still needed

At prize size the starting scalar WH has 117,609,164 bits and the recurrence has 166,180,862 steps. The direct product of all labels occupies over 348 TB. Even one write of a full product-width residue per step at 320 GB/s would cost more than 5,736 device-years, before the starting scalar or arithmetic. The 28-bit quantity is on the **output** of the gcd. Computing it cheaply is still the missing step.

A [separate screen](grid_gaussian_approx.md) on the previous Gaussian grid removed 5,672 more candidates. A [multiple-seed experiment](grid_gaussian_seeds.md) and a [reciprocity test](grid_gaussian_symbol.md) address other ways to obtain the gcd.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_gaussian_bitmap.py
~~~
