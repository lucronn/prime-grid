# A cube-root summatory calculation for the translated template

The [5,500,000-position template](grid_reciprocal_template.md) admits two exact binary readings from ordinary floor sums. Each reading occupies 23 bits. A single calculation per small index serves all 5,000 positions of one row. The longer sums use a rational line and at most three interval corrections per block. The calculation streams blocks without a table of prime counts. Its chance of returning a prime with a passing witness on a fresh draw exceeds **50.008256650%** if both readings and the final proof are completed.

The [replay](grid_reciprocal_divisor.py) reduced 195,115 divisions to 64 block calculations in a test at \(2^{72}\). This part ran about 18.7 times faster. At the small template size, producing the readings took 630 ms and direct FLINT primality checks took 0.43 ms. At prize size even the shared prefix still has over \(2^{110730944}\) indices. The full readings remain unknown.

## From a divisor count to two readings

Write \(R=qW,\ A=1+qc,\ n_d=A+R/d\) for one row. Use the template's sampling law with 1,100 independent shifts given q, \(t=5000,\ Y=150000000\). Every prime divisor of a label exceeds Y. The ordinary divisor summatory function and the bit at n are
\[
 D(x)=\sum_{j\le x}\lfloor x/j\rfloor,\qquad
 b(n)=\left\lfloor\frac{D(n)-D(n-1)}{2}\right\rfloor\bmod 2.
\]
The difference is \(\tau(n)\). A prime gives one. For a nonsquare, \(\tau(n)=2\bmod4\) requires exactly one prime exponent congruent to 1 modulo 4 and all others even, by multiplying the exponents increased by one. Thus a composite mark must be a square or have the form \(p s^2\) with p prime and \(s>1\).

Use the [binary field and decoder](grid_reciprocal_binary.md#geometric-masks) with generator \(\xi\) of order \(2^{23}-1\). For each \(h=1,3\) form
\[
 S_h=\sum_{r=0}^{1099}\xi^{hrt}\sum_{d=1}^t \xi^{hd} b(n_{r,d}).
\]
Every row uses the same two masks. The two outputs recover up to two marked ranks. Three or more may alias. Every proposal requires the [order and discriminant certificate](grid_radial_order_tree.md#certificate).

## Sharing the small indices

Put \(U=\lceil(2R)^{1/3}\rceil\) and let \(D_U(x)\) count ordered pairs of positive integers whose product is at most x and whose two coordinates exceed U. Since \(U^2<n_d\),
\[
 \tau(n_d)=2\sum_{j\le U}[j\mid n_d]+D_U(n_d)-D_U(n_d-1).
\]
The two parts may be projected independently. Take the parity of the short sum and XOR it with the parity of the last difference after integer division by two.

The term \(j=1\) contributes everywhere. For \(j>1\) skip \((j,R)>1\) since the primes of R are covered by the wheel or divide q. Skip \((j,A)>1\) as well since \((A,R)=1\). Every remaining j exceeds \(Y>t\), and there is at most one contributing d in the entire row
\[
 d=-RA^{-1}\bmod j,\qquad 1\le d\le t.
\]
Indeed \(j\mid n_d\) is equivalent to \(j\mid Ad+R\) by invertibility of d. The replay makes this lookup once per admissible j in each row.

## Computing the long sums

For \(x\ge U^2\) and \(v=\lfloor\sqrt x\rfloor\), count by the smaller coordinate and subtract the twice-counted square to obtain
\[
 D_U(x)=2\sum_{j=U+1}^{v}\lfloor x/j\rfloor-v^2+U^2 .
\]
Below \(U^2\) the count is zero. The replay adds terms with \(j<6U\) directly. At each subsequent starting index a take length \(l=\min(\lfloor a/U\rfloor,v-a+1)\), so \(x l^3\le a^3\).

Choose a continued-fraction convergent \(u/w\) of \(x/a^2\) with \(w\le l\) and \(|u-wx/a^2|\le 1/l\). The last convergent with denominator at most l has this property by the error bound involving the next denominator, or it equals the target. Put \(b=\lfloor wx/a\rfloor\). For \(0\le k<l\),
\[
 \delta_k=\frac{wx}{a+k}-(b-uk)
 =\{wx/a\}+(u-wx/a^2)k+\frac{wxk^2}{a^2(a+k)}.
\]
The last term is nonnegative and less than or equal to \(xl^3/a^3\le1\), so \(-1<\delta_k<3\). Hence \(\lfloor\delta_k\rfloor\) is one of \(-1,0,1,2\).

Write \(L_e(k)=\lfloor(b-uk+e)/w\rfloor\). The exact floor is \(L_{\lfloor\delta_k\rfloor}(k)\). Start with the sum of \(L_2\) over the block. For \(e=0,1,2\), subtract the sum of \(L_e-L_{e-1}\) on the interval where \(\delta_k<e\). The interval follows by completing the square
\[
 (2uk-B_e)^2<B_e^2+4u(a(b+e)-wx),\qquad B_e=b+e-au .
\]
A nonpositive right side gives the empty set. Otherwise use the integer square root of that side minus one and clip the resulting integer interval to \([0,l-1]\). The strict endpoint includes the correct behavior at exact multiples. Each block uses at most seven [Euclidean floor sums](proth_eta_columns.py) and three integer square roots.

A full block advances a by at least \(a/(2U)\), giving \(O(U\log x)\) blocks and \(O(U\log^2 x)\) arithmetic operations per summatory value, counting an integer square root as one operation. The label and intermediate bit widths still matter. Since \(2^{N+23}\le R<2^{N+24}\) for \(N=332192810\), one has
\[
 2^{110730944}<U\le 2^{110730945},\qquad U^2<2^N .
\]
The [earlier prime-moment table](grid_reciprocal_score.md#measuring-the-cost-of-the-reading) required a square-root number of entries. The cube-root calculation still has an exponential loop.

## Bounding composite marks

Fix q. At each d the label runs through \(1+q(c+W/d)\) with c in a full interval of length W before the admissibility condition. There are \(\varphi(W)\) admissible shifts. Use
\[
 C=W/\varphi(W)<33.54966,\qquad \log_2 W>221243969,\qquad
 q/\varphi(q)<1+2^{-492}.
\]
These follow from the [wheel and seed bounds](grid_reciprocal_wide.md). The replay uses the unrounded upper bound for C. Put \(H=2^{N+44}\) and \(L=5500000\).

For \(n=p s^2\) with p prime and \(Y<s\le 2^{100}\), the integer s must be coprime to q. The possible primes p occupy a single reduced class \(s^{-2}\bmod q\) in an interval of length \(qW/s^2\). Brun–Titchmarsh bounds the count by \(2qW/(s^2\varphi(q)\log(W/s^2))\). Divide by \(\varphi(W)\), sum over s using \(\sum_{s>Y}s^{-2}\le1/Y\), and charge all L ranks. This gives
\[
 \Pr(\text{any such mark})\le
 \frac{2LC(1+2^{-492})}{Y(221243969-200)\log 2}
 <1.604327085\cdot10^{-8}.
\]
[Montgomery and Vaughan, The large sieve](https://doi.org/10.1112/S0025579300004708)

For \(s>2^{100}\) count all occurrences of \(s^2\mid n\). For each eligible s there are at most \(W/s^2+1\) shifts in the unrestricted interval. Summing through \(\sqrt H\) gives probability at most \(LC(2^{-100}+\sqrt H/W)<2^{-72}\). This includes all squares since \(n>2^N\). Subtracting both losses from the template's success lower bound of 0.50008258255 leaves more than **0.50008256650**. This is an average over the specified sampling law.

## Checks

* All 595 divisor summatory totals, including squares and both neighbors, and 1,024 random block sums agreed with direct floor sums.
* At \(x=2^{72}\), 64 random blocks in the upper half of the summation range had 195,115 terms. Seven-run median CPU times were 0.572 ms grouped and 10.700 ms direct. These timings cover only those blocks.
* On the template control \(q=101,\ W=5040,\ t=4\), the 1,152 shifts gave 4,608 positions with 1,610 prime appearances and 93 extra marks. Each projected row agreed with an independent FLINT divisor count. The prime appearances were checked separately with FLINT.
* Pairing rows with the same permutation as the template gave 22 empty readings, 128 singleton readings and 285 double readings. All 435 eligible cases decoded exactly. The deterministic certificate accepted all 665 genuine prime appearances proposed in those cases and rejected the extras.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_divisor.py
~~~
