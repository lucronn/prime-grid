# One batch order test and a 25-bit prime location

For the [6,450,191 remaining candidates](grid_heritage_window.md), a quotient of two gcds isolates a product of proven prime labels. If exactly one label is present, a **25-bit residue of the quotient** determines its index. If at most two are present, one **309-bit residue** determines both. Computing the quotient remains expensive. On eight smaller numbers with the actual 159-bit bases, the pooled test took 5.65 times as long as individual tests.

[Batch test and decoder](grid_heritage_batch.py) · [Cost of sharing powers](grid_heritage_window.md#can-regrouping-the-long-powers-put-them-under-one-year) · [Alternate grid with a deterministic base](grid_heritage_variants.md)

## Isolating prime labels

Use any nonempty subset of distinct multipliers from the grid
\[
 W=273992304024574539740328983693440,\qquad D=2^{21},\qquad
 41974809\le t<50363417,\qquad N_t=1+(Wt^2)^D.
\]
Write \(T=\operatorname{lcm}_t t,\ H=\operatorname{lcm}_t N_t\) and \(E=(WT^2)^D\).
For each prime power \(\ell^e\parallel W\) take
\[
        C_\ell=\ell^{\nu_\ell(E)-eD/2+1}.
\]
From one seed g compute
\[
 Z=\gcd(H,g^E-1),\qquad
 G=\frac{Z}{\gcd\left(Z,\prod_{\ell\mid W,\ \ell\ {\rm prime}}
                                  (g^{E/C_\ell}-1)\right)} .
\]
A balanced tree first computes \(g^{E/\prod C_\ell}\bmod H\). For each fork raise the shared value to the product of the opposite subtree's exponents. This supplies all fifteen powers \(g^{E/C_\ell}\). Raise one leaf to its omitted exponent for Z.

**Claim.** G is exactly the product of prime labels for which g is a unit of order divisible by \(F=W^{D/2}\).

For a prime \(q\mid Z\) the order of g modulo q divides E. The \(\ell\) term removes q precisely when this order has \(\ell\)-valuation below \(eD/2\). It removes q to its full multiplicity in Z. Indeed \(q\nmid W\) and the geometric sum dividing \(g^E-1\) by \(g^{E/C_\ell}-1\) is \(C_\ell\bmod q\), a unit when the denominator vanishes modulo q. This covers prime powers and repeated factors across labels.

Every remaining q satisfies \(q=1\bmod F\). If it divided a label properly, then
\[
 N_t=(1+uF)(1+vF)=1+F^2 t^{2D},\quad u,v\ge1.
\]
It follows that \(F\mid u+v\), hence \(t^{2D}=uv+(u+v)/F\ge u+v\ge F\). But \(W>t^4\), a contradiction. A prime label consequently occurs once and cannot divide another label. Its order divides \(N_t-1\mid E\), proving the claim.

A prime can be missed with a fixed g. For a uniform residue modulo a prime \(N_t\), the probability of being zero or having insufficient order is at most
\[
 \frac1{N_t}+\sum_{\ell^e\parallel W}
       \ell^{-(eD/2+2D\nu_\ell(t)+1)}
\]
by cyclicity. A single uniform 333,295,293-bit seed gives each residue at most twice its uniform mass for every t, since every label fits that width. There are 15 terms and \(\ell^e\ge5\) throughout W. Even after summing over \(2^{23}\) positions, the miss probability is below \(2^{-2400000}\). The bound assumes fresh uniform randomness. It concerns detecting existing prime labels and gives no existence guarantee.

## Extracting the locations

The bit length of G distinguishes zero, one, two or at least three prime labels. Each has binary logarithm between 332,192,809 and 333,295,293, so these size ranges are disjoint. If three or more occur, one can rerun on halves and retain a nonempty half with the same seed.

### One label

Let \(q=16787807\), a prime congruent to three modulo four. The replay checks \(q\nmid W\), and \(5q/2<t<3q\) ensures \(q\nmid t\). For one selected label put
\[
 y=\left((G-1) W^{-D}\right)^{7900890}\bmod q .
\]
Here 7,900,890 is the inverse of \(2D\bmod (q-1)/2\), so \(y=\pm t\bmod q\). For the least nonnegative y the answer is \(t=2q+\max(y,q-y)\).

### Up to two labels

Take M to be the product of the 24 primes \(p\ge311\) for which \(p-1\mid 2D-4\) and \(p\nmid W\). The product has 309 bits. Put \(A=W^D\bmod M\). At each p,
\(t^{2D}=t^4\bmod p\), including when p divides t. Therefore
\[
       (G-1)A^{-1}=S+AP\bmod M,\qquad
       S=t_1^4+t_2^4,\quad P=t_1^4t_2^4,
\]
where absent positions use zero. A Euclidean remainder calculation supplies positive k and b with \(kA=b\bmod M\). For \(V=50363416^4\) the replay checks
\[
 \gcd(k,b)=1,\qquad 2V<b,\qquad 2kV+bV^2<M .
\]
Thus the least residue of \(k(G-1)A^{-1}\bmod M\) equals \(X=kS+bP\) as an integer. Obtain \(S=k^{-1}X\bmod b\) and \(P=(X-kS)/b\). The roots of \(x^2-Sx+P\) are the fourth powers. The decoder verifies the discriminant, fourth roots, interval and the input residue.

### What the projection requires

The needed quantity is the residue of the final quotient. Reducing the bases and inputs first loses information. For a reduced positive control with the actual W, \(D=8,\ t=41974840\), let \(n=N_t\). Seed three gives \(G=n\), with \(G\bmod16787807=404613\). Set \(g'=1+n(2n^{-1}\bmod16787807)\). The seed, powers and original integer differences have the same residues at that small prime as for seed three. Now \(g'=1\bmod n\), giving \(G=1\). Both cases were computed directly.

## Measurements and limits

* In 32 batches of eight smaller numbers, 27 batches had shared divisors. Base three recovered all 15 FLINT primes among 256 labels. Five seeds were checked against independent single-label powers and a trivial seed returned one.
* For the eight multipliers 41,974,837 through 41,974,844, \(D=8\) and the original W, the batch and individual proofs both returned the primes at 41,974,840 and 41,974,842. All six other labels gave explicit Fermat failures. Across six alternating trials the median times were 69.74 ms pooled and 12.34 ms individual on a single Apple M4 thread.
* The target-degree decoders recovered all 64 planted single locations and all 2,081 zero-, one- and two-label products formed from them. These controls use small modular powers to test the readout with known positions.
* In the actual surviving set, the distinct largest prime factors of t contribute at least 31,571,992 bits to \(\log_2 T\). Therefore \(\log_2 E\) exceeds **132,422,532,333,568**. Even an implicit description of E leaves that many direct multiplication-chain stages by exponent doubling. The [write bound](grid_heritage_window.md#can-regrouping-the-long-powers-put-them-under-one-year) also applies to breaking the work into many smaller exponent groups.

The [alternative family](grid_heritage_variants.md) brings the exponent down to 464,910,132 bits for 277,813,504 labels by using smooth multipliers. Its common modulus still makes direct evaluation too expensive. The [Frobenius calculation](grid_heritage_frobenius.md) checked a possible faster single-label filter. Its aggregate predictions hold at composites too.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_batch.py
~~~
