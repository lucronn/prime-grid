# Two binary reads of the reciprocal grid

The [fresh reciprocal grid](grid_reciprocal_density.md) admits a detector based on pairs of coprime integers. One series, independent of the sampled rows, suffices for both 23-bit readings. Its definition needs no list of large primes. The two readings identify up to two marked positions. With exact readings and the final order proof, the success lower bound for the independent 620-row draw is **50.108058839%**.

The readings remain expensive. Cutting the smaller member of each pair off at \(2^{1,000,000}\) still leaves **at least 60 composite marks with probability above 99.999996%**. This bound concerns that truncation of the series. The [replay](grid_reciprocal_binary.py) computed the detector on 6,144 small positions and checked the large-parameter probability estimates with interval arithmetic. The actual prize-size readings are unknown.

## The coefficient

Set \(B=2^{23},\ t=11200,\ W=(\prod_{p\le B}p)\operatorname{lcm}(1,\ldots,t)\). In row \(r\) use \(A=1+qc,\ R=qWk,\ n_d=A+R/d\) at \(1\le d\le t\). Each \(d\) divides W and \((n_d,W)=1\). The rank \(i=rt+d\) uses zero-based rows. If \(g=(A,R)>1\), discard that row. Since \((A,W)=1\), g divides every \(R/d\) and hence every \(n_d>A\ge g\).

Use the integer series
\[
 L(Z)=\sum_{\substack{u,v\ge1\\(u,W)=(u,v)=1}}Z^{uv}.
\]
At \(m=R+Ad=dn_d\), all prime powers supported on W must go into v. Every full prime power of \(n_d\) may go independently into u or v. Consequently
\[
 [Z^m]L=2^{\omega(n_d)},\qquad
 b_d=\tfrac12[Z^m]L\bmod 2=[n_d\text{ is a prime power}].
\]
Here \(\omega\) counts distinct prime factors. The division uses the even integer coefficient before reducing modulo two. A proper prime power also produces a mark.

For a second calculation, the bit counts unordered pairs \(u<n_d/u\) with \(u\mid n_d\) and \((u,n_d/u)=1\) modulo two. Equal members are impossible because \(n_d>1\). Initialize each mark to one for \(u=1\). For each \(2\le u\le\sqrt{R+A}\) coprime to AW, only the following residue can contribute
\[
 d=-RA^{-1}\bmod u,\qquad
 1\le d\le t,\qquad d(u^2-A)<R .
\]
Indeed \(u>B>t\), and any divisor of a label is coprime to A in an active row. The inequality chooses the smaller member. Toggle the mark if \((u,n_d/u)=1\). The literal loop reaches at least \(2^{166096416}\) at the prize height.

## Geometric masks

Let \(\xi=x\bmod (x^{23}+x^5+1)\) over the binary field. The replay checks that its order is \(2^{23}-1=47\cdot178481\). Its powers therefore exhaust the nonzero elements of this 23-dimensional quotient and the quotient is a field. In particular the 6,944,000 ranks have distinct, nonzero labels \(\xi^i\).

For \(h=1,3\) the read is the XOR of \(\xi^{hi}\) over marked ranks. To take it directly on L, lift the same polynomial quotient to coefficients modulo four. The lift of x remains invertible since the constant term is one. Sum over active rows
\[
 \sum_r [Z^{R+At}]\, L(Z)\,\xi^{h(rt+t)}
      \frac{1-(\xi^{-h}Z^A)^t}{1-\xi^{-h}Z^A}.
\]
This finite geometric sum pairs \(Z^{A(t-d)}\) with the aligned coefficient \(R+Ad\). All selected coefficients are even. Halve each coordinate of the result and reduce modulo two. Equivalently, halve the selected coefficients first and use binary Horner evaluation, as in the replay.

For one or two marks let \(x,y\) be their field labels with a zero for the missing label. From the reads \(s=x+y,\ z=x^3+y^3\) we get \(xy/s^2=1+z/s^3=a\) when \(s\ne0\). Compute
\[
 b=\sum_{j=0}^{11} a^{4^j}.
\]
The half trace satisfies \(b^2+b=a+\operatorname{Tr}(a)\). Check \(b^2+b=a\) and recover the two roots \(sb,s(b+1)\). Discard zero padding. A scan of the successive powers of \(\xi\) converts the roots to ranks and rejects out-of-range results. With \(s=0\) the only valid low-count reading is \(z=0\), which represents the empty grid.

Three marks can imitate two. For example, ranks \(1,2,60\) give the same reads as \(975059,1152362\). Each proposed position requires the [order and discriminant proof](grid_radial_order_tree.md#certificate).

## Proper powers on a fresh draw

Use the [two-position probability calculation](grid_reciprocal_score.md#probability-and-compact-sampling) with independent rows. Write \(X=2^N,\ N=332192810,\ H=2^{N+44}\). The point probability of any integer at any position is below \(q/X\), where \(q<2^{110948864}\). There are at most
\[
 \sqrt H+(N+44)H^{1/3}<2\sqrt H
\]
proper powers up to H. Across all ranks the chance of even one is below \(2^{-55147495}\) by a union bound. Subtract this loss, the sampler loss \(2^{-38}\) and the witness loss \(2^{-470}\) from the lower bound for one or two singleton rows with the others empty. The result exceeds 0.50108058839. This uses the specified draw before observing any labels.

## Why the million-bit cutoff misses the required sparsity

Stop the unordered toggle loop at \(Y=2^{1000000}\). Every label with no prime divisor through Y in an active row keeps its initial mark. The argument below lower-bounds the number of such rows, including rows whose surviving marks are composite.

Fix the seed product q and a shift A. For each prime \(B<p\le Y\) outside q, a label forbids one residue of k, namely \(-Ad/(qW)\bmod p\). Two distinct positions in a row forbid two residues, or one if \(p\mid A\), since \(t<B\). Denote the number by \(m_p\). The k interval has length \(K>2^{209130445}\).

First compare survival to the independent product \(\prod_p(1-m_p/p)\). Let \(M(z)=\prod_{p\le z}(1-1/p)^{-1}\) and \(C=M(B)\). The wheel computation gives \(28.39506469136679326679<C<28.39506469136679326680\). The bounds \(M(Y)=e^\gamma\log Y(1\pm0.2/\log^2Y)\) give \(\sum m_p/p\le 2\log(M(Y)/C)<22\). [Wheel calculation](grid_reciprocal_density.py) · [Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

The Bonferroni partial sums at orders 159 and 160 bracket survival in either model. For the product model their gap is at most \(22^{160}/160!<2^{-232}\). For each intersection of j primes, the Chinese remainder theorem gives at most \(2^j\) prohibited simultaneous classes, with rounding error at most \(1/K\) per class. Either partial sum differs from the product-model partial sum by at most \(161(2Y)^{160}/K<2^{-49130000}\). Write \(\epsilon\) for the sum of these two errors. This avoids assuming a complete period of all the primes through Y.

For one position the product r lies between
\[
 r_- = C/M(Y),\qquad r_+ = (1+2^{-492})C/M(Y)
\]
because removing the primes of q costs at most \(q/\varphi(q)<1+2^{-492}\). For a pair the product is at most \(r^2 J(A)\), where \(J(A)=\prod_{p\mid A,\ p>B}p/(p-1)\). The [shift average](grid_reciprocal_density.md) gives \(\mathbb E J(A)<1+2^{-21}\).

If an excluded row has a surviving label, a common prime divisor of A and k must exceed Y. Since \(A<2^{123062389}\), this costs at most
\[
 \delta=\frac{123062389}{1000000}(Y^{-1}+K^{-1})
\]
per row. By the first two inclusion-exclusion terms the chance of an active row with at least one surviving position is at least
\[
 t(r_- -\epsilon)-\binom t2\left(r_+^2(1+2^{-21})+\epsilon\right)-\delta
 >0.22442758 .
\]
The replay uses outward bounds for \(r_-\) and \(r_+\). Conditional on q the 620 rows are independent. Their expected number with such a survivor is at least \(\mu=139.1451\). The chance of fewer than 70 is at most \(\exp(-(\mu-70)^2/(2\mu))<3.46\cdot10^{-8}\).

For a good q a row has a prime with probability at most \(t a_+\), using the [single-position upper bound](grid_reciprocal_density.md). The chance of 11 or more such rows is at most \(\binom{620}{11}(ta_+)^{11}<4.17\cdot10^{-9}\). Adding both failure bounds and \(2^{-38}\) for the sampler gives less than \(4\cdot10^{-8}\). Outside these events at least 70 rows have a marked survivor and at most ten contain any prime. Thus at least 60 different rows carry spurious marks. This obstruction applies to early stopping, leaving open other ways of grouping the omitted pairs.

## Replay

For \(B=5,\ t=4,\ W=360,\ q=7\), the replay used every admissible c and \(1\le k\le16\). Direct series coefficients, the smaller-member loop and independent prime and prime-power checks agreed on 6,144 positions. The active rows included all 2,939 primes and 70 additional proper powers. The common-divisor check skipped 60 positions.

| Marks in one row | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| Rows | 88 | 407 | 603 | 356 | 82 |

All 1,098 rows with at most two marks decoded exactly. The field checks also covered 505 empty, singleton and paired sets of full-grid ranks and the three-mark collision above.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_binary.py
~~~
