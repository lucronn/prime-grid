# Computing both parity queries from a lifted trace

A single lifted trace polynomial gives the full weight polynomial by
squaring each coefficient separately. The two answers can then be
read with one linear congruence or with a sequence of cyclic squares.
The latter also handles every later query in the signed-label search.

[Replay](grid_code_inverse.py) · [Original coefficient](grid_igusa_code.md) ·
[Independent binary circuit](grid_code_resultant.md) ·
[Cancellation in a single output coefficient](grid_carry_window.md)

## Recovering the weights

Let \(D=2m+1\), \(q=2^D\), \(N=q-1\), \(K=(N-1)/3\) and
\(2\le r\le D-2\). Work over \((\mathbf Z/2^r)[X]/(X^N-1)\).
At the Teichmüller lift of each \(a\in\mathbf F_q^\times\), the
polynomial \(H_0=\sum_{i=0}^{D-1}X^{2^i}\) reduces to \(T(a)\), the
binary trace. Perform \(\lceil\log_2 r\rceil\) updates
\[
                         H\gets H^2(3-2H).
\]
Each update squares the error ideal at both zero and one, so the
result has exactly the integer values 0 and 1 at precision \(r\).
At prize size this uses 56 cyclic multiplications. One such
multiplication already has an enormous ambient dimension.

Write \(H_i=[X^i]H\) and form \(W_i=N H_i^2\bmod 2^r\) with ordinary
scalar squaring. Multiplicative convolution of \(H([u])\) with
\(H(X/[u])\), summed over the \(N\) roots, keeps only equal indices.
Therefore \(W([a])=w(a)\), the number of \(u\) with
\(T(u)=T(a/u)=1\). The [class-number formula](grid_igusa_code.md)
makes each required answer the coefficient at \(K\) in a mask of
these integer weights.

In the full 2-adic lift, \(\nu_2(H_i)=s-1\), where \(s\) is the
binary weight of \(i\) for \(0<i<N\), and \(s=D\) at \(i=0\).
To see the lower bound, square the initial trace repeatedly.
Every diagonal term doubles the exponent cyclically, preserving its
weight. Every pair of different exponents contributes an extra
factor two, and cyclic carrying can only reduce weight. These
squares converge to the same idempotent. Frobenius rotation gives
\(H_{i/2}=H_i\), dividing indices modulo \(N\). For \(s>1\) the
diagonal contribution in \(H=H^2\) vanishes modulo \(2^s\).
Terms with any carry vanish there too. By induction on \(s\), the
remaining \(2^{s-1}-1\) unordered partitions into two nonempty
subsets each contribute \(2^{s-1}\bmod2^s\). For index zero the
partition is of the full set of \(D\) bits, with the same count.
The weight-one case follows from the initial trace. Hence
\(\nu_2(W_i)=2s-2\) and at \(r=166096393\) every index of
weight at most 83,048,197 survives.

## Two masks in a single congruence

Write \(L=2^r\), \(g_c([a])=[w(a)=-cL/4\bmod L]\) for \(c=1,3\).
Adjoin \(\omega^2+\omega+1=0\), and solve
\[
           (W-L/4+(L/2)\omega)Y=L/2\bmod L .
\]
At each root the coefficient of \(Y\) has valuation at most \(r-1\)
because the nonrational component has that valuation. A solution
exists and its mod-two value is unique. At \(w=3L/4\bmod L\) the
leading unit is \(1+\omega\), giving \(Y=\omega\bmod2\). At
\(w=L/4\bmod L\) it gives \(Y=\omega^2\bmod2\). Elsewhere \(Y\)
is even. The evaluations interpolate because \(N\) is a unit and
the roots are distinct modulo two. One can choose the lift to be
constant on each weight class. Thus
\[
                   Y\bmod2=\omega g_1+\omega^2g_3 .
\]
These two basis elements give both binary answers at index \(K\).

There is a size limitation for linear combinations of the equations.
A vector of multipliers recovering \((L/2)Y_K\) as an identity in
the unknown vector \(Y\) must solve the transposed congruence with
right side \((L/2)X^K\). Reversing the cyclic kernel gives the
same solution support modulo two, reflected and translated. Its
nonzero evaluations are the union of the two disjoint classes.
The [support bound](grid_igusa_code.md#why-explicit-expansion-fails-at-both-ends)
therefore gives more than \(2^{166096338}\) nonzero multipliers at
prize size. This restriction concerns explicit universal linear
combinations. A computation tailored to the fixed right side can
exploit cancellations.

## Reading successive digits

Put \(\delta(t)=(t-t^2)/2\), \(x_0=W\) and
\(x_{i+1}=\delta(x_i)\bmod 2^{r-i-1}\) using cyclic squaring.
The differences have even coefficients since evaluation gives
ordinary integers modulo two. Let \(y_i=x_i\bmod2\). If two integers
differ by a multiple of two, applying \(\delta\) decreases the
valuation of the difference by exactly one. Thus the first \(h\)
digits are a bijective code for the residues modulo \(2^h\).
In particular
\[
 P_h=\prod_{i<h}(1+y_i)=[2^h\mid w],\qquad
 F=P_{r-2}y_{r-2}=[\nu_2(w)=r-2].
\]
For \(r\ge3\), if \(w=2^{r-2}t\) with \(t\) odd, the successive
factors \(1-x_i\) at even inputs are all 1 modulo four except
the last, which is \(-1\bmod4\). Thus \(x_{r-2}=-t\bmod4\)
and \(g_3=F y_{r-1}\), \(g_1=F+g_3\). At \(r=2\) exchange
the two labels. A signed residue \(j=c\bmod 2^\ell\) later in
the search requires matching the digit vector of
\(-2^{r-2}c\bmod 2^{r+\ell-2}\). This uses exactly the same rule.

## Checks

All 84 starting masks at degrees 5 through 15 agreed with the
independent halving circuit on **every coefficient**. Their target
bits agreed with integer convolution and divisor counts, including
19 ones. At degrees through 11 the replay also constructed a
solution of the linear congruence and checked both components.
Through degree 9 it compared every digit at every nonzero field
element with iteration on the literal integer weights.

On seven scaled grids the coefficient routine drove the actual
binary descent without access to factors. It checked all 58
starting and child masks against divisor counts. Three grids had
both starting answers zero. Four selected labels, giving 1,759,
458,239, 29,311 and 377,599. The deterministic Lucas test and
FLINT proved all four prime. These examples validate the decoder.
At prize scale the full cyclic representation still has
\(2^{332192839}-1\) positions.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_code_inverse.py
~~~
