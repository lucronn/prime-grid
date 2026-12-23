# Can geometric interval sums compress a sparse Lucas group query?

For the first 639,877 labels in the [group search](grid_inspector_mersenne_packet.md),
the exact sparse Lucas selector needs more than \(2^{132758}\)
signed geometric intervals as a formal identity, even permitting
different steps and arbitrary cancellations. With one common step
it needs more than \(2^{639874}\) signed intervals even after
evaluating at \(2+\sqrt3\). These bounds count unit coefficients.
With arbitrary integer weights they bound the sum of absolute weights.

Completing the mask to a full interval gives one geometric sum,
but changes the integer. For a separate model of formal Lucas
tests, even the first group requires over 874 years of dense writes
at 320 GB/s on the generic path. The cost of fixed-seed modular
formulas that bypass these representations remains open.
[Offline replay](grid_inspector_mersenne_grouptrace.py)

## The sparse selector

Take distinct odd prime exponents in \([a,t]\) with
\(5\le a,\ t\le2a-2\). Put \(L_0(x)=x\),
\(L_{j+1}(x)=L_j(x)^2-2\), and for a subset S set
\[
 C_S(x)=\prod_{p\in S}L_{p-2}(x),\qquad M_p=2^p-1.
\]
For **every** label p in the window,
\[
 [C_S(4)=0\bmod M_p]=[p\in S]\,[M_p\ \mathrm{prime}].
\]
Indeed the [shared interval proof](principal_mersenne.md#one-shared-power-chain)
shows the entire product over indices \(a-2,\ldots,t-2\) is a unit
modulo a composite label. At a prime label Lucas–Lehmer gives zero
at exactly \(p-2\). After a zero the trace goes to \(-2\), then
stays at 2. Thus no two terms vanish there. This gives either
the OR or the parity by testing the projected zeros.

Write \(m=|S|>0,\ B=\sum_{p\in S}2^{p-2}\). In Laurent form,
\[
 C_S(z+z^{-1})=z^{-B}\prod_{p\in S}(1+z^{2^{p-1}})
              =\sum_{e\in E}z^e .
\]
The set E has \(2^m\) elements at mutual spacings at least 16.
Indeed its offsets from \(-B\) have digits zero or one in selected
base-four positions. For consecutive integer indices the analogous
binary product gives a single geometric sum. Filling the holes can
answer a query if one also restricts the labels at readout. This
observation motivates examining both representations.

## Arbitrary steps as a formal identity

A geometric interval means \(z^b\sum_{j=0}^{n-1}z^{dj}\) with b
integral and \(d,n>0\) integral. In a formal identity we may
restrict every interval to \([-B,B]\), as its intersection with
the target span remains an interval of the same step. Hence
\(n\le2B+1<2^t\).

On the unit circle with mass one let \(P=\sum_{e\in E}z^e\).
Orthogonality gives
\[
 \|P\|_2^2=2^m,\qquad \|P\|_4^4=6^m .
\]
The second equality counts \(e_1+e_2=e_3+e_4\). There are no
base-four carries in a pair sum, and the local multiplicities
\(1,2,1\) contribute \(1^2+2^2+1^2=6\). Hölder gives
\(\|P\|_1\ge\|P\|_2^3/\|P\|_4^2=(2/\sqrt3)^m\).
A geometric interval has norm at most \(1+\log n\). The map
\(z\mapsto z^d\) preserves mass, and at \(z=\exp(2\pi i x)\)
the unshifted step-one sum has magnitude at most
\(\min(n,1/(2|x|))\) for \(-1/2\le x\le1/2\).
Integration gives the bound. Therefore the total absolute weight
of any decomposition is at least
\[
 \frac{(2/\sqrt3)^m}{1+t\log2}.
\]
For \(m=639877,\ t\le449999947\), its binary logarithm is at
least 132758.25.

## One common step at the actual seed

Let \(\alpha=2+\sqrt3\), so \(\alpha+\alpha^{-1}=4\). For a real
number y write \(\rho(y)\) for distance to the nearest integer.
The relation \(\alpha^j+\alpha^{-j}\in\mathbf Z\) gives
\(\rho(\alpha^j)\le\alpha^{-|j|}\) for every nonzero integer j.
Define the subadditive quantity
\[
 T(y)=\sum_{e\in E}\rho(y\alpha^{-e-1}).
\]
Each single monomial \(\alpha^k\) contributes less than 0.269.
Among the exponents \(k-e-1\), at most one has absolute value
below eight, contributing at most \(\alpha^{-1}\). The others
contribute altogether at most
\(\delta=2\alpha^{-8}/(1-\alpha^{-1})<0.0001\).

Fix an arbitrary common step \(d>0\). At least half of the
\(e\in E\) satisfy \(e-d\notin E\). Indeed each difference
has at most one expansion in digits \(-1,0,1\) in the selected
base-four positions, by reduction modulo four. A nonzero digit
fixes both corresponding input digits. Thus at most \(2^{m-1}\)
ordered pairs have difference d.

For any such unmatched e, consider the corresponding summand
of \(T((1-\alpha^d)C_S(4))\). From the original support the term
at e contributes \(\alpha^{-1}\). At most one shifted exponent
\(k=d+e'-e\) can have \(|k-1|<8\), and it satisfies \(k\ne0\).
The separated tails have total error in distance at most
\(2\delta\). The main terms satisfy
\[
 \rho(\alpha^{-1}-\alpha^{k-1})
 \ \ge\ \alpha^{-1}-\alpha^{-2}>0.196
 \qquad(k\ne0).
\]
For \(k\le-1\) this follows directly. At \(k=1\) subtract an
integer. For \(k\ge2\), reduce to
\(\alpha^{-1}+\alpha^{1-k}\) modulo one, which lies between
\(\alpha^{-1}\) and \(2\alpha^{-1}\). If there is no nearby shifted
exponent, the main distance is just \(\alpha^{-1}\).
Each unmatched e therefore contributes more than 0.19.

On the other hand, multiplying each common-step geometric interval
by \(1-\alpha^d\) leaves just two monomials. If the integer weights
sum in absolute value to A, subadditivity gives
\[
 0.19\cdot2^{m-1}< T((1-\alpha^d)C_S(4)) < 0.538 A,
 \qquad A>2^{m-3}.
\]
This argument allows the algebraic relation at the actual seed,
arbitrary integer shifts and arbitrary lengths. Equality only
after modular projection has more freedom.

## Formal cost even after filling the interval

Consider independent seed variables \(x_p\), one per label. A
formal test must answer the OR or parity of \(L_{p-2}(x_p)=0\)
on arbitrary inputs over algebraically closed fields of odd
characteristic. Allow arbitrary constants, additions, binary
multiplications and adaptive branching on scalar zero tests.
Each arithmetic lane uses its own variable and can share control
flow. The bound also applies to a straight-line formula for the
individual trace outputs.

The monic polynomial \(L_{p-2}\) has \(2^{p-2}\) distinct roots.
The substitution \(x=z+z^{-1}\) gives \(z^{2^{p-1}}=-1\), with
simple roots paired by inversion and neither fixed point present.
On the generic no-hit path, fix the other inputs generically.
Every one of these roots must change a branch, or the result
would be wrong on a single hit. With \(d_p\) multiplication levels
in lane p, a nonidentically zero branch polynomial has at most
\(2^{d_p}\) roots. Identically zero tests cannot distinguish a
specialization. Even allowing \(2^{40}\) scalar tests per lane,
we get \(d_p\ge p-2-40\).

For an implementation of this generic path using dense p-bit
residues, one full output write per multiplication charges at
least
\[
 \sum_p p(p-42)
 \ \ge\ 639877\cdot332237683\cdot(332237683-42)
\]
bits in the first group. At 320 decimal GB/s with 365-day years
this is 874.878 years. The charge permits changing which lanes
are active. It assumes generic-seed correctness and dense writes.
Specializing early to the one input four can change the branch
path or the required formulas.

## Reduced checks

The replay computed one trace table modulo the joint product for
13 prime exponents from 61 through 113. All 8,192 masks and all
106,496 projected zero tests agreed with independent FLINT
primality checks. The hits were 61, 89 and 107. At nine labels,
512 Laurent monomials gave fourth moment 10,077,696 and maximum
nonzero shift overlap 256. For \(S=\{5,7,11,13\}\) the exact
integer had 4,940 bits. The replay checked 3,112 distances at
202 steps near all support differences using integer square
roots for the \(\sqrt3\) coefficient.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_inspector_mersenne_grouptrace.py
~~~
