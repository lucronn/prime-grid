# Jumping the zero bits in the factor-pair series

One inverse Frobenius calculation applies all **332,192,807 even
sections** to every divisor-count channel together. It takes **28
modular polynomial compositions** and 15 more square roots after
computing the first root. The [replay](proth_eta_pair_cartier.py)
used the actual exponent and recovered 1,024 consecutive labels on
each of three small sets of factor rows.

The denominator determines the cost of a composition. On the largest
test its degree was 772. Jumping and extracting the labels took
0.0865 CPU seconds, while direct arithmetic progressions took 0.000207.
The exact denominator of the common untruncated series for the
[full decision](proth_eta_pair_floor.md) has degree above
\(2^{664385560}\). Fast isolated extraction at that size remains open.

## Removing the agreement variables

Let \(n_t=1+(2+3t)2^m\), with odd \(m\). In the
[pair circuit](proth_eta_pair_series.md), fixing \(a\) fixes all
the row choices. Extracting the agreement exponent then sets every
copy of the other factor to the same \(b\). Take weight one, omit
\(b=0\), and sum over a finite set \(S\) of odd \(a>1\) coprime
to three. The terms are \(x^{ab}\). Extending \(b\) to all positive
integers preserves the required coefficients below the original
cutoff. Shift down by one to get
\[
 R_0(x)=\sum_{a\in S}\frac{x^{a-1}}{1+x^a}\quad\text{over }\mathbf F_2.
\]
Write \(\Lambda_{b,r}\sum f_i x^i=\sum f_{bk+r}x^k\). The target
series before the label selection is
\[
 R_m=\Lambda_{2,0}^m R_0
     =\sum_{a\in S}\frac{x^{c_m(a)}}{1+x^a},\qquad
 c_m(a)=[-2^{-m}]_a
\]
with least nonnegative residues. Taking \(\Lambda_{3,2}\) now gives
the labels in order.

For the [screened list](proth_eta_shift_extract.md), use
\(Y=17\,180\,787\,200\), \(m=332192807\) and
\[
 A=\left\lfloor\frac{1+(3\cdot2^{26}-1)2^m}{Y+1}\right\rfloor .
\]
Take \(S_0\) to consist of \(1<a\le A,\ a=1\bmod3\), free of prime
factors through \(Y\). Every proper pair at an eligible label
has a unique such member, since \(n_t=2\bmod3\) and its other factor
is at least \(Y+1\). For \(1\le j\le23\) use the subset \(S_j\)
of exact \(2^j\)-th powers. Each such divisor is 1 modulo three and
proper because \(n_t\) is nonsquare. These are the 24 parity counts
of the [23-bit decision](proth_eta_pair_floor.md), before the final
XOR of bits 22 and 23. All labels share the same sets of rows.

## Exactly which poles survive

For each set form \(D=\prod_{a\in S}(1+x^a)\). Since the rows are
odd, \(R_0=D'/D\). Its reduced denominator is
\[
 Q_S=D/\gcd(D,D'),\qquad R_0=Q_S'/Q_S.
\]
An irreducible factor in \(D\) survives exactly when its multiplicity
is odd. In particular \(Q_S\) is squarefree.

At a primitive \(d\)-th root \(\alpha\), all \(a\) divisible by \(d\)
have the same residue in \(R_m\), namely
\(\alpha^{1-2^{-m}}\) with exponents taken modulo \(d\). This
follows from \((1+x^a)'(\alpha)=\alpha^{-1}\). Thus the surviving
poles at **every** depth are exactly the roots whose order divides
an odd number of rows. The label section changes each exponent
\(c_m(a)\) to \([(c_m(a)-2)/3]_a\). Its residues become
\(\alpha^{(1-2^{-m})/3}\), also preserving all these poles.

For example, at \(S_0=\{7,49\}\) the order-seven poles cancel in
the ordinary count. The square count \(S_1=\{49\}\) needs them back.
The first reduced denominator has degree 42 and the joint one has
degree 49. At \(833=7^2\cdot17\) the counts are zero and one.

## Computing the jump

Let \(Q\) be the least common multiple of the reduced denominators
and \(N_0=(Q/Q_S)Q_S'\) for a particular channel. In the squarefree
algebra \(\mathbf F_2[x]/Q\) let \(g_m\) be the unique element with
\(g_m^{2^m}=x\). The preceding residues imply
\[
             R_m=N_m/Q,\qquad N_m=x\,g_m^{-1}N_0\bmod Q .
\]
Indeed the multiplier has exactly the prescribed value at every
root, and each rational function is proper. This step costs a single
shared multiplier for all the channels.

Write \(Q=U^2+xV^2\). Since \(Q'=V^2\) is coprime to \(Q\), the first
root is \(g_1=U/V\bmod Q\). For a binary digit of \(m\) following
the leading one, double the current index \(k\) by
\[
              g_{2k}=g_k(g_k(x))\bmod Q .
\]
Substitution acts by inverse Frobenius on the coefficients' argument,
since all coefficients lie in the base field. If the digit is one,
split the result as \(E^2+xO^2\) and use \(E+g_1 O\bmod Q\).
This supplies the extra square root. The exponent has 29 bits and
16 set bits.

Every root of \(Q\) stays in its order class under cubing, so
\(Q(x)\mid Q(x^3)\). Hence the label series is
\[
 \frac{\Lambda_{3,2}\big(N_m Q(x^3)/Q(x)\big)}{Q(x)} .
\]
One truncated reciprocal of \(Q\) serves all the numerators.

## Growth of the transfer

For comparison, if the initial rows are **all** odd integers up to
\(A\), the even sections alone have denominator degree
\[
 \sum_{\substack{d\le A\\d\text{ odd}}}
   \varphi(d)\left(\left\lfloor\frac{\lfloor A/d\rfloor+1}{2}\right\rfloor
      \bmod 2\right)
 =\frac{2G}{\pi^2}A^2+O(A\log^2 A)
\]
where \(G=\sum_{i\ge0}(-1)^i/(2i+1)^2\) is Catalan's constant.
The surviving intervals are \(A/(4i+3)<d\le A/(4i+1)\).
Summing \(\varphi(d)\) over odd \(d\le u\) gives
\(2u^2/\pi^2+O(u\log u)\) by expanding
\(\varphi(d)=\sum_{k\mid d}\mu(k)d/k\) and summing odd integers.
The interval differences give the displayed estimate.

For the actual \(S_0\), \(2^{332192800}<A<2^{332192801}\).
Every admissible \(d\) in \((A/2,A]\) occurs in just its own row.
There are more than \(A/2^{38}\) such \(d\). To see this, impose
\(d=1\bmod3\), and use inclusion-exclusion through 255 primes per
term for the other primes through \(Y\). The product of the surviving
fractions is at least \(1/Y\) by including every integer from 2 to
\(Y\). The next term is bounded by \(25^{256}/256!<2^{-480}\)
since the reciprocal prime sum is below \(\log Y<25\). Each class
count costs at most one in rounding and there are fewer than
\(256(2^{35})^{255}=2^{8933}\) terms. Thus the count exceeds
\[
           \frac A6(1/Y-2^{-480})-2^{8933}> A/2^{38}.
\]
Each \(d\) has fewer than \(10^7\) prime factors, all above \(2^{34}\),
so \(\varphi(d)>d/2>A/4\). The joint degree exceeds \(A^2/2^{40}\).
Even for a single candidate with the shorter bound
\(A=\lfloor\sqrt n\rfloor\) and all rough smaller factors, this
same subset gives degree above \(2^{332192768}\) for pair parity.

### A lower bound for linear reuse across section depths

The next prime after \(Y\) is \(p=17\,180\,787\,223=1\bmod3\).
The replay verifies \(w=\operatorname{ord}_p(2)=8\,590\,393\,611\),
which is odd, and \(2^w\ne1\bmod p^2\). Choose the largest
\(d=p^r\le A\). It survives in \(S_0\) and has no other admissible
multiple through \(A\), since any proper multiplier would be below
\(p\). Lifting the order gives
\(\operatorname{ord}_d(2)=w p^{r-1}=f\).

At a primitive \(d\)-th root, the residues of the label series as
\(m\) varies over odd positive integers are a fixed nonzero scalar
times \(\beta^{2^{-m}}\) for a primitive \(\beta\). Because \(f\)
is odd, the exponents traverse the entire subgroup generated by 2.
This subgroup is all lifts of its \(w\) classes modulo \(p\), by
comparing sizes. Exactly \(w^2 p^{r-2}\) of these exponents lie in
\([0,f)\). Their powers of \(\beta\) are linearly independent over
\(\mathbf F_2\) since its degree is \(f\). Taking a residue is itself
linear. Therefore a binary linear space containing all these complete
label series for fixed rows has dimension at least
\[
       w^2p^{r-2}>A w^2/p^3>A/2^{37}>2^{332192763}.
\]
These growth bounds concern complete rational functions. The finite
label window and a single fixed section depth allow other algorithms.

## Checks and timings

The replay matched the jump against 1,023 successive even sections
\(N\mapsto\Lambda_{2,0}(NQ)\) on the first numerator. The jump used
all channels. At the prize exponent it matched every one of 1,024
labels against independent modular progressions. These tiny row sets
are \(7,13,19,\ldots,A\). The table reports CPU seconds in a single
low-priority run after forming the denominator.

| \(A\) | Raw degree | Joint degree | First numerator nonzeros after jump | 1,023 steps | Jump 1,023 | Prize jump and labels | Direct progressions |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 25 | 64 | 61 | 32 | 0.022104 | 0.000558 | 0.001430 | 0.000183 |
| 49 | 224 | 210 | 84 | 0.073595 | 0.003950 | 0.010950 | 0.000221 |
| 97 | 832 | 772 | 362 | 0.252955 | 0.030749 | 0.086466 | 0.000207 |

The stepwise implementation converts polynomial coefficients to
Python lists at each step. These timings measure these implementations.
Two complete small families with \(Y=3\) gave 23 decisions matching
independent trial division and FLINT primality. They include
\(425=5^2\cdot17\), which passes pair parity. At \(Y=5,\ A=49\)
the projection onto one primitive 49th-root component had 21 distinct
odd-depth states and binary rank nine, attaining the stated rank bound.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_pair_cartier.py
~~~
