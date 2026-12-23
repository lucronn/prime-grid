# Isolating primes by lifting a signed strip

The [screened strip](grid_record_normscan.md) admits a symbolic odd
power that toggles the divisor-pair mark at exactly the prime inputs.
The operation asks for the parity at the **images of the original
traces**. Folded tables of all traces at the raised degree can agree
even when that parity differs. In an eight-label example, every
tested table agreed while the image comparison detected three primes.

At prize size the ambiguity extends to all fixed binary linear
transfers of dimension at most **968,000,477,005,991** whose input
is the lifted depth. The proof below builds two lift indices with
these properties. Computing the restricted sum efficiently is open.
[Executable checks](grid_sphere_liftmarks.py)

## What changes under a power

Let \(D\) be odd, \(q=2^D,\ t=1\bmod4,\ 3\nmid t\) and
\(N=4q-t^2>0\). Then \(N=7\bmod24\). The mark
\(B(N)=\tau(N)/2\bmod2\) vanishes unless \(N=p s^2\)
for a prime \(p\). In that case \(p=7\bmod24\) and
\(B(N)=1+v_p(s)\bmod2\) by the divisor count.

Use \(U_0=0,U_1=1,V_0=2,V_1=t\) and the recurrence
\(X_{i+2}=tX_{i+1}-qX_i\). The roots of \(X^2-tX+q\) give
\[
  4q^k-V_k^2=NU_k^2,\qquad
  2^{k-1}U_k=\sum_{i\ge0}\binom{k}{2i+1}t^{k-2i-1}(-N)^i
\]
with \(2i+1\le k\). The recurrence gives \(U_k\) odd for \(k>0\).
For \(p\mid N,\ p\ge7\) we have \(p\nmid t\).
The initial summand has valuation \(v_p(k)\). All others have
higher valuation by
\(\binom{k}{a}=(k/a)\binom{k-1}{a-1}\) and
\(i>v_p(2i+1)\) for \(i\ge1\). Consequently
\[
 B(4q^k-V_k^2)\oplus B(N)=
 \begin{cases}
 v_p(k)\bmod2 & N=p s^2,\\
 0 & \text{otherwise}.
 \end{cases}                                                    \tag{1}
\]
This includes transitions out of an initially unmarked \(p^3\).

For odd \(k\) and \(D\ge3\), \(V_k=t^k\bmod4\). At \(D=1\)
choose the sign giving 1 modulo 4. Modulo three the nonzero roots
are in \(\mathbf F_9^\times\), where odd powering preserves whether
their ratio is \(-1\). Distinct signed traces give distinct images
because the divided difference of \(V_k\) at two odd integers is
odd, using \(V_k(X)=X^k\bmod2\). Thus XOR over a subset of traces
in (1) really is a comparison with a subset of the larger grid.

## A common power for the selected strip

Use \(D=2r+2b-1,\ r\ge2b+2,\ b\ge1\), with
\(t_j=1+2^r j\) for odd \(|j|\le J=\lfloor 2^b\sqrt2\rfloor\)
and \(3\nmid t_j\). Select any nonempty set of distinct labels
whose \(N_j\) have passed trial division through \(2J\). Put
\[
 C=2^{2r-1},\quad P=\prod_j N_j,\quad H=\prod_j(N_j-1).
\]
Every \(N_j>C\), since
\(N_j=(2^{2b+1}-j^2)2^{2r}-2^{r+1}j-1\)
and \(2^{r+1}J+2<C\) from \(J<2^{r-2}\).
A prime label \(p=N_j\) occurs once in P. Dividing another
label would make p divide one of \(t_i\pm t_j\), nonzero with
absolute value below C. Conversely, for a composite \(p s^2\),
\(s\ge2J+1>2^{b+1}\) implies \(p<C\).

For any multiple L of \(C!\) avoiding prime labels, set
\[
 W=L^H-1,\qquad k=P+2W^2,\qquad k'=P+2 .
\]
The simple choice \(L=C!\) works. For a prime label p,
Fermat's theorem gives \(p\mid W\), so \(v_p(k)=1\).
For a composite \(p s^2\) we have \(W=-1\bmod p\) and
\(k=2\bmod p\). Applying (1) at k gives exactly the prime
indicator. At \(k'\) it always gives zero.

At the [viewer cutoff](grid_record_normscan.md) \(Z=536838145>2J\)
one can even replace C by \(80000000\cdot2^{2r}\) at the prize
parameters. The smallest leading coefficient is 94,338,007,
and \(2^{55}/(Z+1)<80000000\) bounds the leading size of every
proper prime divisor of a composite survivor. Then \(\gcd(k,P)\)
is precisely the product of the prime labels.

A second exact choice is \(k=P+2F^2\) for the
[seed-four Lucas product](grid_sphere_lucas.md#a-shared-product-for-any-selection).
Its guarantee \(\gcd(P,F)=\prod_{N_j\ {\rm prime}}N_j\) suffices.
At any small modulus the seed recurrence evaluates F directly there.
Computing F modulo all of P would already resolve the prime product.

## Why the lifted grids can agree

In fact none of the \(N_j\), prime or composite, divides any
\(2^i-1\) for
\[
  1\le i\le h=r\left(1+\left\lfloor
      \frac{2(r-3)}{2b+3}\right\rfloor\right)-1 .
\]
In \(\mathbf Z[\sqrt2]\) set \(T=2^b\sqrt2-j\).
Sending \(\sqrt2\) to \(t_j2^{-r-b}\bmod N_j\) is a ring map
because \(t_j^2=2^{2r+2b+1}\bmod N_j\). It sends T to
\(2^{-r}\). Write \(i=rv+s,\ 0\le s<r\). If \(2^i=1\bmod N_j\),
the integer norm of \(2^s-T^v\) is divisible by \(N_j\).
This norm is nonzero. For \(v>0\) the two conjugates of T have
unequal absolute values, and for \(v=0\) we have \(s>0\).
Each conjugate has absolute value below \(2^{b+3/2}\).
Thus the absolute norm is at most
\[
 (2^{r-1}+2^{r-3})^2<2^{2r-1}<N_j,
\]
a contradiction. Taking \(r=166096393,\ b=27\) gives the
stated h.

Now take \(L=C!\prod_{i=1}^h(2^i-1)\). This avoids every prime
label by the bound. The lifted depths
\(m=(Dk-1)/2,\ m'=(Dk'-1)/2\) differ by a multiple of L since
\(W=-1\bmod L\). For the seed-four choice one can instead
pair k with \(k'=k+2L\). This removes every prime-label
divisibility while retaining the nonzero residues at the composite
kernels \(p<C\).

For any binary matrix of dimension at most h, beyond the first
h powers its period divides
\[
       2^{\lceil\log_2 h\rceil}\prod_{i=1}^h(2^i-1).
\]
Indeed a nonzero eigenvalue of degree i has order dividing
\(2^i-1\), the power of two kills all unipotent parts and the
zero blocks have died. The displayed period divides L because
\(h\le r^2<C\), and both depths exceed h. The same conclusion
holds on a cyclic subspace of dimension at most h.
Any fixed input and output of such a transfer therefore agree
at the two depths. An extra terminal scale \(2^m\bmod l\) for
odd \(l\le C\) agrees too, since its period is at most C.
This includes [signed folds](grid_sphere_traceodd.md) of
sufficiently small recurrence degree.

Even the source positions after powering agree modulo every odd
\(l\le C\). For \(a^e\parallel l\) with a prime, the Lucas matrix
is invertible there. Its order modulo a divides \(a(a^2-1)\)
by its two eigenvalues and possible Jordan block. Each lift in
precision costs at most a further factor a by binomial expansion.
Then \(a^e(a-1)(a+1)\) divides \(C!\) because its three factors
are distinct positive integers at most C. For dyadic precision
\(2^u,\ u\le C+2\), the odd and even roots lift separately over
the 2-adics since t is odd. The even root has valuation D and
vanishes after either power at this precision. The odd root gives
equal powers because \(2C!\mid k-k'\) and \(v_2(2C!)=C\).

These paired indices rule out reconstructing the image parity
uniformly from the stated observations whenever the selected
prime count is odd. The construction gives no value for that
count at prize size. It leaves open algorithms exploiting other
arithmetic of a particular index or computing the image directly.

## The exception in exact-order subtraction

For each prime kernel p let d be the [ideal class order of a
prime above two](grid_sphere_order.md). Its signed traces occur
at exactly the multiples of d among odd degrees, once per degree.
Indeed a generator of the d-th ideal power is unique up to sign
and conjugation, and all others come from its powers. An odd
trace follows from using just one prime above two. The sign is
fixed modulo four, and \(p=7\bmod24\) excludes multiples of
three in the trace by the norm equation. At degree \(d u\)
the mark is \(B_d+v_p(u)\bmod2\).

At degree M the usual Möbius XOR takes each raw marked trace at
degree \(M/l\) to its l-th power, for all squarefree \(l\mid M\).
For \(d\mid M\), set \(u=M/d\). The contribution is
\[
 \bigoplus_{l\mid u,\ l\ {\rm squarefree}}
        \big(B_d+v_p(u/l)\big)\pmod2 .
\]
For \(u=1\) this keeps the original mark. For \(u>1\) it gives
one exactly when \(u=p^a,\ a\ge1\). A distinct prime divides
the squarefree ratios in pairs that cancel. In particular a
multiplier containing several distinct primes erases every
source contribution of order D at \(M=Dk\).

There is at most one extra trace per degree. Reduced forms of
discriminant \(-p\) have leading coefficient at most
\(X=\lfloor\sqrt{p/3}\rfloor\) and at most \(2a\) choices of
middle coefficient at each leading coefficient a. Hence
\(d\le h(-p)\le X(X+1)<p\). In the exceptional case p must
therefore be the largest prime divisor of M and
\(d=M/p^{v_p(M)}\). The [earlier level-seven
subtraction](grid_record_level7_order.md) has no such exception
at either production degree.

## Reproduction

The replay tested 649 literal trace powers and all 3,861 eligible
signed traces through degree 23. The exception there was
\(M=7,\ t=13,\ N=7^3\). Additional checks included the orders
at degrees 49 and 93 and cancellation at 21. The period bound
held for all 714 reduced labels tested. Three small screens used
the factorial construction directly by modular exponentiation.

At \(r=14,\ b=5\), 13 labels pass trial division through 90.
Four are prime. A fifth mark is
\(N_{-5}=543045091327=127^2\cdot33668863\).
Restricting to \(j<15\) leaves eight labels with primes at
\(-45,-29,-3\) and the same false mark. For a fully explicit
pair, the replay sets \(W=F\bmod P\) and adds a multiple of P
to make \(W=-1\bmod90!\), possible by the screen. Using
\(k=P+2W^2,\ k'=P+2\), the eight-label k has 1,526 bits.
Computing \(U_k\bmod p^2\) confirmed precisely three changes
and zero at \(k'\). Simply powering by P also changed the false
mark. The 11 raw signed folds at odd moduli 3 through 23 and
all 104 powered trace residues there and at \(2^{37},2^{89}\)
were identical at both indices.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_liftmarks.py
~~~
