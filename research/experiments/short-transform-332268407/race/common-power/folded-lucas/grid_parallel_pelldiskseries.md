# Shared parity calculation across 71,582,789 positions

An 8,947,849-byte block of inverse-series samples suffices to answer
all the [adaptive parity queries](grid_parallel_pelldiskmask.md) on the
[disk grid](grid_parallel_pelldisk.md). The packed calculation decoded
the entire block in 2.50 seconds on one CPU thread. On a reduced
progression of the same length, an independent count agreed at every
position. Trial division was faster on those inputs.

I also computed a correction for the **actual prize parameters** that
allows the [quintic calculation](grid_parallel_pelldisketa.md) to stop
12 levels earlier. All 58,457,512 correction coefficients passed a
reverse check. Evaluating the preceding 143,067,654 levels affordably
remains open. The correction alone gives no prime addresses.

[Replay](grid_parallel_pelldiskseries.py) · [Packed arithmetic](grid_parallel_pelldiskseries.cpp)

## A common input for every subset

Work over the binary field. Put \(B=2^m\), \(N_t=K+B(1+15t)\),
\(c=(K+B-17)/15\) and \(n=71582789\). The prize grid has
\(m=332192808\), \(K=1+Z2^{330095656}\) with the [constructed Z](grid_parallel_pelldisk.py).
Take the series
\[
 R(z)=\sum_{a>0,\ a^2=1\bmod 15} z^{(a^2-1)/15},\quad D=R+zR',
 \quad T=zR^{15},\quad v(T(z))=z,\quad Q=R(v).
\]
The [two-square identity](grid_parallel_pelldisketa.md#two-unary-series-and-a-change-of-variable)
gives the raw mark \(p_t=[z^{c+Bt}]DR^{16}\).
Define
\[
 X_j=[y^{c+Bj}]Q(y)^K,\quad X(y)=\sum_{0\le j<n}X_jy^j.
\]
The inverse here uses T as coordinate. The other calculation below
uses a different coordinate \(\lambda\). Their output marks agree.

Substitute \(y=T(z)\) in the coefficient residue. The logarithmic
Jacobian is \(D/R\), so
\[
 X_j=[z^{c+Bj}]D R^{K-1-15(c+Bj)}
     =[z^j]P(z) R(z)^{-1-15j},\qquad
 P(z)=\sum_{t=0}^{n-1}p_t z^t .
\]
The second equality uses \(K-1-15c=16-B\), Frobenius and \(0\le c<B\).
Reversing the same substitution gives the triangular map
\[
 \boxed{P(z)=D(z)X(T(z))\pmod{z^n}.}
\]
Once P is available, each parity query is an XOR over the chosen
positions. The cost of obtaining X at the required stride is separate.

## Packed recursion

For a sparse binary unit F and odd h the implementation computes
\(F^a J(zF^h)\). Write \(J=J_0^2+zJ_1^2\).
For branch \(e=0,1\), recurse on \(J_e\) with exponent
\(\lfloor(a+he)/2\rfloor\), square its result and multiply by
\(z^e F^{(a+he)\bmod 2}\). Add the results. One branch needs F.
For the displayed map use \(F=R,h=15,a=0\), then multiply by D.

In the reverse direction let
\(H_a(G)_i=[z^i]G F^{-a-hi}\).
For indices \(i=2j+e\), pass the e section of
\(G F^{(a+he)\bmod2}\) to the child with exponent
\(\lceil(a+he)/2\rceil\). A section here takes indices \(2j+e\)
to j. Use \(H_1(P)\) for X. A 64-bit leaf only needs exponents
modulo 64 since \(F^{64}=1\bmod z^{64}\). Splitting the odd and even
parts of F before multiplication permits packed shifts and XORs.
With \(O(\sqrt n)\) sparse terms this uses \(O(n^{3/2})\) bit
operations and linear storage for these two transforms.

## Full width on smaller numbers

Use \(m=4,K=1\). The labels are \(17+240t\) and the largest is
17,179,869,137. In this case \(c=0\) and
\[
 X_j=[z^j]\left(\sum_{a>0,\ a^2=1\bmod240}z^{(a^2-1)/240}\right)R^{-15j}.
\]
Thus the initial input to \(H_0\) is just one list of squares.
The run obtained X this way, without supplying the expected answers.
The separate reference toggled every pair of qualifying squares.
A second reference sieved all labels through the square root of the
largest, recording square divisors separately. The raw marks on
squarefree labels matched the prime mask exactly.

| Labels | Raw marks | Primes | Composite marks |
|---:|---:|---:|---:|
| 1,048,576 | 231,648 | 215,003 | 16,645 |
| 71,582,789 | 12,761,785 | 11,919,723 | 842,062 |

On the last replay, sample generation took 1.96 seconds and decoding
took 2.50 seconds. The seed and independent circle count took 0.33
seconds and the independent sieve took 0.41 seconds. Times include
process and data transfer for the two packed passes and exclude
compilation. The short stride makes the seed accessible.

For an actual-depth decision tree, take the first 8,334,407 squarefree
labels at indices divisible by eight, then pad to \(2^{23}\) leaves.
This choice matches the trial list's size on the reduced grid.
Four independently shuffled searches asked 24, 24, 23 and 24 questions.
All 95 parities matched the sieve. The four returned indices were
45,628,496, 7,544,288, 18,441,248 and 29,468,768, all prime labels.
The density here is much higher than in the prize model.

Eleven arbitrary inputs including odd lengths and word boundaries
matched direct FLINT series composition. Literal Newton reversion
and separate circle counts matched 164 labels across
\((B,K)=(16,1),(256,1),(256,241)\).

## Removing twelve quintic levels at the prize dimensions

Use the [quintic coordinate](grid_parallel_pelldisketa.md#the-remaining-section)
\(u=\lambda(z)=\sum_{a>0}(z^{a^2}+z^{5a^2})\).
Set \(V(z)=\lambda(z)/z\), \(L(\lambda(z))=V(z)\),
\(A=(K+B)/15\) and
\[
 H(u)=(1+u)^{98/15}(1+u+u^2)^{14/3}.
\]
The second shared block is \(J_t=[u^{c+Bt}]H(u)L(u)^A\).
Its decoding formula is \(P=(1+\lambda^3)J(\lambda)\).
At even depth r set \(s=5^r,\ u_r=\lambda(z^s)\) as functions of
\(u=\lambda(z)\). The truncated product is \(L_r=u/u_r^{1/s}\)
with leading unit one. Its ratio to the true powered unit becomes
\[
 (L_r/L)^A=V(z^s)^p,\qquad p=-A/s=1+8b
\]
because \(K+B=1\bmod8\), \(15=-1\bmod8\) and \(s=1\bmod8\).
Exponents of binary units are interpreted 2-adically.

For \(k=c+Bt\), changing variables back in the coefficient of
\(HL^A\) gives \([z^k]D R^{16}V^{-Bt}\). This follows from the
logarithmic Jacobian in the derivation of H and \(k+17/15=A+Bt\).
All exponents in that product are multiples of eight. Indeed D
retains odd square roots and \(8\mid (a^2-1)/15\) for each.
The index k is itself a multiple of 16. Only terms with exponents
divisible by eight in the extra factor survive. Among
\(a^2-1,5a^2-1\), the only multiples of eight are the first with a
odd. Consequently the retained part of \(V(z)^p\) is
\[
 (\psi(z)V(z)^b)^8,\qquad \psi(z)=\sum_{j\ge0}z^{j(j+1)/2}.
\]
Define C uniquely by \(C(\lambda(z))=1/(\psi(z)V(z)^b)\).
The correction then gives, simultaneously for all requested t,
\[
 \boxed{J_t=[u^{c+Bt}]H(u)L_r(u)^A C(u_r^8).}
\]
Since \(u_r\) has order s only
\(l=1+\lfloor(c+B(n-1))/(8s)\rfloor\) coefficients of C are needed.

The packed computation uses \(F=V,h=1\) in the same recursion.
Make \(1/\psi\) by \(1/\psi(z)=\psi(z)/\psi(z^2)\), then apply
\(H_{b+1}\) to \((V+zV')/\psi\). The Jacobian of \(zV\) gives C.
The reverse pass independently checks \(\psi V^b C(\lambda)=1\bmod z^l\).
The C++ code keeps only \(b\bmod 2^{\lceil\log_2 l\rceil}\).

At \(r=143067654\), interval arithmetic bounds the quotient before
flooring between 58,457,511.296 and 58,457,511.351.
The exponent reduces to **58,987,705** modulo \(2^{26}\).
The higher bits of \(K+B\) drop out of this particular calculation.
There were **29,230,776 ones in 58,457,512 bits**. Generation and
reverse verification took 6.86 seconds. The SHA-256 of the packed
correction, low bits first, is
`4d55396901596abcbecb32c68706b9461f7d20f5eddfed5cc193ad1588c0e112`.
An independent FLINT triangular solve agreed on all 1,024 initial bits.

At depths zero and two the replay also constructs the truncated
product directly from its quintic equations. The correction changed
64 and 59 of 128 sampled bits respectively at \((B,K)=(16,1)\).
At \((256,241)\) it changed six and two of eight. Every corrected bit
matched full reversion and the resulting marks matched direct counts.

## Why a dense calculation still fails

There is a degree obstruction even after inserting **any** nonzero
polynomial correction C. Work over the algebraic closure of the
binary field and let \(\omega^2+\omega+1=0\).
The [degree-five recursion](grid_parallel_pelldisketa.md#a-degree-five-recursion-for-the-inverse)
can be written with \(d(u)=u/(1+u)\) and
\[
 \phi(y)=\frac{y+y^4+y^5}{1+y+y^4},\qquad
 \phi(e_0)=d(u),\quad \phi(e_j)=e_{j-1}^5,\quad d(u_r)=e_{r-1}^5 .
\]
At \(y=\omega\) its denominator is one and
\[
 \phi(y)+\omega^2=\frac{(y+\omega)^5}{1+y+y^4}.
\]
Thus over \(u=\omega\) the first equation forces \(e_0=\omega\)
with ramification index five. Each next equation repeats this
because \(y^5\) has nonzero derivative at \(\omega\) and sends it
to \(\omega^2\). Equivalently, with the local order of \(u-\omega\)
normalized to one, the orders of \(e_j-\omega\) are
\(1/5^{j+1}\). Each equation has degree at most five. Since d is
unramified there, \(u_r-\omega\) has order \(1/s\).
The field generated by \(u_r\) over the rational functions in u
therefore has degree exactly s.

Raise the corrected expression \(H L_r^A C(u_r^8)\) to \(15s\)
and remove the rational factors in u. What remains is
\[
       Y=u_r^{-(K+B)} C(u_r)^{120s}.
\]
Here C has binary coefficients. Write \(j\) for its vanishing order
at \(\omega\). In the local parameter \(u_r-\omega\), the quotient
\(Y/(u-\omega)^{120j}\) is a nonzero unit. Its linear term comes
only from \(u_r^{-(K+B)}\), since the other unit factor is an eighth
power. The term is nonzero because \(K+B\) is odd. Subtracting the
constant thus produces order \(1/s\). Even the powered corrected
expression has degree exactly s.

A method storing an entire basis of that extension plus the dense
correction uses at least \(\max(s,l)\) slots. As
\(s l>(c+B(n-1))/8>2^{332192831}\), every such choice needs more
than \(2^{166096415}\) slots. At the tested depth alone
\(s>2^{332192805}\). This bound applies to explicit storage of
these objects. Extracting selected coefficients directly from the
short equations remains open.

## Replay

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskseries.py --full
~~~
