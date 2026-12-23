# A primorial progression with fully determined shifts

In each row take 5,000 consecutive steps of length \(qW\). A single
forbidden residue at every prime through the cutoff determines the
entire starting shift by the Chinese remainder theorem. This works
because W is exactly the product of those primes. For the saved step q
the first sufficient cutoff is **153,437,741**.

| Fresh random draw | Accepted rows | Candidate positions | Probability greater than |
|---|---:|---:|---:|
| A prime with a passing witness | 957 | 4,785,000 | 50.00346186% |
| One or two prime positions with passing witnesses | 1,098 | 5,490,000 | 50.00341992% |

The bounds include a shared 64-bit denominator, a cap of 50,000
proposed rows and the losses for the prime step and proof witnesses.
The second event suffices for the complex locator given a sufficiently
accurate reading. The computation of that reading at full size remains
open. [Replay](grid_reciprocal_flat.py) · [Locator](grid_reciprocal_template.md#a-single-correlation) · [Sampler](grid_reciprocal_star_bounds.md)

## Smallest sufficient primorial

Set \(N=332192810,\ X=2^N,\ H=2^{N+44},\ T=5000\).
Use the independently generated 512-bit prime factors, prescribed
fallback and duplicate abort of the grid step sampler. The product q
of 216,697 certified factors satisfies
\[
 2^{110732167}\le q<2^{110948864},\qquad q^3>H,\qquad
 q/\varphi(q)<1+2^{-492}.
\]
Let \(P_x=\prod_{p\le x}p\), take the smallest y with \(qP_y\ge X\)
and put \(W=P_y\). A row at shift \(0\le c<W\) has labels
\[
 n_d=1+q(c+Wd),\qquad 1\le d\le T.
\]
The admissibility condition \(\gcd(1+qc,W)=1\) screens every label
through y. All labels in the row are pairwise coprime since a common
prime divisor would divide \(qW(d-e)\) for distinct d and e, and
\(0<|d-e|<y\). [Step distribution](grid_radial_seed.md#distribution-of-the-product)

Write \(\theta(x)=\log P_x\), with natural logs. For \(x\ge122568683\)
we have \(|\theta(x)-x|<0.05x/\log^2 x\). At
\(y_-=153330000,\ y_+=153530000\), this gives
\[
 \theta(y_-)<(N-110948864)\log2,\qquad
 \theta(y_+)>(N-110732167)\log2.
\]
Thus \(y_-<y\le y_+\). Minimality gives \(X\le qW<yX<2^{28}X\)
and \(2^{221243946}<W<2^{221460671}\).
Every label is above X and below
\((T+1)qW<2^{41}X=H/8\), giving 100,000,001 through 100,000,013
decimal digits. [Dusart, Theorem 5.2](https://arxiv.org/pdf/1002.0442)

For the saved certificate the product q has 110,852,886 bits. The
replay computes \(P_{153390000}\) once, keeps its leading 128 bits
as a lower endpoint and increments that prefix for the upper endpoint.
It multiplies both endpoints by each subsequent prime. Restoring the
common binary scale, the primorial just before 153,437,741 has at most
221,339,918 bits and the new primorial has 221,339,945. These inequalities
prove the crossing from the bit length of q alone. Combining the two
leading intervals for W and q gives 332,192,830 bits for \(qW\).

## Bounding the benefit of small-prime screening

Put \(M(x)=P_x/\varphi(P_x)\). For integer \(x\ge y_-\),
\[
 \left|\log M(x)-\gamma-\log\log x\right|
 \le \frac{0.025}{\log^2 x}+\frac1{15\log^3 x}+\frac1{2x}.
\]
Indeed the limiting constant is \(\gamma\) by the explicit product
bound. Write \(E(x)=\theta(x)-x\). Partial summation with weight
\(1/(x\log x)\) gives the error of \(\sum_{p\le x}1/p-\log\log x\)
relative to its limit as
\[
 \frac{E(x)}{x\log x}-
 \int_x^\infty E(u)\frac{\log u+1}{u^2\log^2 u}\,du.
\]
Substitute the bound on E. The endpoint costs \(0.05/\log^3 x\)
and the integral costs at most
\(0.05(1/(2\log^2 x)+1/(3\log^3 x))\). For the remaining powers in
\(\log M(x)\), the tail is at most
\(\sum_{j>x}1/(2j(j-1))=1/(2x)\). Evaluating at the two cutoff
bounds and using monotonicity yields
\[
 33.56713977<C_-\le C=M(y)\le C_+<33.57485475.
\]
Here \(C_\pm\) are the bounds obtained by exponentiating at \(y_\pm\)
with the indicated signs. [Dusart, Theorems 5.2 and 6.12](https://arxiv.org/pdf/1002.0442)

## One independently translated row

For now take c uniformly among the \(\varphi(W)\) admissible shifts.
Condition on a good q. The step estimate supplies
\[
 \sup_{x\le3H}|\varphi(2q)\theta(x;2q,1)-\theta(x;2,1)|
 \le H2^{-100},
\]
where \(\theta(x;m,a)\) sums prime logarithms in the indicated
residue class up to x. The probability of a bad q or abort is below
\(2^{-38}\). [Step discrepancy](grid_radial_seed.md#discrepancy-on-the-920562-scales)

At fixed d, before screening, the h in \(1+qh\) ranges once over
\([Wd,W(d+1))\). Every prime in this progression qualifies for the
screen. It corresponds exactly to a prime congruent to 1 modulo
\(2q\) in \((x_0,x_1]\), where
\(x_j=1+q(W(d+j)-1)\). Here \(x_0>X/2,\ x_1<H\),
\(\Delta=x_1-x_0=qW\ge X\) and
\((x_0+x_1)/\Delta\le2T+1\). In the difference of
\(\theta(x;2,1)\) the prime 2 cancels. Using the global estimate
above and \(w=(N-1)\log2\), the relative error in the prime
logarithm sum compared with \(\Delta/\varphi(q)\) is at most
\[
 0.05(2T+1)/w^2+2^{45-100}<2^{-45}.
\]
Divide by \(\log H\) or w, then by \(\varphi(W)\). For D the number of
prime positions in the row this gives
\[
 \mu=\frac{TC_-(1-2^{-45})}{\log H}\le\mathbb E D\le
 u=\frac{TC_+(1+2^{-45})(1+2^{-492})}{w}<0.00073 .
\]

For distinct d,e the roots in c of \(n_dn_e\) number zero modulo
primes dividing q, one modulo primes dividing W, and two elsewhere.
Indeed their difference \(qW(d-e)\) has no prime factors outside qW.
Apply the Selberg upper bound for unrestricted c, then multiply by C
to condition on admissibility. The harmonic sum excludes factors of
\(qW\) in one variable and q in the other. With \(Z=2^{110600000}\),
\[
 \mathbb E[D(D-1)]\le F=T(T-1)\left(
 \frac{2C_+^2(1+2^{-492})^2}{(\log Z)^2}
 +C_+(1+\log Z)^2 2^{221200000-221243946}\right)
 <9.589\cdot10^{-6}.
\]
The second term inside the parentheses is below \(2^{-43000}\).
[Selberg and harmonic bounds](grid_reciprocal_wide.md#sieve-the-random-shift)

## Event probabilities and the shared sampler

Set \(\rho=\mu-F/2\), \(p_1=\mu-F\). For independent translations
the prefix probability is at least \(1-(1-\rho)^{957}\).
For \(m=1098\) rows, the three-point replacement argument gives
\[
 \Pr(1\le D_1+\cdots+D_m\le2)\ge
 m\rho(1-\rho)^{m-1}+\binom m2p_1^2(1-\rho)^{m-2}.
\]
At each replacement the other \(m-1\) rows have zero hits with
probability at least 0.44929, one with probability at least 0.35478,
and two with probability at most 0.32480. These verify the signs of
the quadratic lower bound used in the argument.
[Replacement proof](grid_reciprocal_template.md#counting-one-or-two-hits)

Draw one uniform 64-bit prime v and one uniform z modulo W. Each
proposal uses a fresh independent uniform offset \(0\le t<v\).
Take \(c=(z+t)v^{-1}\bmod W\) and accept it when \(\gcd(1+qc,W)=1\).
Keep accepted shifts in order with repeats and count a shortfall by
50,000 total proposals as failure. At each prime \(p\le y\) the
forbidden residue for t is \(-z-vq^{-1}\bmod p\). Since \(W=P_y\),
the complete list determines z modulo W uniquely. There is one
possible shift at each offset given q, v and this list.

Here \(W<2^{222000000}\) and \(y<2^{63}\). The squared Fourier
multiplier bound \(5.937\cdot10^{-11}\) applies. Use \(C<33.6\)
and \(u<0.00073\) in the acceptance and variation bounds. The total
sampling loss is below \(2.418\cdot10^{-6}\) for the prefix and
\(7.836\cdot10^{-6}\) for the locator, using the respective one and
three nonempty categories. [Shared sampling and cap proof](grid_reciprocal_star_bounds.md)

Use rank \(i=Tr+d\) for zero-based row r. Retain the complex
decoder's period **5,500,001**, leaving the last 10,000 positive ranks
unused. The existing error check used a larger number of terms and
a smaller trial cutoff. It applies to
\(h=c+Wd,\ g(h)=F_3(1+qh)/(qh)^3\) with the same tolerance
\(2^{-42}\) on each coordinate of
\(\sum_{i=1}^{5490000}\zeta^i g(h_i)\) for
\(\zeta=\exp(2\pi\mathrm{i}/5500001)\).
[Score and separation](grid_reciprocal_template.md#a-single-correlation)

## Shared powers and certification

Take the least nonnegative c, so \(vc=z+t+\ell W\) with
\(-1\le\ell\le v-1\). For one certified prime factor f of q and
a common base a, use a modulus divisible by the batch labels and form
\[
 U=a^{q/f},\qquad A=U^z,\qquad B=U^W
\]
modulo that modulus. On reducing to a label n in column d,
\[
 x= A U^t B^{vd+\ell}\bmod n
   = a^{v(n-1)/f}\bmod n,\qquad
 1\le vd+\ell<5001\cdot2^{64}<2^{77}.
\]
Test \(x^f=1\bmod n,\ \gcd(x-1,n)=1\). A final proof uses all
prime factors of q and the cubic discriminant check. The initial
residue for that proof uses \(U=a\), since \(v\) is coprime to q.
[Order certificate](grid_radial_order_tree.md#certificate)

A common uniform base from \([0,H)\) gives any residue mass at most
\(9/(8n)\), since \(n<H/8\). At a prime, missing full order or drawing
a zero residue costs at most \((9/8)(216697\cdot2^{-511}+1/X)\).
Even across \(50000T\) raw positions the loss is below \(2^{-465}\).
For a composite to pass the single-factor check it must have a prime
divisor at most \(\sqrt H\) congruent to 1 modulo f. Each raw shift
is uniform modulo W before acceptance. The resulting union bound is
\[
 50000T\left((1+\tfrac12\log H)2^{-511}
             +2^{(N+44)/2-511-221243946}\right)<2^{-456}.
\]
[Single-factor exception calculation](grid_reciprocal_star.md#three-powers-and-a-short-correction)

Including the step, charge \(2^{-37}\) for these losses together.
The independent lower bounds with this deduction exceed 0.50003703
and 0.50004203 respectively. Applying the unrounded shared sampling
losses gives the opening table.

## Replay

The reduced check uses \(q=29\cdot31,\ X=2^{19},\ W=2310,\ T=4,\ v=13\).
It verifies CRT reconstruction and admissibility at all 2,310 shifts.
The 480 accepted rows contain 626 prime positions. The base-two
check for \(f=29\) passes 607 times including the composite
\(2184571=523\cdot4177\) at \(c=120,\ d=1\). The full certificate
agrees with FLINT on every one of the 1,920 positions. The saved
primorial threshold check used 2.60 CPU seconds on one thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_reciprocal_flat.py
~~~
