# Limits of reading the raw parity on the affine line

Write \(E(x)=\prod_{j\ge1}(1-x^j)\) and
\(A(n)=[x^n]xE(x^6)^4\). Use the binary bit
\[
 P(24h+13)=A(24h+13)/2\bmod2=[x^h]E(x)^{13}\bmod2,
\]
setting P to zero on other classes. This is the raw bit, so
prime-times-square aliases are included. Two restrictions apply.

* The [saved affine line](grid_affine_triangle_check.md) has 14,451,479
  labels surviving through \(2^{22}\). Even given all other bits below
  \(25X\), the ordinary unshifted Hecke equations need at least
  **4,786,308 distinct additional prime indices** to determine the
  XOR of the survivors. This is a requirement on those equations.
* For a [fresh affine line](grid_affine_parity.md) under the same
  good-q hypothesis as its [primitive rank bound](grid_affine_rank.md),
  the XOR over the entire line has matrix rank greater than
  **\(2^{4118970}\)** across a split in the starting index. Fixing
  one or two specified index bits still gives binary rank greater
  than **\(2^{4118968}\)** at power-of-two widths. The bounds apply
  after all cancellations in the sum.

The first result allows arbitrary deductions from its given equations.
The second concerns exact linear separation of two digit blocks.
Both leave open nonlinear algorithms using other identities of the
fixed series. [Replay](grid_order_new_theta36_fast.py)

## The bit and its multiplicative sections

The [Eisenstein norm expansion](grid_order_new_theta36.md) gives the
parity of positive representations \(n=x^2+3y^2\) on this class.
All have x odd and y even. If any inert prime has odd exponent the
count is zero. Otherwise inert primes contribute one choice and split
primes of exponent e contribute \(e+1\) choices before identifying
conjugate pairs. Since \(n=13\bmod24\) is nonsquare, the bit is one
exactly when \(n=p h^2\) with p prime and \(v_p(h)\) even. Necessarily
\(p=13\bmod24\), since h is coprime to six. Equivalently the bit
is \(\tau(n)/2\bmod2\) on this class, by the divisor-count product.

For the series identity first use \(E(x)^4=E(x^2)^2\bmod4\).
At \(n=24h+13\) we need the coefficient of \(x^{2h+1}\) in
\(E(x)^2\), divided by two. Over the integers its logarithmic
derivative gives, after division and reduction modulo two,
\[
 P(n)=[x^{2h+1}] E(x^2)\sum_{m\ge1}\sigma_1(m)x^m.
\]
At odd m the divisor sum is odd exactly on squares. With
\((2u+1)^2=1+8u(u+1)/2\), this is the coefficient at h of
\(E(x)\sum_{u\ge0}x^{4u(u+1)/2}=E(x)E(x^4)^3=E(x)^{13}\bmod2\)
by Jacobi's identity.

Let \(D(n)\) indicate a square coprime to six. For primes \(p>3\)
define \(U_pF(n)=F(pn)\), \(V_pF(n)=F(n/p)\), with invalid arguments
giving zero. Then
\[
 (U_p+V_p)P=[p=13\bmod24]D,\qquad (U_p+V_p)D=0.
\]
Indeed only \(pn=13\bmod24\) contributes. For \(n=p^e m,\ p\nmid m\),
adding the two half-divisor counts gives \((e+1)\tau(m)\bmod2\),
the square bit. This is the class-13 version of the
[class-17 equations](grid_translate_hecke.md).

For any label \(n=13\bmod24\) free of primes through Y, a word in
\(U_p,V_p\) for \(3<p\le Y\) either fails a division or evaluates
\(P(sn)=[s\text{ square}]P(n)\) for some smooth s. Every label
gets the same multiplier. Residue selections inserted in such a
word can restrict the label set. They supply no evaluation of the
bit on a surviving label.

## Independent variations of the full-size equations

For each selected surviving label m use the series \(D(x^m)\), where
\(D(x)=\sum_{a>0,\ (a,6)=1}x^{a^2}\). Its support is still 13
modulo 24. At every \(p\nmid m,\ p>3\) the unshifted prime Hecke
operator commutes with the substitution and annihilates this series.
It starts at m and its next term is at \(25m\). All affine labels
lie between X and \(3X\). Thus adding any collection of the variations
preserves every other coefficient below \(25X\) and every prime
equation whose index avoids the chosen labels. Identities generated
by composing those operators are preserved too. This construction
concerns formal solutions of the indicated equations. The altered
series need not be the specified Euler product.

Even a single untouched label makes the pooled XOR undetermined.
An accepted width-\(2^{26}\) line always has at least
\[
 2^{26}-\sum_{19<p\le4096}\lceil2^{26}/p\rceil=4,927,574
\]
untouched labels at 4,096, since each prime excludes at most one
index class. On the saved line at \(2^{22}\) the step \(8Q^2\) uses
only primes through 19 and the 512-bit primes in q. The latter
cannot divide a label since it equals 1 modulo Q. Thus a larger
prime p hits at most \(1+\lfloor(M-1)/p\rfloor\) labels. A segmented
sieve gives
\[
 \sum_{2^{22}<p\le 2^{26}}\lfloor(2^{26}-1)/p\rfloor=9,665,171
\]
over 3,661,862 primes. Even crediting every extra hit for free requires
at least \(14,451,479-9,665,171=4,786,308\) different prime indices.
An equation whose index hits a label can only be useful through
information beyond the already given equations. The bound does not
charge a full primality test per equation.

## Exact rank after pooling

Let \(N=332192810,\ X=2^N,\ W=9699690,\ S=4Wq,\ K=\lceil X/S\rceil\).
Use the [affine prime estimate](grid_affine_depth.md#prime-count-on-one-attempt)
for good q, with all the allowed small parts simultaneously. Put
\[
 n(A)=1+2Wq+SA,\quad g(A)=P(n(A)),\qquad
 F(A)=\bigoplus_{i=0}^{M-1}g(A+iB).
\]
Take \(1\le M\le 2^{26},\ 1\le B\le K/(2^{18}M)\), \(K\le A<2K\).
The line is accepted when no prime through 4,096 divides both B and
\(n(A)\). Split \(A=Lh+c,\ 0\le c<L=2^{110621950}\), allowing
arbitrary completion outside the accepted inputs.

As in the [primitive calculation](grid_affine_rank.md), compare
\(F(A)\) and \(F(A+B)\). Their XOR gives \(g(A)+g(A+MB)\) in the
binary field. A shift of the start has rank at most twice the
original because it causes at most two different carries. We seek an
identity matrix in this XOR with all its inputs accepted. Over any
field, ordinary subtraction on this minor gives a signed identity,
so its size divided by three bounds the original rank from below.

For \(M=2^m\), select indices by fixing their bits on a set J of at
most two locations. Write \(u\) for the value of the fixed one-bits.
Let T advance the start by B. The selected XOR is
\[
            F_J=T^u\prod_{j\notin J}(1+T^{2^j})g,
            \qquad 0\le j<m.
\]
Apply \((1+T)\prod_{j\in J}(1+T^{2^j})\) to get
\(T^u(1+T^M)g\). This uses at most eight shifts with offsets at most
MB, so the binary rank of \(F_J\) is at least the minor size divided
by 16. The following construction works at the two endpoints
\(n(A+uB), n(A+(u+M)B)\), taking \(u=0\) for the unmasked case.

### Tags and exact single divisibility

Use the first \(t=4,119,000\) primes \(p_j>2^{23}\) outside the class
13 modulo 24. For a label divisible by such a prime a raw mark
requires divisibility by its square. This is the obstacle to using
the primitive rank argument directly. The tag counts in the four
successive dyadic intervals starting at \(2^{23}\) are 449,449,
862,627, 1,657,478 and 1,149,446, stopping in the last interval.
For \(H=\prod p_j\) they give
\[
 H<2^{106481921},\qquad \sum_j 1/p_j<0.172.
\]
Write \(H_0=\prod_{19<p\le4096}p<2^{5788}\). Select a prime
\(2^{29}<r<2^{30}\) outside 13 modulo 24, coprime to B, for which
\(4Wr\) avoids the possible exceptional conductor. The
[theta estimates](grid_reciprocal_flat.md#bounding-the-benefit-of-small-prime-screening)
lower-bound the prime count on this interval. Subtract the
Brun–Titchmarsh upper bound \(2\cdot2^{29}/(8\log(2^{29}/24))\)
for the forbidden class. The remainder exceeds \(N/29+2\).
At most \(N/29\) divide B and at most one yields the exceptional
conductor. Also \(4Wr<2^{56}\).

Take complete blocks \(Lh+[0,L)\) inside \([K,2K-MB)\).
Their combined length exceeds \(K(1-2^{-17})\).
Set \(V=H_0r^2 H,\ R=\lfloor L/V\rfloor\). Then
\[
        V/L<2^{-t-15181},\qquad K/(LrH)>2^{4140019}.
\]
Draw z uniformly modulo V. Independently for each tag draw
\(\delta_j\) uniformly among multiples of \(V/p_j\) that are
nonzero modulo \(p_j\), modulo V. For every binary word
\(a\in\{0,1\}^t\) draw a **separate independent** integer
\(0\le k_a<R\). Use the column
\[
          c_a=\big(z+\sum_j a_j\delta_j\bmod V\big)+Vk_a .
\]
The columns are distinct and each is uniform on \([0,RV)\)
independently of the increments.

For a fixed a seek rows h where \(m=n(Lh+c_a+uB)\) satisfies
\[
   m\ {\rm prime},\quad r\parallel m+SMB,\qquad
   m=(2a_j-1)S\delta_j\bmod p_j\quad\text{for all j}.
\]
First impose primality and \(r\mid m+SMB\). The class modulo Sr is
reduced because \(r\nmid SMB\). With \(\rho=(W/\varphi(W))/\log X\)
the same interval subtraction as in the primitive calculation gives
at least \(0.99 K\rho/(r-1)\) starts over the complete blocks.
Remove at most \(K/r^2+1\) for double divisibility and at most
\(KV/L\) for incomplete column periods. Since \(1/(r\rho)<0.08\),
averaging over \(c_a\) leaves at least \(K\rho/(2Lr)\) expected
rows. The tag constraints cost a factor \(1/\varphi(H)\ge1/H\)
because m is prime and \(c_a\) is independent of the increments.

### Why the independent lifts remove the aliases

Condition now on the increments, z, \(k_a\), and one such row.
For any \(b\ne a\), let J be the set of differing coordinates.
Then \(m_b=n(Lh+c_b+uB)\) is divisible by every \(p_j\) in J.
The condition \(p_j^2\mid m_b\) fixes one class of \(k_b\bmod p_j\)
because \(p_j\parallel V\) and \(p_j\nmid S\). The conditional
probability of a raw mark at this crossing is at most
\((\prod_{j\in J}p_j)^{-1}+1/R\). Summing over every other column
gives at most
\[
           \prod_j(1+1/p_j)-1+2^t/R<0.19.
\]
The second endpoint always has bit zero since all columns agree
modulo \(r^2\). Acceptance holds on the entire crossing, for every
shift that is used, since columns agree modulo \(H_0\) and shifts
are multiples of B.

The expected number of usable rows for a given a exceeds
\(0.81 K\rho/(2LrH)\). There are at most \(K/(LrH)+1\le2K/(LrH)\)
candidate rows by the congruences on h alone. A word therefore has a
usable row with probability at least \(\rho/6\). Some draw supplies
at least \(2^t\rho/6\) usable columns with distinct rows, since
off-diagonal entries are zero. This proves rank at least
\(2^t\rho/18>2^{t-30}\) for the full XOR and
\(2^t\rho/96>2^{t-32}\) for the masked XOR.

## Checks

The replay compared 43,691 compressed coefficients of the two Euler
products. It checked 2,148,164 Hecke equations on the original bits
and after toggling 25 untouched labels of a 64-position line.
For \(n(A)=13+24A,\ L=2^{19}, B=L/2,\ M=4\) the example uses tags
5,7,11 and endpoint prime 17. Each of 320 bits was counted directly
as a norm. The eight row masks before and after shifting by B were
\((209,130,4,25,209,113,64,131)\) and
\((208,128,0,17,193,81,0,3)\). Their bitwise XOR gives the identity
and both possible carries occur. The replay also checks the full
prime counts and inequality margins on a single low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_order_new_theta36_fast.py
~~~
