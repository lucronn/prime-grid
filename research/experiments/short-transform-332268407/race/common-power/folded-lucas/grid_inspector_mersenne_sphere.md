# Which powers cancel in a Mersenne parity calculation?

Let \(p=2k+1\ge5\), \(M=2^p-1\). A finite Laurent polynomial
\(D_k(w)\) records the desired parity \(\tau(M)/2\bmod2\) at
its constant term. The other coefficients record the same parity
for \(2^p-(4u+1)^2\) when \(3\nmid 4u+1\).
The following statements concern its expansion at \(w=1\).

* The first **\(k-1\)** coefficients vanish and the next is one.
* After removing those zeros, any initial block of L coefficients
  can be computed with \(O(L^3)\) small table operations and
  \(O(L^2)\) cells, independent of k after reducing k to a short
  index. The reduction is exact.
* The first 64 coefficients following the zeros are determined by
  \(p\bmod128\) for \(p\ge261\). The same 64-bit value occurs for
  the prime at \(p=521\) and the composite at \(p=1033\).
  Keeping the whole block loses information needed for primality.

At \(p=332{,}192{,}831\) this skips 166,096,414 zeros and gives the
next 64 coefficients as **0xb90a883ed4909da9**, lowest degree first
in the least significant bit. The complete calculation by expansion
would still use \(2^{166096414}\) coefficients. The result also
computes a specific 30-bit coordinate restriction at eleven
prize-size prime exponents. Separating the desired term within
that restriction remains open.

[Replay](grid_inspector_mersenne_sphere.py) · [One-bit screen](grid_inspector_mersenne_total.md) · [Inverse series](grid_inspector_mersenne_cubic.md) · [Speed needed](grid_inspector_mersenne_budget.md)

## Folding the binary count onto a sphere

Write \(t=\Delta(q)=\sum_{v>0,\ v\ {\rm odd}}q^{v^2}\).
The [second linear filter](grid_inspector_mersenne_cubic.md#keeping-only-the-desired-residue)
has a direct geometric interpretation. With the notation there,
\[
 t^7 U(t)^{16}=A^7 Z^8=t A^6=t\Delta(q^6).
\]
Thus for every \(N=7\bmod24\) the parity of positive odd solutions
of \(v^2+6z^2=N\) equals \(\tau(N)/2\bmod2\).
For odd \(\xi=4u+1\) and \(N=2^p-\xi^2>0\), this applies when
\(3\nmid\xi\). Otherwise \(N=2\bmod3\), impossible for this form.
Consequently
\[
 D_k(w)=\sum_{\substack{u\in\mathbf Z,\ v,z>0\ {\rm odd}\\
       (4u+1)^2+v^2+6z^2=2^p}}w^u
\]
over the binary field has the claimed coefficients. Its constant
term is the exact rejection screen. A one requires a further test.

For each unordered pair of positive odd magnitudes \(|\xi|,v\),
take their half-sum and half-difference up to signs. Call the even
coordinate x and the odd coordinate y. Then
\[
                   x^2+y^2+3z^2=4^k.
\]
The converse gives two ordered choices of magnitudes via
\(|x-y|\) and \(|x+y|\). They are distinct because \(x=2\bmod4\)
by reduction modulo eight. Choose independent signs so that
\[
                   x=2+8a,\quad y=1+4b,\quad z=1+4c .
\]
The values of \(\xi\) that are one modulo four are \(x-y,-x-y\),
giving powers \(2a-b,-1-2a-b\) in D.

The single initial triple at \(k=2\) is \((2,-3,1)\).
Each next level consists of the two images
\[
    (x,y,z)\longmapsto(2y,\,3z+\epsilon x,\,\epsilon x-z),
                         \qquad\epsilon=\pm1 .
\]
Both quadruple the norm and have the required signs modulo four
and eight. From an output \((X,Y,Z)\), recover
\(y=X/2,\ z=(Y-Z)/4,\ \epsilon x=(Y+3Z)/4\).
The latter two are integral and have opposite parity since their
difference is Z. At the preceding level the norm is divisible by
four and y is odd, forcing z odd and x even. Now x is twice an
odd number and z is one modulo four by the output normalization.
Exactly one sign of x is two modulo eight. This proves bijectivity.
The construction specializes the [ternary norm recurrence](grid_record_axis.md)
to a signed coordinate readout. An explicit walk visits \(2^{k-2}\)
triples at height k.

## The linear update

For \(n=k-2\) let \(H_n=\sum A^aB^bC^c\) over all normalized triples.
Here A, B and C are independent indeterminates. Start at \(H_0=B^{-1}\).
Then \(H_{n+1}=T H_n\), where
\[
 \begin{aligned}
   \phi_\pm&=((BC)^{\pm2}, A, B^3/C),\\
   T f &= B f(\phi_+)+ C^{-1} f(\phi_-),\\
 D_k(w)&=H_n(w^2,w^{-1},1)+w^{-1}H_n(w^{-2},w^{-1},1).
 \end{aligned}
\]
All arithmetic in what follows is over \(\mathbf F_2\). Put
\(a=A-1,\ b=B-1,\ c=C-1,\ \ell=a+b+c,\ J=ABC-1\),
using a,b,c now for deviations of the variables. Allow homogeneous
rational functions whose only denominator is a power of \(\ell\),
and sums of such functions in increasing total degree. In particular
\(J^{-1}\) expands starting at \(\ell^{-1}\). Each substitution
sends \(\ell\) to a series with leading term \(\ell\), so the
expansions are well defined.

Write \(X_n=J^{-n}H_n\). The normalized update is
\[
 X_{n+1}=\frac{B(1+ABC\,b^4/J)^n X_n(\phi_+)
       +C^{-1}(1+ABC(c/C)^4/J)^n X_n(\phi_-)}{J}.
\]
Indeed \((ABC)\circ\phi_+=ABC\,B^4\) and
\((ABC)\circ\phi_-=ABC\,C^{-4}\). The substitutions have common
linear part \((0,a,b+c)\) on the deviations. Their only differing
coordinate begins to differ at degree four. Thus for homogeneous
input of degree r the two evaluations agree through degree \(r+2\).
The weights satisfy \(B+C^{-1}=b+c+\cdots\). The numerator gains at
least one degree, so the update preserves the lower degree bound.
The part that preserves degree is
\[
          G f=\frac{b+c}{\ell} f(0,a,b+c),\qquad
          G^2 f=G^3 f=\frac{b+c}{\ell} f(0,0,\ell)=P f.
\]
In each degree r this P projects onto
\(e_r=(b+c)\ell^{r-1}\). Starting from one gives \(X_{n,0}=e_0\)
for \(n\ge1\), where the second index denotes the homogeneous part.

For \(w=1+t\), the two substitutions in the readout give J equal
to \(t\) and \(t(1+t^3/w^3)\), respectively. The inputs differ at
order four, the common tangent is \((0,1,0)\), and the two weights
add to \(t/w\). Thus the readout of degree r in \(X_n\), after
division by \(t^{n+1}\), starts at degree at least r, with coefficient
there given by evaluation at \((0,1,0)\). In particular
\[
                    D_k(1+t)=t^{k-1}(1+O(t)).
\]
This includes \(k=2\) by direct substitution.

## Reducing a block to a small height

Call a function of n of binomial degree at most d if it is a linear
combination of \(\binom n0,\ldots,\binom nd\) modulo two.
The product of the functions at indices i,j is the function at
their bitwise OR, by Lucas' theorem. A forward difference reduces
the positive index by one.

Let \(R_{i,j}\) denote the part of the normalized update gaining i
degrees and multiplying \(\binom n j\). Each positive j supplies
at least \(3j-1\) degrees after division by J. Thus \(i\ge1\)
has \(j\le\lfloor(i+1)/3\rfloor\le i-1\). At degree d,
\[
        X_{n+1,d}=G X_{n,d}+F_{n,d},\qquad
        F_{n,d}=\sum_{i=1}^d\sum_j\binom n j R_{i,j}X_{n,d-i}.
\]
Inductively \(X_{n,d}\) has binomial degree at most d for
\(n\ge 2d+2\). The assertion holds in degree zero. At positive
degree d the forcing term has degree at most \(d-1\) from \(n=2d\)
on. On the image of P, G acts as the identity, so summing that
forcing raises its degree by at most one, with an arbitrary constant.
On the complementary space \(G^2=0\), so only the last two forcing
terms contribute after two more steps. A fixed translation of n
preserves the degree bound by the binomial addition identity.

Put \(L_d(k)=[t^{k-1+d}]D_k(1+t)\). The extra readout multiplier
\((1+t^3/w^3)^n\) contributes at least \(3j-1\) excess degrees
to the term at \(\binom n j\) for \(j>0\). Hence \(L_d(k)\)
also has binomial degree at most d once **\(k\ge2d+4\)**.
In particular an L-bit block at \(k\ge2L+2\) can be read at
\[
       k'=2L+2+((k-2L-2)\bmod 2^{\lceil\log_2 L\rceil}).
\]
Lucas' theorem makes every index below L periodic with this
power-of-two period. The finite computation may use the smaller
height directly if k is below the threshold.
[Exact periods at every offset](grid_inspector_mersenne_diagonals.md)

## Sharpness for the even offsets

The coefficient of \(\binom n d\) in \(X_{n,d}\) lies in the
image of P. Write it as \(\alpha_d e_d\). Then \(\alpha_0=1\).
Only \(R_{1,0}\) and \(R_{2,1}\) can reach binomial degree \(d-1\)
in the forcing. In the second case the product of the binomial
functions at 1 and \(d-2\) reaches index \(d-1\) exactly for even d.

At \(A=B=1,\ C=1+c\), the two substituted values of \(\ell\)
are \(c+O(c^3)\) and differ at order four, and both substituted
values of \(b+c\) are \(c/C\). Thus on \(e_r\) the j-zero update
there is \(c^r/C^2+O(c^{r+2})\), with no term in degree \(r+1\).
For j one the first branch vanishes and the second begins at
\(c^{r+2}\) with coefficient one. This proves
\(P R_{1,0} e_r=0\) and \(P R_{2,1}e_r=e_{r+2}\).
Consequently \(\alpha_1=0\) and
\(\alpha_d=\mathbf 1_{2\mid d}\alpha_{d-2}\) for \(d\ge2\).
The readout preserves this top coefficient, since \(e_d(0,1,0)=1\).
For even d the eventual period is exactly
\(2^{\lceil\log_2(d+1)\rceil}\). Indeed a shift by any power
of two at most d leaves a nonzero highest term in the difference
by the binomial addition identity.

## Computing a block and interpreting its precision

For \(m=2^j\), reducing D modulo \(w^m-1\) is exactly truncating
\(D(1+t)\) modulo \(t^m\). Store only \(a,b\bmod m\) of each
integer triple in the walk. The third coordinate is fixed by
\[
   4f(a)+f(b)+3f(c)=2^{2k-3}-1\bmod m,\qquad f(x)=x+2x^2.
\]
The difference \(f(x)-f(y)\) is \(x-y\) times an odd number, so this
determines c uniquely. Both moves and the two outputs are now
known modulo m. Each height takes \(O(m^2)\) word operations.
Take m the next power of two at least \(k'+L-1\). This gives
\(O(L^3)\) work and \(O(L^2)\) memory to obtain a block, allowing
constant-size operations on \(O(\log L)\)-bit words. A binary
binomial transform of the output recovers the expansion at one.

The residue-zero coefficient modulo \(w^m-1\) is the XOR of the
first m shifted coefficients. It selects \(\xi=1\bmod4m\).
For \(m<k\) all residue counts vanish modulo two. At \(m=k\)
a power of two, every residue count is odd.
For \(k=m-d,\ 0\le d\le84\) and \(m=2^{28}\), only the first
\(d+1\) normalized coefficients contribute to residue zero.
The height \(256-d\ge2d+4\) gives the same coefficients by the
period bound. This computes the entire parity at
\(\xi=1\bmod2^{30}\) from just the table for \(m=256\).
[All residues and all multipliers](grid_inspector_mersenne_lift.md)

For the eleven prime exponents \(p=2^{29}+1-2d\) in this range,
the three odd results are at 536,870,839, 536,870,837 and
536,870,791. These are parity results for a residue containing
many coordinates. At the smaller analogous modulus \(m=64\),
\(p=89\) gives zero despite primality of M, and \(p=103\) gives
one despite compositeness. Both were checked by Lucas–Lehmer.

To isolate the exact coordinate by size, \(m=2^{k-1}\) suffices
because \(|\xi|<2^k\sqrt2<4m-1\). The present period reduction
covers a short initial block. Its hypothesis fails for the full
coefficient range required by that size bound.

## Replay results

The direct integer walk through \(p=35\) matched positive binary
counts and direct divisor-pair parities at all 16 heights.
There were 97 modular comparisons and 1,446 independent checks
covering every signed coordinate through \(p=21\).
The 128- and 256-wide tables agreed on their overlap. The replay
checked 10,144 block reductions and the leading binomial coefficients
at the first 64 offsets. The 256-wide table took 123.0 CPU ms and
the entire low-priority single-thread M4 run took 0.346 CPU seconds.

| Exponent | Normalized block, low coefficient in bit zero |
|---:|:---|
| 332,192,831 | 0xb90a883ed4909da9 |
| 332,237,683 | 0xd2e015d46301369d |
| 334,424,399 | 0x1a85abd78ca434a9 |
| 500,000,117 | 0x05b6efda5c96e34d |

The [archived short list](grid_inspector.md) has 34,957 eligible
exponents occupying all 64 blocks, with 493 to 624 per block.
Forty historical Mersenne primes at \(p\ge261\) occupy 31 blocks.
Keeping only their blocks would retain 16,977 candidates and has
no proved guarantee of retaining a discovery. At \(p=521,1033\)
the same block 0x16fdf12ba8cc76c9 gives opposite Lucas–Lehmer
decisions. The block alone supplies no additional information
beyond the low seven bits of the exponent.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B grid_inspector_mersenne_sphere.py
~~~
