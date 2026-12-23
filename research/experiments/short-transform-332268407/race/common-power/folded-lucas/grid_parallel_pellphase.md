# One signed coefficient after removing the dyadic Gauss phase

A single signed 61-bit reading suffices at **each of the 193,870,051 positions** in the [signed grid](grid_parallel_pellnormread.md). The relative Gauss product is a shifted cosine transform at conductor \(8A\). Its coefficients depend only on the grid width. Multiplying the relative norm by the reversed phase gives the unmixed logarithmic signal to first order, eliminating the 48-entry inversion. The correction uses all A coefficients of the norm. Producing the required coefficient efficiently at prize size remains open.

The [replay](grid_parallel_pellphase.py) checked 848 phase coefficients and 848 corrected coefficients independently, with differences enclosed inside \((-2^{-80},2^{-80})\). One reading per label matched every direct test and FLINT decision on 609 reduced cases including 173 prime occurrences.

## Formula and scope

Take \(A=2^b\) with even \(b\ge4\), \(Q=2^m\) with odd \(m\ge5\), \(m\ge b+1\), \(d=Q/4,\ D=2A,\ f=DQ,\ n=Ad\). Use the [triangular polynomial and relative norm](grid_parallel_pellnormread.md#integer-construction) P and V. In the ring \(Y^A=-1\), define
\[
 G(Y)=-Y^{A/4}\sqrt{2/A}
      \sum_{i=0}^{A-1}\cos(2\pi\,3^i/(8A))Y^i,\qquad
 C=\left(\frac{f^{3/2}}{2\pi^2}\right)^d,\qquad
 H(Y)=V(Y)G(Y^{-1})/C .
\]
Write \(Y=\zeta_D^e\) for odd e, with \(\zeta_s=\exp(2\pi i/s)\).
At modulus f let the even character \(\chi_j\) send 3 to \(\zeta_{f/4}^j\).
Then
\[
 G(Y)=\prod_{j=e\bmod D}\frac{\tau_f(\chi_j)}{\sqrt f},
 \qquad H(Y)=\exp R(Y),\qquad
 R(Y)=\sum_{j=e\bmod D}\log L(2,\bar\chi_j),
\]
where each product or sum uses \(j=e+Dt,\ 0\le t<d\). Here R uses the absolutely convergent Euler series. The second identity follows from the first by the Bernoulli Fourier formula for P and \(G(Y^{-1})=\overline{G(Y)}=G(Y)^{-1}\).

## Proof of the short Gauss product

For an odd 2-adic unit x choose the sign making it 1 modulo four, and write
\[
 \ell(x)=\log(\pm x)/\log(-3),\qquad u=4/\log(-3).
\]
These logs use the 2-adic series at one. Its first term gives the valuation on \(1+4\mathbb Z_2\), so \(\ell\) is integral and additive on products. It gives the character phase since \(\ell(3)=1,\ \ell(-1)=0\), and changing x by a multiple of \(2^N\) changes \(\ell\) by a multiple of \(2^{N-2}\). Also \(u=5\bmod8\), from \(\log(1-4)/4=5\bmod8\). The parity of \(\ell(x)\) is even at \(x=\pm1\bmod8\) and odd at \(x=\pm3\bmod8\).

At modulus \(2^N\) the phase exponent in the Gauss sum is
\[
 F_j(x)=x+4j\ell(x)\pmod{2^N}.
\]
First use \(N=m+b+1=2h\) at f. Group x by its residue modulo \(2^h\). Replacing x by \(x+2^h z\) changes its phase exponent by
\[
 2^h z(1+ju/x)-2^{2h-1}z^2\pmod{2^{2h}}.
\]
The quadratic term can use z in place of \(z^2\) modulo two. The sum over z vanishes unless \(x=-ju+2^{h-1}\bmod2^h\), when it contributes \(2^h\) times the original phase. Taking \(x=jx_0,\ x_0=-u+2^{h-1}\) gives
\[
 \tau_f(\chi_j)/\sqrt f=\zeta_f^{j(B+4\ell(j))},
 \qquad B=x_0+4\ell(x_0).
\]
The linear term of \(x+4\ell(x)\) at \(-u\) cancels. Thus
\(B=-u+4\ell(-u)\bmod2^{2h-3}\), sufficient modulo \(4D=8A\) since \(m\ge5\).

To multiply the phases use \(\sum j=d(e+D(d-1)/2)\) and
\[
 \sum_{t=0}^{d-1}(e+Dt)\log(1+Dt/e)
     = Dd(d-1)/2\pmod f.
\]
Indeed at each degree \(a\ge2\) the other terms are
\((-1)^aD^a\sum t^a/(a(a-1)e^{a-1})\). The power sum is divisible by \(d/2\) by pairing t with \(t+d/2\) and inducting on the dyadic length. Writing \(v=b+1\), one has \(av-v_2(a(a-1))\ge 2v-1\), since the valuation is at most \(a-1\). Hence every such term vanishes modulo \(4Dd=f\).

With \(J_e=e(-u+4\ell(-eu))\), the Gauss product becomes
\[
 \zeta_{4D}^{e(B+4\ell(e))+D(d-1)(B+4\ell(e)+u)/2}
       =(-1)^{\ell(-eu)}\zeta_{4D}^{J_e}.
\]
At the smaller modulus \(4D=8A=2^{2k+1}\), \(k=(b+2)/2\ge3\), let \(\psi_e\) be even with \(\psi_e(3)=Y\). Group x by its residue modulo \(2^{k+1}\). Lifting by \(2^{k+1}z\) now has only the linear phase change, leaving two residues \(x=-eu,\ -eu+2^k\). The difference of their phase exponents is \(-2^{2k-1}/(eu)\bmod2^{2k+1}\). Since \(u=1\bmod4\),
\[
 \frac{\tau_{8A}(\psi_e)}{\sqrt{8A}}
 =\zeta_{4D}^{J_e}\frac{1+i^{-e}}{\sqrt2}
 =\zeta_{4D}^{J_e}(-1)^{\ell(e)}\zeta_8^{-e}.
\]
Here i denotes the imaginary unit. Since \(\ell(-u)\) is odd, the original product is **\(-Y^{A/4}\tau_{8A}(\psi_e)/\sqrt{8A}\)**. Grouping the four residues \(\pm3^j,\ 4A\pm3^j\) at this short conductor gives the displayed cosine polynomial.

## One entry with a rounding margin

At \(m=332192807,\ b=28\), put \(s=146812181\) as in the [shift calculation](grid_parallel_pellnormread.md#reading-prime-powers-at-signed-indices). Use the four signed ranges in that note. Read
\[
 B_r=\left\lfloor 2^{61}Q [Y^{-sr}]H+\tfrac14\right\rfloor,
 \qquad
 \operatorname{round}\left(\frac{4r^2 B_r}{2^{61}}\right)
       =[\,|1+rQ|\text{ is prime}\,].
\]
Extract the signed index modulo \(2A\), including the negacyclic sign before rounding. A numerical evaluation may perturb the quantity inside the floor by up to \(1/64\). The common C is a known analytic expression independent of the output. Computing one coefficient of H to absolute error \(2^{-m-67}\) suffices.

The [Euler and alias estimates](grid_parallel_pellnormread.md#rounding-error-for-the-48-entries) give \(\|R\|_1<1/Q\) and \(Q|R_i|<0.251\). Thus \(\|\exp R-1-R\|_1<1/Q^2\). The indices read are nonconstant, so \(|B_r|<2^{60}\). In the score the exponential error is at most \(4r^2/Q\). The central prime weight differs from one by at most \(3/Q\). The aliases, terms with multipliers \(r+iA,\ i\ne0\), have absolute weights bounded by the unshifted estimates times \((1-1/Q)^{-2}\). For the long rows their total contributions before this factor are at most 0.480922 upward and 0.437448 downward. For the short rows use 0.463 on either side.

The biased floor adds at most \(17/64\) of a word upward and \(49/64\) downward including the numerical allowance. Multiply those two fractions by \(4r^2/2^{61}\). The replay recomputes the sums and certifies the following full errors.

| Range | Upward below | Downward below |
|---|---:|---:|
| Long, \(\lvert r\rvert\le3A/4\) | 0.499598 | 0.491281 |
| Short, \(3\lvert r\rvert<A\) | 0.465880 | 0.472825 |

## Cost of the correction and checks

The shift multiplying the short Gauss sum is a monomial. The full correction has A nonzero coefficients. In fact its coefficients are linearly independent over the rationals. Up to common scaling and signed permutation they are
\(\zeta_{8A}^{3^i}+\zeta_{8A}^{-3^i}\).
The \(2A\) signed exponents give distinct odd residues modulo \(4A\) because 3 has order A modulo \(4A\), with \(-1\) outside its powers. Reducing by \(X^{4A}=-1\) gives disjoint supports in the power basis of the field. This rules out a rational shift or sparse rational row for exact correction of arbitrary rational inputs.

Each requested H entry is therefore a dense linear combination of the A raw V coefficients. The same G can be reused at every admitted m for fixed A. A simultaneous convolution can share the correction over all positions. The literal input to V still has \(2^{332192833}\) coefficients. Even after the input is processed, \(|G_i|>\sqrt{2/A}/(2A)\) follows from the distance of odd angles to a cosine zero. Since \(\|H-1\|_1<2/Q\), each \(V_i/C\) differs from \(G_i\) by less than \(2/Q\). Hence the exact raw coefficients themselves are of order C up to powers of A. The earlier \(W\) construction uses integer arithmetic through normalization, while this calculation requires an accurate real projection.

For 11 smaller grids the replay independently took the relative norm of the full normalized Gauss polynomial at f and compared it to G. It also took the norm of the periodized inverse-square kernel at f and reversed its coefficients to compare against H. Both comparisons covered every coefficient at 200-bit interval precision. The one-word errors on the small grids were at most 0.342150 by direct comparison. The 609 occurrences covered 367 distinct integers and 109 distinct primes. One run used 0.604 CPU seconds for V, 0.041 for the correction, 0.0013 for reading and 0.0011 for direct Proth and Lucas tests, excluding independent validation. These are small-control measurements.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pellphase.py
~~~
