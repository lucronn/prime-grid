# The affine row with only two and three cleared

## Question and bounds · 2026-12-19

Price the average joint prime probability for one affine
row, including gaps divisible by small primes. First take
the parameter of the stride uniformly on its full interval.
Then draw it from a short rational grid with an independent
integer perturbation and preserve the pair estimate through
Parseval. Assume Dirichlet GRH as in the
[progression estimate](quadratic_line_radius_strip_grh.md).
The bounds are on the **mean over pairs**, with individual
gap factors kept until that last average.

Let
\[
 \begin{gathered}
 X=2^{332981292},\quad D=2^{111490646},\quad Z=X/D,
 \quad n=2^{27},\quad C=\prod_{5\le p\le97}p,\\
 K=Z/2^{50},\quad Y=2^{221490346},\quad W_0=Z/(32n)=2^{268}Y,\\
 W=W_0+C(1+2t),\quad 0\le t<Y,\qquad
 A=6D(n-\tfrac12)W_0+5D-1+6Dk,\quad 0\le k<K,\\
 N_i=A-6DWi,\qquad 0\le i<n .
 \end{gathered}
\]
The product is over primes. The choice of odd increment
keeps \(W\) odd and a unit at every prime of \(C\).
Take \(k\) uniform independently of the stride. Put
\(\lambda=3/\log X\), with natural logarithms. Then
\[
 \begin{split}
 \Pr(N_i\text{ prime}\mid t)&\ge(1-2^{-54000000})\lambda,\\
 \frac1{\binom n2}\sum_{i<j}\Pr(N_i,N_j\text{ prime})
            &<\begin{cases}
                 1.00356\,\lambda^2&\text{uniform }t,\\
                 1.0039\,\lambda^2&\text{the grid below}.
               \end{cases}
 \end{split}                                                \tag{1}
\]
The result also applies to ordered distinct pairs by symmetry.

## Common endpoints

Write
\[
 C_i=6D(n-\tfrac12-i)W_0+5D-1,\qquad
 H=2nCY,\qquad L_*=\log(X/2^{31}).
\]
The primes of \(C\) below successive powers
\(8,16,32,64,128\) occur in groups of \(2,2,5,7,7\).
Thus \(C<2^{130}\) and \(H/K<2^{-92}\).
Every \(C_i+6Dy\) with \(-2H-1\le y\le K\) lies in
\((X/2^{31},X/4)\). In fact the smallest unshifted
value exceeds \(3X/(32n)=3X/2^{32}\), and the largest
is below \(3X/16+5D\). These bounds also contain the
one-step endpoints used below. Every label is a unit
at two and three since \(D=1\bmod3\).
It is seven modulo 24 and \(D-1\bmod2D\).

For a reduced progression in this range of modulus
\(m\le12DCn\), the [explicit two-endpoint error](quadratic_line_radius_strip_grh.md)
in its prime count from the logarithmic integral divided
by \(\varphi(m)\) is at most \(2^{90}\sqrt X\).
Indeed equation (39) there has logarithms below \(2^{28}\)
and the indicated endpoints exceed \(X/2^{31}\).
At fixed \(t\) the \(K\) labels for a position have
step \(6D\). The lower integral is \(3K/\log X\).
This proves the first line of (1). We will use the
corresponding upper with \(L_*\) in the denominator.

## Freezing the earlier position

For \(i<j\) put \(g=j-i\) and change the intercept
variable to \(y=k-iC(1+2t)\). The two labels become
\[
       P_1=C_i+6Dy,\qquad
       P_2=C_j+6D(y-gC(1+2t))=P_1-6DgW .
\]
Enlarge to the rectangle \(-H\le y<K,\ 0\le t<Y\).
This gives an upper because all weights are nonnegative.
It includes the original integer pairs with multiplicity
one. Freezing \(y\) now fixes the earlier value and lets
the later value traverse a complete progression of
length \(Y\) and step \(12DCg\). For \(p\mid g\) the
later value equals \(P_1\bmod p\). For \(p\mid C\)
with \(p\nmid g\), the later value can be prime only
if \(P_1\ne6DgW_0\bmod p\), excluding exactly one
nonzero residue. All values exceed the modulus, so
the nonunit alternatives contain no primes. The number
of allowed **unit** classes of \(P_1\bmod C\) is
\[
          R_g=\prod_{p\mid(C,g)}(p-1)
                    \prod_{p\mid C,\ p\nmid g}(p-2).
\]
Each such first class has modulus \(6DC\) in label space.
On the enlarged rectangle the number of admissible prime
first values is at most
\[
            R_g\left(\frac{3(K+H)}{\varphi(C)L_*}
                                     +2^{90}\sqrt X\right).
\]
One can use the common open-left interval with endpoints
\(C_i-6D(H+1), C_i+6D(K-1)\). For each such value the
second prime count is at most
\[
            \frac{3Y}{L_*}\prod_{p\mid Cg,\ p>3}
                                 \frac p{p-1}+2^{90}\sqrt X.
\]
Use the interval open at the \(t=Y\) end and closed
at \(t=0\). Each error is less than \(2^{-54000000}\)
times the respective main upper, using
\(\varphi(C)<2^{130},\ L_*<2^{28}\) and the values
of \(K,Y\). Multiplying and dividing by \(KY\) gives
the following bound even for the enlarged count:
\[
       (1+2^{-90})(3/L_*)^2 S_g,\qquad
 S_g=\frac{R_g}{\varphi(C)}
                  \prod_{p\mid Cg,\ p>3}\frac p{p-1}.        \tag{2}
\]
At the wheel primes the exclusion in the first class
is essential. Bounding both progressions by their
largest possible local enhancements loses the cancellation.

## Exact gap averaging

Factor (2) as
\[
  S_g=\prod_{p\mid C}\left(1-\frac1{(p-1)^2}\right)
        \prod_{p\mid(C,g)}\left(1+\frac1{p-2}\right)
        \prod_{p\mid g,\ p>97}\left(1+\frac1{p-1}\right).
\]
The last two products expand with nonnegative coefficients
as a sum of indicators \([d\mid g]\) for squarefree \(d\).
The exact weight of a gap is \(n-g\). For every \(d\),
\[
 \sum_{g=1}^{n-1}(n-g)[d\mid g]
     =\sum_{i=0}^{n-1}\left\lfloor\frac{n-1-i}d\right\rfloor
     \le\frac1d\binom n2 .
\]
Use this inequality termwise. At each \(p\mid C\),
\((1-1/(p-1)^2)(1+1/(p(p-2)))=1\).
It follows that
\[
 \frac{\sum_{g<n}(n-g)S_g}{\binom n2}
 \le\prod_{p>97}\left(1+\frac1{p(p-1)}\right)
 \le\exp\left(2\sum_{k\ge17}\frac1{(6k-2)^2}\right)
 <1.00355 .
\]
Here each prime above 97 is \(6k\pm1\), and the exponent
is at most \(2(1/10000+1/600)\) by integration from 17.
Even \(e^x\le1/(1-x)\) suffices. The ratio
\((\log X/L_*)^2<1.0000002\) then gives the uniform
bound in (1). This argument uses all gaps without
assuming uniform residues for gaps near the endpoints.

## Transfer through a cyclic correlation

For the same enlarged rectangle define \(f_i(y)\) as
the prime indicator of \(C_i+6Dy\) on \([-H,K)\), zero
elsewhere, and \(f_j(y)\) similarly on \([-2H,K)\).
Use these as functions on \(\mathbb Z/(2K)\), represented
on \([-K,K)\). For every \(0\le t<Y\),
\[
    R_{ij}(t)=\frac1K\sum_y f_i(y) f_j(y-gC(1+2t))
\]
is exactly the enlarged count divided by \(K\), since
the shift is less than \(H\) and there is no wrap in
the first support. In particular (2) bounds its uniform
mean. For a law \(\mu\) on the same \(t\)-interval suppose
\[
   \sup_{\xi\in\mathbb R}
   \left|\mathbb E_\mu {\rm e}(\xi t)
       -Y^{-1}\sum_{0\le t<Y}{\rm e}(\xi t)\right|\le\epsilon ,
          \qquad {\rm e}(x)=\exp(2\pi \mathrm i x).
\]
Expanding the correlation on the cyclic group, every
frequency of \(t\) has this error bound. Cauchy and
Parseval give
\[
 \left|\mathbb E_\mu R_{ij}-\mathbb E_{\rm unif} R_{ij}\right|
      \le \frac{\epsilon}K
          \left(\sum_y f_i(y)^2\sum_y f_j(y)^2\right)^{1/2}
      \le \epsilon(1+2^{-89})\,3/L_* .                      \tag{3}
\]
The last inequality uses the same single progression
upper on the two enlarged supports. This is an absolute
error proportional to one prime density. Division by
\(\lambda^2\) therefore costs a full inverse density.

## A rational grid with an inert squared denominator

Independently of \(k\), choose a uniform prime \(p\) in
\((2^{102},2^{103})\) with \(p=5\bmod6\). Set \(q=p^2\).
Draw \(a\) uniformly modulo \(q\) and independently draw
\(0\le u<2^{136}\) uniformly. Take
\[
                    t=\lfloor aY/q\rfloor+u .
\]
No reduction is needed because \(Y/q>2^{136}\). The
three accepted integers use at most \(103+206+136=445\)
bits of description. Sampling them also costs prime
selection, its verification and rejection draws.

There are more than \(2^{94}\) eligible primes. Apply
equation (39) of the same progression estimate at the
two endpoints with modulus six. The main lower is
\(2^{102}/(2\cdot103\log2)\) and the combined error
is below \(2^{60}\) directly from the displayed constants.
For a nonzero centered frequency \(b\bmod Y\), take
\(0<|b|\le Y/2\). If \(|b|\le Y/2^{70}\), the rounding
of \(aY/q\) changes its phase at \(b/Y\) by at most
\(2\pi/2^{70}\). Averaging the unrounded phase over \(a\)
gives zero unless \(p^2\mid b\). At most
\(\log_2 Y/204<2^{21}\) distinct primes in the interval
can do that. The integer perturbation multiplies this
expectation by a factor of modulus at most one. Thus
the bias is below \(2\pi/2^{70}+2^{-73}<2^{-66}\).
For \(|b|>Y/2^{70}\) the perturbation alone bounds it
by \(Y/(2\cdot2^{136}|b|)<2^{-67}\) by the geometric sum.

To pass to real frequencies, expand \(t\mapsto{\rm e}(\xi t)\)
on \(\mathbb Z/Y\) with the given representatives.
The Fourier coefficient at \(b\) has modulus at most
\(\min(1,1/(2Y\|\xi-b/Y\|))\), taking one at distance
zero. In increasing order of circular distance the
\((j+1)\)-st distance is at least \(j/(2Y)\). Hence
the sum of the moduli is at most \(2+\log Y<2^{28}\).
The constant Fourier term has zero error. The other
terms prove \(\epsilon<2^{-38}\) for (3). Relative to
\(\lambda^2\), (3) costs less than
\[
     2^{-38}(1+2^{-89})(\log X/L_*)\,\log X/3
                 < .000326 ,
\]
using \(\log X<2^{28}\). Together with the uniform bound
this proves the grid estimate in (1).

## Removing the large quotient from the stride

The scaling used here is on the coefficient addresses.
For \(N=7\bmod24\) the ordinary bit counts positive
solutions of \(4x^2+3y^2=N\) modulo two, with \(x,y\)
odd and \(3\nmid x\), as in the
[ordinary calculation](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarystraight.md).
For the sampled prime \(p=5\bmod6\), \((-3\mid p)=-1\).
Every solution at \(p^2N\) therefore has \(p\mid x,y\).
Dividing by \(p\) is a bijection with solutions at \(N\),
including when \(p\mid N\). In particular
\[
                         O(p^2 N)=O(N).
\]
This permits replacing \(A,W\) simultaneously by
\(qA,qW\) inside an ordinary coefficient read, keeping
the tag of each original index. Proof and independent
replay apply to the recovered original \(N_i\).

With \(r_a=aY\bmod q\) there is an exact short formula
\[
             qW=(2^{268}q+2Ca)Y+C\{q(1+2u)-2r_a\}.
\]
The high multiplier is positive below \(2^{475}\), and
the signed low part has magnitude below \(2^{473}\)
by \(C<2^{130}\), \(q<2^{206}\). The residue needs
only \(Y\bmod q\), obtained by a small modular power.
Thus the giant quotient in the definition of \(t\) need
never be materialized to describe the scaled row.
The original intercept still has \(221490596\) random
bits and any computation using the full address must
charge that work.

This is a paper bound with no arithmetic jobs. It proves
the marginal and mean pair inputs to a row calculation.
The response code, composite-mark accounting and cost of
acquiring the actual word require their own estimates.
