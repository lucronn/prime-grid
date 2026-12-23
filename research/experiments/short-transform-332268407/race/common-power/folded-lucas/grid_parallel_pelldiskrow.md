# The paired disk row in base four

At the [full endpoint](grid_parallel_pelldiskendpoint.md), pairs of
entries in the inverse column share a single coefficient. Combining
the two weights at each pair leaves exactly
\(5\cdot3^{166096401}\) indices per later output, down from a row
of length \(2^{332192806}\). The remaining count exceeds
\(2^{263256569}\). The base-four rule specifies these indices
implicitly. Reading each one separately is still infeasible.

The [replay](grid_parallel_pelldiskrow.py) checks the weights, combines
them with the actual inverse series on reduced inputs and recovers
the raw circle counts. It uses the [constructed prize constant](grid_parallel_pelldisk.md)
to count the terms in the first output, where the support is shorter.

## A row with three possible powers

Use \(h=B=16^r,\ r\ge2,\ L=B/4,\ M=L/4=4^m,\ m=2r-2\).
Take \(0<K<B,\ K=1\bmod240\) and set
\[
 d=L-1-\eta=2(L-4)/15,\quad i=(B-K-15)/60,\quad
 p=(L+2)/3,\quad C(x)=1+x+x^2 .
\]
The formulas for the left row also hold when h is a smaller power
of 16, using \(B=h\) in the row parameters. All series here are
binary. Write \(u=\lambda(z)\), \(x=u/(1+u)\), and use \(z=z(x)\)
for the inverse of x. The section operator is
\(\Lambda_{a,b}F=\sum_{j\ge0}[x^{aj+b}]F\,x^j\).

Under the involution \(u=x/(1+x)\), the endpoint weights become
\[
 \ell_j(u(x))=(1+x)^{-13/15} C(x)^{-1/3}
             \Lambda_{L,L-1}\left(x^{\eta+j} P(x)\right),\qquad
 P=(1+x)^{L-3}C(x)^p .                                      \tag{1}
\]
Indeed change variables in the differential for the \(L-1\) section.
The original unit \((1+u)^{2/15} C(u)^{2/3}\) contributes
\((1+x)^{-22/15} C(x)^{2/3}\). Including \(u^\eta\) and \(du/dx\)
makes the exponent of \(1+x\) equal to
\(-\eta-52/15=-3-13L/15\). Taking out L-th powers gives
\(P(x)(1+x)^{-28L/15}C(x)^{-L/3}\).
After the section, the derivative \(dx/du\) and the outside
\(1+u\) supply one power of \(1+x\), proving (1).
The change-of-variable rule used here is
\(\Lambda_{L,L-1}^u f=(dx/du)\Lambda_{L,L-1}^x(f\,du/dx)\)
with the right side evaluated at \(x=x(u)\). It follows by pairing
both sides against Laurent monomials via formal residues and using
\(\operatorname{Res}(g\Lambda_{L,L-1} f)=\operatorname{Res}(g^L f)\)
in the same coordinate.

Let \(a=(d-j)\bmod L\). After removing the common unit in (1)
the j-th weight is \(x^{[j>d]}(P_a+xP_{a+L})\), where \(P_b\)
denotes the coefficient of degree b. Write \(a=4k+e\), \(0\le e<4\).
Define \(R_k\) as one if no base-four digit of k is 3, and zero
otherwise. Write \(U_k=\sum_{v=0}^k R_v\bmod2\). Then
\[
 (P_a,P_{a+L})=
 \begin{cases}
   (R_k,R_k) & e=0,1,\\
   (U_k,1+U_k)& e=2,3.
 \end{cases}
\]
To see this, set \(R(X)=C(X)^{(M-1)/3}\),
\(T(X)=(1+X)^{M-1}R(X)\).
Since \((M-1)/3=\sum_{j<m}4^j\), the factors \(C(X^{4^j})\)
give exactly the allowed digits of R. Now
\(P=(1+x+\cdots+x^5)T(x^4)\) and
\((1+X)T=(1+X^M)R\). The two low residues use consecutive
differences of T. The other two use T itself, whose lower half
is the prefix sum of R and whose upper half differs by one
since \(R(1)=1\).

The resulting support size is \(L/2+2\cdot3^m\). A single weight
can be computed directly from the digits. The parity \(U_k\)
equals one plus the XOR of the low bits of all digits strictly
before the first 3 from the high end, or of all digits if 3
is absent. In a lexicographic count, each smaller allowed digit
leaves an odd number of allowed suffixes. A first 3 supplies
three choices and stops the scan. In its absence k itself
supplies the last one.

## Combining the right column

The column \(c=D^{-1}e_i\) of the [endpoint formula](grid_parallel_pelldiskendpoint.md#a-single-column-for-the-prime-grid)
satisfies
\[
 \sum_{j=0}^{L-1}x^j c_j(z(x))^L
 =z(x)^i(1+u^3)/\psi(z(x))^2=(1+x^3)x^i g(x)^2,\qquad
 g(x)=\frac{(z(x)/x)^{i/2}}{(1+x)^2\psi(z(x))}.
\]
Here i is even and \(\psi(z)=\sum_{j\ge0}z^{j(j+1)/2}\).
The equality follows from \(1+u^3=(1+x^3)/(1+x)^4\).
Thus entries \(2j\) and \(2j+3\bmod L\) share a series, with one
extra factor x for the wrap from \(L+1\) to 1.

Bring these L-th powers inside the section of (1). Since d and i
are even, only the even exponents of \((1+x^3)P\) contribute.
That even part is exactly
\[
 \operatorname{even}((1+x)^{L-2} C(x)^{p+1})
      =(1+x^L) C(x)^p .
\]
Divide the exponents by two and pull out the common factor to get
\[
 \ell c=(1+x)^{2/15}C(x)^{-1/3} A(x),\quad
 A=\Lambda_{H,N}\big(C(x)^{p/2} g(x)\big),\qquad
 H=B/8,\quad N=(d-i)/2=(B+K-17)/120 .                        \tag{2}
\]
For the raw marks this gives a short decoder
\[
 \boxed{\displaystyle \sum_t b_t z^t=R_{15}(z)^2 A(x(z))},
 \qquad R_{15}(z)=\sum_{a>0,\ a^2=1\bmod15} z^{(a^2-1)/15}.
\]
Indeed \(J=\mathcal L(u)^{2/15}\ell c/(1+u)\), and the raw
decoder multiplies by \(1+u^3\) after substituting \(u=\lambda(z)\).
Use \(R_{15}^{15}=\mathcal L(1+u)^4 C(u)^5\) from the
[theta identities](grid_parallel_pelldisketa.md).
A raw mark can also occur on a composite with a square divisor.
The [selection and proof](grid_parallel_pelldiskfull.md) still apply.

## Exact support and repeated sections

The remaining kernel factors as
\[
 C(x)^{p/2}=C(x)^3\prod_{j=0}^{m-2} C(x^{8\cdot4^j}).
\]
The first factor has support \(\{0,1,3,5,6\}\). Hence the indices
of g in \(A_t\) are
\[
 N+Ht-8k-e\ge0,\quad
 0\le k<4^{m-1},\ R_k=1,\quad e\in\{0,1,3,5,6\}.              \tag{3}
\]
There are no duplicates. The kernel degree p is below H, so the
sets of indices are disjoint across t. Every \(t\ge1\) uses
\(5\cdot3^{m-1}\) positions. This counts symbolic inputs, before
using any additional structure in g.

The same product also specifies a short chain of section operators.
Start with \(\Lambda_{8,N\bmod8}(C^3 g)\). For the \(m-1\)
base-four digits e of \(\lfloor N/8\rfloor\) from the low end,
replace the current series f by \(\Lambda_{4,e}(C f)\).
Frobenius brings down one additional factor C each time.
This representation requires an implicit action on the series
to make the repeated steps economical.

## The first output at prize size

Here \(m=166096402\), \(b=m-1\). Reconstructing \(Z_0\) in
\(K=1+2^{330095656}Z_0\) gives the following leading base-four
digits of \(\lfloor N/8\rfloor\) padded to b digits:
\[
                   (01)^{154434}\,023 .
\]
This check only uses the top 308,871 digits. Explicitly the number
before rounding is \((4^b+2^{330095650}Z_0-1/4)/15\).
The discarded low bits of the shifted odd integer are sufficient
to absorb the subtraction of \(1/4\).

At the other end, the low 165,047,825 base-four digits are fixed
by \(\lfloor(4^b-1/4)/15\rfloor\) since \(15\mid Z_0\).
They read \((01)^{82523912}0\) from the low end. Thus the first
82,523,912 pairs of four-way sections repeat the single operator
\(f\mapsto\Lambda_{16,4}(C^5 f)\) after the initial eight-way
section. The same operator acts on different series at each step.
For arbitrary intermediate input f, these powers are linearly
independent even on the constant output. After n pairs, that bit is
\([x^{4(16^n-1)/15}] C(x)^{(16^n-1)/3} f\) by Frobenius.
The largest index of f entering this bit increases strictly with n
and has coefficient one. A shorter linear recurrence for all inputs
would contradict this triangular system. The argument leaves open
a recurrence specific to g.

Since this upper limit contains a 3, every allowed k below it
permits all five low offsets. Counting smaller allowed prefixes
in base three gives
\[
 \#\text{inputs at }t=0
 =\frac58\left(3^{166096401}+5\cdot3^{165787532}\right).
\]
The binary logarithms for the first and each later output are
263,256,566.412 and 263,256,569.412 rounded to three decimals.
Even the first leaves over \(2^{263256566}\) terms under explicit
enumeration. These support counts place no lower bound on methods
evaluating the sum as a whole.

## Checks

The [script](grid_parallel_pelldiskrow.py) compared 86,016 bits
to the original left-row computation at widths 64, 1,024 and
16,384. It checked every pair of weights including the wrap and
found 15, 135 and 1,215 surviving pairs respectively.
For the reduced calculation it built the entire required prefix
of g by triangular reversion, checked (3) against both the digit
sections and literal polynomial multiplication, then compared the
decoded marks to direct circle counts.

| B | K | Labels | First terms | Each later output |
|---:|---:|---:|---:|---:|
| 256 | 1 | 64 | 2 | 15 |
| 256 | 241 | 64 | 3 | 15 |
| 4,096 | 1 | 8 | 17 | 135 |
| 4,096 | 3,841 | 8 | 32 | 135 |
| 65,536 | 1 | 1 | 152 | 1,215 |

The five checks covered 145 positions and took about two CPU
seconds together with the row and prize-constant checks.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskrow.py
~~~
