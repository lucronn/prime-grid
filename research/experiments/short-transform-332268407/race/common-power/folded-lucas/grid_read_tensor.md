# Matrix ranks across the cubic tower

At the two [scan depths](grid_read_cube.py) the unreduced coefficient
array has exact binary rank **2,048** across every cut with at least
seven variables on either side after 14 Cartier steps. The ranks
double at every step tested from step four through step fourteen.
A carry-word calculation gets these ranks using only the two ends
of the tower.

Reducing every cubic power into the next variable raises the middle
rank above **104 million at step four**. This also happens when
reducing in the opposite direction, or towards any single chosen
variable. These results concern storing the coefficient array by
a product of matrices in tower order. They leave open implicit
calculations of a single output. [Replay](grid_read_tensor.py)

## Which matrix?

Work over \(\mathbf F_2\) with
\[
 \phi(x)=x+x^2+x^3,\qquad x_i^3=\phi(x_{i+1}),\qquad 0\le i<d .
\]
Strip off the common powers of \(x_0,x_d\) tracked by the
[Cartier update](grid_read_cube.cpp). Index a matrix's rows by
exponents through \(x_j\), and its columns by the remaining
exponents. An ordered matrix product with inner dimension \(b\)
at this cut factors the matrix through a space of dimension \(b\).

In the unreduced array the first \(d-1\) exponents range from zero
through four, and the last through two. In a reduced array choose
one free variable \(x_h\). Eliminate all powers of degree three or
higher at the other sites, towards \(x_h\). Each such variable has
exponents zero through two. The free variable can have higher powers.

| Depth \(d\) | Middle cut \(j\) | Raw step 4 | Reduced towards \(x_0\) | Reduced towards \(x_d\) |
|---:|---:|---:|---:|---:|
| 209,590,335 | 104,795,167 | 2 | 104,795,168 | 104,795,169 |
| 209,590,340 | 104,795,170 | 2 | 104,795,171 | 104,795,172 |

## Group several steps by the carry bits

The initial polynomial is \(\prod_{i=1}^d(1+x_i^2)\), with controls
\(16,1\). After three steps the polynomial still factors into one
factor \(p_i\) per site. At interior sites these are \(x^2\) for
odd \(i\) and \(x+x^2\) for even \(i\). At the terminal site they
are 1 for odd \(d\) and \(1+x\) for even \(d\).

Indeed the first step gives \(x+x^2\) throughout the interior.
On the second step an odd site receives a carry, and
\((x+x^2)\phi=x^2+x^5\) produces \(x^2\) on both outgoing carries.
An even site receives their sum, and \((x+x^2)(1+\phi)=x+x^5\)
produces \(1+x^2\) on carry one. At the terminal site \(1+x\)
from the first step gives 1 or \(1+x^2\) on the second. The third
step has no interior carries and gives the stated factors.

Take \(r\) more steps and \(H=2^r\). Encode the incoming and
outgoing carry words as \(c,b\in[0,H)\), earliest bit first at
the low end. The local matrix for output power \(y\) is
\[
 A_{i,y}[c,b]=[x^{H(y-2)+2+3b}]p_i(x)\phi(x)^c .
\]
For an incoming bit one, multiply by \(\phi\), otherwise by one.
For a resulting exponent \(e\), the outgoing bit is \(e\bmod2\)
and the next exponent is \((e+2-3(e\bmod2))/2\). Summing these
updates with weights \(1,2,\ldots,H/2\) gives the formula by
Frobenius. Each exponent selects a unique outgoing word because
three is odd.

The \(x_0\) control is three after the first three steps. The same
update gives the initial carry word \(3^{-1}\bmod H\). Put \(R=3^d\)
and let \(\epsilon=3\) for odd \(d\), 1 for even \(d\). The second
control after those three steps is \((1+(8-\epsilon)R)/8\).
Thereafter its updates are \(a\mapsto(a+\delta R)/2\)
with \(\delta=a\bmod2\). At the terminal site retain exponents of
parity \(1-\delta\) and halve with rounding down. Hence the last
column is
\[
 B_y[c]=[x^{Hy+f}]p_d(x)\phi(x)^c,\qquad
 f=\big((3^{-d}-\epsilon)\bmod 8H\big)/8.
\]
In fact the \(\delta\) word is minus the starting second control
divided by \(R\) modulo \(H\), and \(f\) is its bitwise complement.

Contracting from the left gives rows in dimension \(H\), and
contracting backwards from the right gives columns in the same
dimension. If both span, the matrix rank is exactly \(H\).
The matrix \(A_{i,2}\) is unit triangular since
\(p_i(x)\phi(x)^c\) is monic of degree \(2+3c\).
Once an end spans, extending it by any number of sites retains the
full span. Exact elimination gives these shortest lengths, including
the terminal site on the right.

| Steps | Rank | Left length | Right at 209,590,335 | Right at 209,590,340 |
|---:|---:|---:|---:|---:|
| 4 | 2 | 1 | 1 | 1 |
| 5 | 4 | 3 | 2 | 4 |
| 6 | 8 | 3 | 3 | 4 |
| 7 | 16 | 4 | 3 | 4 |
| 8 | 32 | 4 | 4 | 4 |
| 9 | 64 | 4 | 4 | 4 |
| 10 | 128 | 5 | 5 | 5 |
| 11 | 256 | 5 | 5 | 5 |
| 12 | 512 | 6 | 5 | 6 |
| 13 | 1,024 | 6 | 6 | 6 |
| 14 | 2,048 | 7 | 7 | 7 |

## Exact ranks after the cubic reductions at step four

Here \(H=2\), and \(f=0\) at both actual depths, since
\(d=0\) or \(3\bmod4\). The two interior polynomial matrices
\(\sum_y x^y A_{i,y}\) and the terminal column are
\[
 A_{\rm odd}=\begin{pmatrix}x^2&0\\x^3&x+x^2\end{pmatrix},
 \qquad
 A_{\rm even}=\begin{pmatrix}x^2&1\\x^2&x^2\end{pmatrix},
 \qquad B=\binom{1}{x^{1+[d\ {\rm even}]}} .
\]

### Towards the last variable

Allow the carry \(c\) to be any nonnegative integer. Its low bit
is the old carry and each extra two units multiply the incoming
polynomial by one more \(\phi(x)\). The same coefficient formula
applies to reduced powers \(y=0,1,2\) and unrestricted \(b\).
Indeed an incoming factor \(\phi(x)^a\) after halving powers lifts
to \(\phi(x)^{2a}\) before halving. Reducing \(x^{y+3a}\) sends
\(a\) extra factors of \(\phi\) to the next site, adding \(2a\)
to \(b\). The initial carry is one.

After \(j\) sites the reachable carry indices are bounded by \(j+1\),
since one site raises the maximum by at most one. After one site
the row span has basis \(e_1,e_2\), and after two it has basis
\(e_0+e_1,e_1+e_2,e_2+e_3\). The third produces the full span
\(e_0,\ldots,e_4\) by the matrices above. Inductively output two
retains all old indices by triangularity. At site \(i\), input
\(c=i\) and output zero give a leading entry at \(b=i+1\)
with coefficient \(i+[i\ {\rm even}]=1\) modulo two, by the
next-to-leading term of \(p_i\phi^i\).

All these carries are distinguishable at the right end. Take
output two on every remaining interior site. This preserves the
largest carry with coefficient one. For carry \(c\) the terminal
polynomial then has degree
\(\lfloor(3c+[d\ {\rm even}])/2\rfloor\), strictly increasing
in \(c\). If the top exponent before halving is odd, the
next-to-leading coefficient is one by the same parity test.
Therefore **the rank is \(j+2\)** for \(3\le j<d\).

### Towards the first variable

Write \(z=x_j^3\). Reduce the suffix to exponents below three,
retaining polynomial coefficients in \(z\). For each suffix
monomial this gives a column \((f_0(z),f_1(z))\) indexed by the
old carry. Multiplication by the prefix is injective on these
columns for \(j\ge3\). To see this, reduce the prefix towards
\(x_j\), leaving \(x_j^3=z\). Its rows span \(e_0,e_1\) by the
previous calculation, where carry \(2a+b\) represents \(z^a e_b\).
Thus both polynomials can be recovered. Changing to the basis with
\(x_0\) free on that same side preserves injectivity.

Let \(E_t\) denote all polynomial pairs of degrees at most
\((t,t)\), and \(O_t\) degrees at most \((t,t+1)\).
The terminal columns span \(E_0\). Moving left, at site \(i\)
multiply the previous pair evaluated at \(x^3\) by \(A_i(x)\)
and reduce \(x^3=z+x+x^2\). Take the span of the three coefficient
pairs at \(1,x,x^2\). The exact transitions are
\[
 E_t\xrightarrow{\rm odd}O_t,\qquad
 O_t\xrightarrow{\rm even}E_{t+1},\qquad
 E_0\xrightarrow{\rm even}E_0 .
\]
For the degree bounds use that the leading power of \(z\) in
\(x^{3a+b}\), \(0\le b<3\), is \(z^a\) with coefficient \(x^b\)
plus lower powers of \(x\). This follows by expanding
\((z+x+x^2)^a x^b\).

For the odd transition, input \((z^a,0)\) gives a leading
\(z^a\) in the first coordinate of the \(x^2\) coefficient
and a leading \(z^{a+1}\) in the second coordinate of the
constant coefficient. Input \((0,1)\) supplies the constant
second vector. These vectors span by ascending degree.
For the even transition input \((0,z^a)\) gives both leading
directions at degree \(a\) from the constant and \(x^2\)
coefficients. This proves the transitions.

Counting the dimensions at the cut gives rank **\(d-j+1\) for
even \(d\)** and **\(\max(2,d-j)\) for odd \(d\)** when
\(3\le j<d\).

For a free variable anywhere on one side of a cut, the rank
is the same as when it is at the far end of that side. The
relations are monic cubics in the variable being eliminated.
Adjoining variables outward from a chosen free variable gives
a free polynomial basis with all other exponents below three.
Moving the free variable within one side thus amounts to an
invertible change of basis on that side alone.

## Finite checks

The packed carry maps agreed with all 35,100 entries of the native
dense calculation tested at depths 3 through 6. Direct cubic folds
also checked the step-four rank formulas at depths 4, 7 and 8.
Here are ranks observed separately at depth 9, whose terminal
parity differs from the two actual depths.

| Steps | Cut after variable 4, raw / left / right | Cut after variable 5, raw / left / right |
|---:|---:|---:|
| 4 | 2 / 5 / 6 | 2 / 4 / 7 |
| 7 | 16 / 44 / 42 | 16 / 35 / 53 |
| 10 | 126 / 243 / 81 | 121 / 81 / 243 |
| 14 | 136 / 243 / 81 | 138 / 81 / 243 |

One low-priority single-threaded replay took 2.68 CPU seconds,
excluding compilation.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_read_tensor.py
~~~
