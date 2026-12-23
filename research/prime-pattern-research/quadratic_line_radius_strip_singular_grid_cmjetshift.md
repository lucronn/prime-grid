# The next translated digit and exact orders of index differences

## Protocol · 2026-12-19

Extend the [translated shift](quadratic_line_radius_strip_singular_grid_cmrootcut.md)
by one digit. Predict its first permitted error coefficient
is \(\omega\) at spacing two and zero at larger dyadic
spacings. In the original normalized roots predict the
order of every \(r\)-th forward difference is
\(2\lceil r/2\rceil\), with coefficient \(\omega\) for
even \(r\), and \(1\) or \(1+\omega\) according as the
starting index is even or odd for odd \(r\).

Check the first two roots through degree two by exhaustive
lifting on the original cone determinant. Test the laws
on fresh indices 40 through 56 to 18 digits, including
all pairs at gaps 2, 4 and 8 and all visible orders of
differencing. Reject at the first discrepancy. As a
control require the rule omitting the exceptional digit
at spacing two to fail. No fitted parameters, production
powers or accelerator.

## Statement

Use \(Y=1+z\), \(\omega^2+\omega+1=0\), the
[normalized units](quadratic_line_radius_strip_singular_grid_cmslope.md)
\(\gamma_i(0)=\omega\), and the forward difference
\(\Delta f_i=f_{i+1}+f_i\). For every \(i\ge0\) and
power of two \(L\ge2\),
\[
   \gamma_{i+L}+Y^L\gamma_i
       =[L=2]\,\omega z^{2L}\pmod {z^{2L+1}}.                 \tag{1}
\]
For every nonnegative integer \(r\),
\[
 \begin{aligned}
  \Delta^r\gamma_i&=z^r\gamma_i \pmod {z^{r+2}}
                                              &&(r\ {\rm even}),\\
  \Delta^r\gamma_i&=z^{r-1}\Delta\gamma_i \pmod {z^{r+2}}
                                              &&(r\ {\rm odd}),\\
  [z^2]\Delta\gamma_i&=1+(i\bmod2)\omega .
 \end{aligned}                                                \tag{2}
\]
Thus \(v_z(\Delta^r\gamma_i)=2\lceil r/2\rceil\).

## The constants in the branch discrepancy

Use the notation \(c_r=[Z^{2r}]U_r\), \(Z=z^2\),
of (2) of the [translated shift proof](quadratic_line_radius_strip_singular_grid_cmrootcut.md).
The coefficient is independent of the branch variable
\(t\), so set \(t=0\). At a power of two \(r\) the
forward difference of order \(r\) in the branch argument
\(x\) is the sum of its two endpoint values. Therefore
\[
 c_r=[Z^{2r}]\big((1+Z)^{\log_5(1+4r)-r}+1\big).
\]
Clearly \(c_1=0\). For \(r\ge2\) dyadic,
\(5^r-1-4r=8r\bmod16r\). Indeed the quadratic term
is \(8r(r-1)\) and the terms of order \(j\ge3\) have
two-adic valuation at least \(v_2(r)+2j-v_2(j)\).
Since \(v_2(5^a-5^b)=2+v_2(a-b)\), the exponent in the
last display has two-adic valuation \(1+v_2(r)\).
Its first occupied bit has value \(2r\), giving
\(c_r=1\) by the binary binomial rule.

## One more digit in the homogeneous equations

Keep the notation of the translated proof. Write
\[
 I=i+L,\quad R=L/2,\quad T=X(X+1),\quad
 A=X^L+X^{4L},\quad c=c_L+c_R,\quad D=T^R+c .
\]
Use the inverse \(X(T)=\sum_{a\ge0}T^{2^a}\) at zero.
The old polynomial is \(P=T^i+zP_1+\cdots\), with
\[
       P_1=\omega^{-1}XT^i+W_1(T),\qquad \deg W_1\le i
\]
by its degree bound and its sum with the translate by
one. The new trial polynomial through order \(2L\) is
\[
 (T^L+z^L T^R+z^{2L}Y^{-L} A)P+z^{2L}Q,\qquad
 Q=XDT^i+W(T),\quad \deg W<I ,
\]
at trial unit \(Y^L\gamma_i\). Work homogeneously
before normalizing the central input. The normalization
has constant one and preserves the first residual digit.

**High columns.** The discrepancy in the even output
at order \(2L\) cancels as a whole polynomial. In the
odd output it equals
\[
 D T^i + A T^i + Q(1+X)=(A+XD)T^i+W(T).
\]
The low \(I\) coefficients vanish by the choice of \(W\).
Consequently the coefficient at \(X^I\) is the coefficient
at \(T^I\) after substituting \(X(T)\). It is
\[
 [T^L](A(X(T))+X(T)D)=1+1+c=c ,
\]
since \(L-R=R\) is dyadic. Only columns \(2I+1,2I+2\)
have output delay one among the high columns. The
unmatched input \(z^LX^RP\) costs at least \(2L+R+1\)
there. Hence the entire high input correction at order
\(2L+1\) is \(\omega^{-1}c X^{2I+1}\).

**Even columns through the center.** The unmatched
input at an even column \(m\le2I\) costs at least
\[
 L+2I+1-m+\max(0,m-R-2i)\ge2L+R+1 .
\]
This extra one also handles \(L=2\). The input side
of \(z^{2L}Q\) cannot reach the center because
\(\deg Q<2I\), and all lower even inputs have delay
at least three. The odd columns below the center
can be prescribed freely at this digit by interpolation.

Before the high input correction the even discrepancy at
order \(2L+1\), as a polynomial in the output variable
now denoted by \(X\), is
\[
               D P_1(1+X)+A\omega T^i+Q(X).                  \tag{3}
\]
Indeed the second branch uses only even \(z\)-powers
on a constant input, so the order-\(2L\) discrepancy
of the first two multipliers acts on \(P_1\) at the
next digit. The affine branch commutes with the
two multipliers to this precision since its argument
differs from \(X\) by \(O(Z^3)\). The multiplier
\(Y^{-L} A\) is \(A\) through degree one and \(A\)
is invariant by translation. It gives \(A[z]E(P)\)
with \([z]E(P)=\omega T^i\). Finally \([z]E(Q)=Q(X)\).

At this digit, a low polynomial correction of degree
below \(2I\) changes the even output by an arbitrary
polynomial in \(T\) of degree below \(I\). Its invariant
part can then fit the low odd equations. Thus the
remaining scalar error is exactly \([T^I]\) after
substituting \(X(T)\), including the high correction.
In (3) the term \(DW_1(T)\) has degree below \(I\).
The three terms contribute
\(\omega^{-1}(1+c),\ \omega,\ 1+c\), respectively.
The high correction adds \(\omega^{-1}c\), since
\(X^{2I+1}+(1+X)^{2I+1}\) is monic of degree \(I\)
in \(T\). Their sum is \(c\).

The derivative of the normalized scalar residual after
dividing by \(z\) is \(1+\omega^{-2}=\omega^{-1}\).
Hence the actual normalized unit differs at \(z^{2L}\)
by \(\omega c\), proving (1).

## All orders of differencing

Put \(G_i=Y^{-i}\gamma_i\). For \(k\ge2\) let \(L\)
be the highest power of two at most \(k\). Equation
(1) says that \(\Delta^L G_i\) has order at least
\(2L\), and its coefficient at that degree is constant
in \(i\). For \(k=L\), \(2L\ge k+2\). For \(L<k<2L\)
another difference removes that constant digit,
giving order at least \(2L+1\ge k+2\). Therefore
\[
 \Delta^r\gamma_i
  =Y^i\sum_{k\subseteq r}z^{r-k}Y^k\Delta^kG_i
  =Y^i\big(z^rG_i+[r\ {\rm odd}]z^{r-1}Y\Delta G_i\big)
                                      \pmod {z^{r+2}} .
\]
The sum is over binary submasks. For \(r=0\) omit
the second term. This proves the two congruences in (2).

The first two roots are \(\omega+z+z^2\) and
\(\omega+z\) modulo \(z^3\). For a finite check, use
the depth-three cone determinant at precision 16.
The relative precision after normalization at \(i=0,1\)
is at least 11 and 4 respectively by minimizing
\(\max(16,\lceil j^2/2\rceil)+2i(i+1)-(2i+1)j\)
over \(j\ge0\). The minimum occurs at \(j\le8\) in
both cases. Enumerating all sixteen lifts of each
constant term through degree two gives just the roots
displayed. Equation (1) at \(L=2\) adds \(\omega\)
to the quadratic digit after every two steps, fixing
the lower digits. Thus \(\Delta\gamma_i\) begins at
degree two with coefficient \(1\) for even \(i\)
and \(1+\omega\) for odd \(i\), as claimed.

## Checks and cost

The [replay](quadratic_line_radius_strip_singular_grid_cmjetshift.py)
verified both three-digit seeds on the cone determinant,
all 37 shifted pairs and 153 leading coefficients
through order 16 on the fresh indices. Dropping the
spacing-two exception failed 15 comparisons. The fresh
range uses the existing eigenvector solver, and the
two seeds use independent cone arithmetic. A separate
proof review checked the branch constants, both boundary
columns at spacing two, the scalar residual and the
case \(k=2L-1\) in the difference bound.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmjetshift.py
~~~

Cost **.11 M4 CPU seconds**, .13 wall, peak RSS
18,677,760 bytes. The exact leading orders by themselves
still permit an unbounded number of nonzero differences
as the needed precision grows. The next test is to sum
the differences against the desired group coordinate
before enumerating their orders.
