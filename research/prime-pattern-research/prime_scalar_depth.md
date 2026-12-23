# How late the root data can change

## Statement · 2026-12-19

For the [physical row](prime_shared_inverse.md) with
the [slope restriction](prime_shared_scalar.md) giving
\(l\mid s\), use \(l=2^{21}-1\), \(a=A/s\) and
\[
  1/65<a<1/60,\quad d=v_2(A+1)=111070071,\quad
  w=v_2(s)\ge d+1,\quad (A(A+1),l)=1 .
\]
The exact valuation follows from the odd multiplier in
the [anchor construction](prime_row_origin.md). At each
prime dividing \(l\), the anchor equals one modulo that
prime. Work over characteristic two.

For **every such slope and anchor** there are 84 actual
reflection pairs, all beginning beyond ordinary degree
\(.2499s\), whose removal can change the two values and
two logarithmic derivatives arbitrarily for each of
the three functions below. The same 84 pairs work for
all three. The choice of subset for a given change may
depend on the function. The argument concerns erasing
cells of one fixed sum. It does not construct two
different admissible anchors or imply a time lower bound
for an algorithm using the entire cell set.

Use the [lift notation](prime_scalar_lift.md). A cell has
\(0<n,v<s,\ n=1\bmod4,\ nv=A+cs\). Set
\[
 u=n+v,\qquad m=\min(u,2s-u),\qquad
 G_{n,v}=\frac{X^c}{(1+X^n)(1+X^v)} .
\]
Sum \(G_{n,v}, (1+X^u)G_{n,v}, (1+X^m)G_{n,v}\)
over all cells to obtain \(\Gamma,\Psi,\Psi_{\min}\),
respectively. Reflection takes \((n,v,c)\) to
\((s-v,s-n,c+s-u)\). Both orientations are allowed
since \(v=3\bmod4\). Equality \(u=s\) would force
\(n^2=-A\bmod7\), impossible. The three root functions
are
\[
        \Gamma/(1+X^s),\qquad
        \Psi_{\min}/(1+X^s),\qquad \Psi .
\]

## Ordinary coefficients beyond the initial cut

Let \(D(X)=\sum_{i\ge0} f(A+i s)X^i\), with \(f\) the
[ordinary norm parity](quadratic_line_radius_strip_riesel.md).
The labels are \(31\bmod96\), hence nonsquares and
\(f(N)=\tau(N)/2\bmod2\). Each unordered divisor pair
has exactly one member \(1\bmod4\). Its two factors
are \(n+ps,v+qs\) for a unique cell and \(p,q\ge0\).
Their quotient index is \(c+pv+qn+pqs\).

The numerator of \(\Psi\) cancels just the terms with
both lifts positive in the expansion of \(G_{n,v}\).
Consequently \(D+\Psi\) is the sum of the true terms
with \(p,q\ge1\). Its first possible degree is at least
\(s+2\sqrt A\), and only \(p=q=1\) can occur below
\(2s\). Thus
\[
         D+\Psi=X^s\sum_{\rm cells}X^{c+u}
                         \pmod{X^{2s}} .                 \tag{1}
\]

Only the side \(u>s\) changes in passing from \(\Psi\)
to \(\Psi_{\min}\). Expressing that side through its
partner with \(u<s\) gives the exact identity
\[
  \Psi_{\min}+\Psi =
      X^s\sum_{u<s}
        \frac{X^c(1+X^{2(s-u)})}
             {(1+X^{s-n})(1+X^{s-v})}.                 \tag{2}
\]
This proves equality with \(D\) below degree \(s\).
One more band can be computed exactly. Put
\(P(X)=\sum_{0\le i<l} f(A+i s)X^i\). Then
\[
  \boxed{\displaystyle
  \Psi_{\min}+D =
      X^s\left(P(X)+\sum_{i=1}^{l-1} X^i\right)
                                      \pmod{X^{s+l}} .} \tag{3}
\]

Indeed every cell coordinate above one is at least
\(b=l+2\), since \(s\) contains all primes through
\(l+1\) and \(A\) is a unit there. Any cell on the
side \(u>s\) has both coordinates above one. The
inequality \(nv\ge b(n+v)-b^2\) on that side implies
\(c>b-b^2/s-a>b-1\). Thus in (2) neither a denominator
shift nor \(c+2(s-u)\) can contribute below \(l\)
after stripping \(X^s\). Here \(c+s-u\) is the
partner's quotient. The remaining cell polynomial
through degree \(l-1\) counts each proper pair once,
since both proper factors of \(N_i<ls\) are below
\(s\). It counts the trivial pair only at \(i=0\),
as the cell \((1,A,0)\). This proves (3) using (1).
In particular the aligned series already differs at
degree \(s\) if \(A\) is prime.

## Contribution of a reflected pair

At \(T=\beta,\beta^3\), write \(x=T^n,\ y=T^v\),
\(B=(1+x)(1+y)\), and \(\lambda(z)=z/(1+z)\).
The two roots have order \(l\). The denominators
are units since \(nv=A\bmod l\). Take the member with
\(u>s\) in the following formulas. The value and the
multiplier giving \(T\,d/dT\) of that value are

| Pair function | Value | Derivative multiplier |
|---|---|---|
| Normalized \(\Gamma\) | \(T^c(1+xy)/B^2\) | \(c\bmod2\) |
| Normalized \(\Psi_{\min}\) | \(T^c(1+xy)(1+(xy)^{-1})/B^2\) | \(c\bmod2\) |
| Raw \(\Psi\) | \(T^c(xy+(xy)^{-1})/B\) | \((c\bmod2)+\lambda(x)+\lambda(y)\) |

To see the division before evaluation put
\(z=X^s,\ x_0=X^n,\ y_0=X^v\). The reflected
\(G\) term is \(X^c z/((z+x_0)(z+y_0))\). Adding
the two terms produces the common numerator
\(X^c(1+z)(z+x_0y_0)\). Cancel \(1+z\) first.
Modulo \((X-T)^2\) one has \(z=1\), so the
denominator becomes a square. Both \(u\) and
\(2s-u\) are even. The common aligned numerator
therefore multiplies the first value by
\(1+(xy)^{-1}\) without changing its derivative
multiplier. In the raw sum the two extra powers
are \(xy\) and \((xy)^{-1}\), leaving one copy
of \(B\) in the denominator. Its logarithmic
derivative is \(\lambda(x)+\lambda(y)\).

## Rank criterion and the small construction

In both panels below \(n=1\bmod l,\ v=A\bmod l\).
The three value factors apart from \(T^c\) are
constant and nonzero, since \(A+1\) is a unit
modulo the odd order \(l\). Suppose each panel
contains 42 cells with consecutive exponents in
an arithmetic progression modulo \(l\), with step
coprime to \(l\), and constant \(c\bmod2\), opposite
between panels. Each panel spans both field values.
Indeed for a step \(b_0\) the two elements
\(\beta^{b_0},\beta^{3b_0}\) are primitive, each
with degree 21 over the binary field. They lie in
different Frobenius orbits since \(3\) is not a
power of two modulo \(2^{21}-1\). A relation among
the 42 vectors would yield a binary polynomial of
degree below 42 divisible by both distinct minimal
polynomials. Initial powers and the nonzero value
factors scale the two components invertibly.

The derivatives form the graph of a fixed diagonal
linear map on the 42 value bits. The two maps differ
by the identity, including for raw \(\Psi\), so the
graphs meet only at zero. This proves rank 84 for
each function. Deleting a subset adds the selected
vectors in characteristic two.

For the registered fixed-side test use \(h=2^{16}\)
and
\[
      n=1+j s/h,\qquad v=A+j s/h-\kappa s .
\]
Use \(j=h/2,\ldots,h/2+41\) with \(\kappa=0\),
and \(j=h-384,\ldots,h-343\) with \(\kappa=1\).
Then \(u>s\) on both panels and
\[
      c=j(A+1)/h+j^2s/h^2-\kappa n
       =j(A+1)h^{-1}-\kappa\bmod l,\qquad
      c=\kappa\bmod2 .
\]
The reflected quotient is smaller. On the second
panel, writing \(\delta=1-j/h\), it is
\(\delta(1+\delta-a)s-1-\delta>s/194\).
On the first it exceeds \(.24s\). The same
rank thus holds beyond the registered \(s/256\).

## Moving both panels toward the middle

Define \(h,r,e\) below, then put
\[
    n=1+j s/h,\qquad v=A+j s/h-e s/r,\qquad
    f_0=a-e/r,\qquad t_0=(1-f_0)/2 .
\]
Choose \(j/h\) just above \(t_0\). The two coordinates
are positive and below \(s\), with \(u>s\).
In each construction \(4l\mid s/h,\ 4l\mid s/r\).
Thus \(n=1\bmod4,\ n=1\bmod l,\ v=A\bmod l\).

**Case \(w>2d\).** Take \(h=2^d,\ r=1,\ e=0\).
Use the first 84 consecutive integers above \(h t_0\),
split by parity. Here
\[
    c=j(A+1)/h+j^2s/h^2 .
\]
The first coefficient is odd and the second is even
and divisible by \(l\). Each panel has constant parity
and has step \(2(A+1)h^{-1}\bmod l\), a unit.

**Case \(w\le2d\).** Put
\[
 h=2^{\lceil w/2\rceil+5},\quad r=h^2/2^w\in\{1024,2048\},
 \quad Q=s/2^w,\quad B_0=(A+1)r/h .
\]
Here \(Q\) is odd and divisible by \(l\), and
\(v_2(B_0)=d-\lfloor w/2\rfloor+5\ge5\).
Take \(e\) nearest \(r a\) in the class \(Q\bmod8\).
Then \(|f_0|\le4/r\). For
\(F(j)=Qj^2+B_0j\), choose an odd \(j_0\) with
\(F(j_0)=e\bmod r\). Starting with \(j=1\)
solves the equation modulo eight. At each precision
\(2^k,\ k\ge3\), adding \(2^{k-1}\) changes \(F\)
by \(2^k\bmod 2^{k+1}\) because \(Qj+B_0/2\) is
odd. This proves existence by lifting one bit at a time.

Use \(j_0\) and \(j_0+r/2\) modulo \(r\) as the two
classes. In each take the first 42 representatives
strictly above \(h t_0\). The quotient is
\[
     c=\frac{F(j)-e n}{r}.
\]
Since \(2r\mid s/h\), this is integral with the
parity of \((F(j)-e)/r\). An increment \(r\)
preserves that parity, while an increment \(r/2\)
changes the quotient of \(F\) by \(Qj+Qr/4+B_0/2\),
an odd integer. Modulo \(l\),
\[
       c=(A+1)h^{-1}j-e r^{-1} .
\]
The step is \(r(A+1)h^{-1}\), again a unit.
The rank criterion applies in both cases.

Finally let \(\eta=j/h-t_0\). Both cases have
\(0<\eta\le\max(84,42r)/h<2^{-100}\) and
\(|f_0|<1/60\). The smaller quotient is
\[
 \frac{c+s-u}{s}
  =\frac{1-f_0^2}{4}-\eta+\eta^2
     -\frac{(1-f_0)/2-\eta+a}{s}
  > .2499 .
\]
All selected pairs are distinct since their chosen
members have \(u>s\) and distinct first coordinates.
Each pair starts at its smaller quotient, with
coefficient one. Division by \(1+X^s\) preserves that
leading ordinary term. No single pair can start at
or above \(s/4\), since its member with sum below
\(s\) has product below \(s^2/4\). Combinations of
pairs can have additional cancellations.
