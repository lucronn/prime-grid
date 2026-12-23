# The ordinary label and its root carry

## Test · 2026-12-19

Use the [quarter scalar](prime_shared_scalar.md) as a
template for the actual labels \(N_i=A+i s\). Compare the
ordinary prefix and the complete rational sum at each
public phase, including the first derivative. Reject a
direct replacement if the missing carry contains the
entire desired value. Use the [full guard](prime_shared_inverse.md)
and the slope progression giving \(l\mid s\), with
\(l=2^{21}-1,\ B=l+1,\ H=332192840,\ X=2^H\).
Write \(T=\beta\) or \(\beta^3\). Both have order \(l\).
All series and evaluations below have characteristic two.

For the quarter expression itself, the summand \(W\)
is the logarithmic-variable derivative \(w\,d/dw\)
of \(w^c/((1+w^n)(1+w^v))\) evaluated at \(w=U\).
Both indices are odd. On an ordinary prefix this operator
deletes every even quotient, including the turns \(4i\)
of the normalized row. For a direct comparison with the
norm, change the cell modulus to \(s\), the residue to
\(A\), and orient by the class \(1\bmod4\).

## Ordinary prefix

Let \(\mathcal C\) comprise the cells
\[
  0<n,v<s,\qquad n=1\bmod4,\qquad nv=A+cs,\quad c\in\mathbb Z .
\]
Here \(0<A<s\), so \(c\ge0\). Define
\[
  \Gamma(w)=\sum_{\mathcal C}
     \frac{w^c}{(1+w^n)(1+w^v)},\qquad
  P(w)=\sum_{i=0}^{l-1} f(N_i) w^i ,
\]
where \(f(N)\) is the parity of the positive representations
\(4x^2+3y^2=N\). Each \(N_i=31\bmod96\) is a nonsquare
since \(N_i=3\bmod4\). By the [Eisenstein count](quadratic_line_radius_strip_riesel.md),
\(f(N_i)=\tau(N_i)/2\bmod2\). The congruence modulo
96 forces \(3\nmid x,\ y=\pm3\bmod16\), giving the
same marker as the [two theta series](prime_shared_cut.md).
Each unordered divisor pair has exactly one member
\(1\bmod4\), the other \(3\bmod4\).

Write the oriented positive divisors as \(n+as,v+bs\).
Neither residue can be zero because \(0<A<s\). Their
true quotient is \(c+av+bn+abs\), and the expansion in
\(\Gamma\) uses \(c+av+bn\). With both lifts positive,
even the smaller quotient is at least \(n+v\ge2\sqrt A\).
Thus the coefficients agree at every index \(i<2\sqrt A\).
The full guard supplies an inert prime of valuation one
at every \(l\le i<2l\), hence no representation there.
In particular
\[
           \Gamma(w)=P(w)\pmod{w^{2l}}.                  \tag{1}
\]
With only the earlier \(l-1\) guards the same argument
ends at modulus \(w^{2l-1}\).

## Paired values and first derivatives

Every denominator is invertible at \(T\), since
\((A,l)=1\) and \(l\mid s\). The involution
\[
       (n,v,c)\longmapsto(s-v,s-n,c+s-n-v)
\]
preserves orientation since \(4\mid s\). A fixed point
would give \(n^2=-A=-1\bmod7\), impossible. The ratio of
the reflected term to the original one is
\[
         \frac{w^s(1+w^n)(1+w^v)}
              {(w^s+w^n)(w^s+w^v)} .
\]
It equals one modulo \((w-T)^2\), since \(2l\mid s\).
The complete sum therefore has zero value and zero
linear coefficient there, pair by pair.

Define the regularized high carry by the rational function
\(C(w)=(\Gamma(w)+P(w))/w^{2l}\). Equation (1) makes it
regular at zero. It is regular also at \(T\), where
\(w^{2l}=1\bmod(w-T)^2\). Consequently
\[
       \boxed{C(T)=P(T),\qquad T C'(T)=T P'(T).}        \tag{2}
\]
This evaluates the rational tail after removing the
ordinary prefix. It requires no convergence convention
for an infinite series of powers of \(T\). The reflection
acts on actual cells, so the loss holds after summing
all phases of each complete orbit.

## What a sharp cutoff keeps

All labels are units at the primes through \(B\).
Every factor above one therefore exceeds \(B\).
On the interior \(N_i<ls\), both factors of any proper
pair are below \(s\). The trivial pair comes entirely
from the cell \((1,A,0)\). Thus, writing
\(\mathcal I=\{(n,v,c)\in\mathcal C:n,v>1,\ c<l\}\),
\[
\begin{aligned}
 P(w)&=\sum_{i<l}w^i+\sum_{\mathcal I}w^c,\\
 P(T)&=\sum_{\mathcal I}T^c,\\
 T P'(T)&=\frac1{1+T}+
               \sum_{\mathcal I,\ c\ {\rm odd}}T^c .
\end{aligned}                                                \tag{3}
\]
The first sum in the polynomial runs from \(i=0\).
Its value vanishes at \(T\), and differentiating
\((1+w)\sum_{i<l}w^i=1+w^l\) gives the linear correction.
For a proper low cell put \(b=l+2\). Then
\((n-b)(v-b)\ge0\) gives \(n+v<b+ls/b\).
As \(s>b^2\), its reflected quotient exceeds
\(s/b\), well past both blocks. The high partner is
excluded by the sharp cutoff.

## Frequency and price

Assume Dirichlet GRH with the [shared sampling law](prime_row_shared.md)
and the [full-guard rates](prime_shared_inverse.md).
For an accepted read averaged over slopes write \(Z\)
for the prime count and \(Y\) for the count on odd
indices. The uniform per-position lower bound gives
\(E Y\ge u(l-1)/(2l)\), with \(E Z\ge u>.26347452\),
\(E Z(Z-1)\le c_*<.06941885\). The probability of any
extra ordinary mark is below \(\epsilon=1.40181\cdot10^{-7}\).

* With one or two primes and no extra marks, each phase
  has a nonzero value since distinct positions give
  distinct powers. Thus the probability of a nonzero
  constant carry in both phases is at least
  \(u-c_*/2-\epsilon>.22876\).
* If additionally \(Y\ge1\), the linear coefficient is
  also nonzero at both phases. Since
  \([Y\ge1,\ Z\le2]\ge Y-Z(Z-1)/2\), this joint
  probability exceeds **.09702**.
* With probability at least \(1-c_*/6-\epsilon>.9884\),
  there are at most two primes and no extra marks.
  Then at least \(l-2\) positions retain a proper term
  in (3) after XOR of like exponents and before field
  evaluation, since their ordinary bit is zero.

The uncut sum has at least \(\varphi(s)/2\) individually
nonzero value terms, one for each unit \(n=1\bmod4\).
Indeed negation exchanges the two odd classes and
\(v\) is unique for a unit. Since \(s>X/2^{22}\) and
\(\varphi(s)/s\ge1/(1+\omega(s))>2^{-29}\), there are
over \(2^{H-52}\) such terms. Reflection sums them
together with their partners for free. The unresolved
operation is selecting or aggregating the proper low
cells in (3). Their count gives no acquisition time
bound for a collective algorithm. There is no measured
speedup or new proof path in this calculation.

## Hand replay

Take \(l=3,\ s=672,\ A=319\) and \(T\) of order three.
The interior is \(11\cdot29,991,1663\), with both latter
entries prime. The next block is
\(5\cdot467,31\cdot97,13\cdot283\). These three distinct
semiprimes give zero ordinary bits by direct parity.
This tests the zero block without requiring the full
inert-prime construction. Here \(P=w+w^2\),
\(P(T)=1,\ T P'(T)=T\). The only proper low cell
\((29,11,0)\) reflects to \((661,643,632)\). Enumerating
the 96 cells suffices to check (1)–(3). The physical
two-phase test requires an order coprime to three.
