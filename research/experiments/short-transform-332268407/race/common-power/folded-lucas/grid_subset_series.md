# A finite digit-rank test for the rounded grid count

Keep the [25 constructed factors](grid_subset_round.md) and m fixed.
Allow an additional odd multiplier c coprime to R. The count below
specializes to the original grid at c = 1. A uniform linear digit
calculation on c needs dimension at least \(2^{56}\) in binary and
\(2^{55}\) in base Q. The constructions use 458 binary suffix digits
and 16 base-Q suffix digits respectively. The high prefixes come from
Dirichlet's theorem and may be very long.

These bounds concern the variable-multiplier extension. They impose no
lower bound on a calculation specialized to c = 1. [Replay](grid_subset_series.py)

## Extending the actual Bernoulli window

Write \(B=2^{332099460}\), \(Q=134217773\), \(K=Q^3\),
\(S_c=BcR^4\), \(b_c=S_c\bmod K\). Using ordinary Bernoulli numbers,
put
\[
 Z_c=\sum_{e\mid c}\mu(c/e)
         (\mathcal B_{BeR^4}-\mathcal B_{BeR^4/2}),\qquad
 J_c=\lfloor(S_c-b_c)Z_c+1/2\rfloor .
\]
The Möbius sum keeps exactly the poles at \(p=1+Bcu\) prime with
\(u\mid R^4\). Indeed at e, von Staudt–Clausen retains \(1+Bdu\)
prime with \(d\mid e,\ u\mid R^4\), each with principal part
\(-1/p\). This factorization of the odd multiplier is unique since
\((c,R)=1\). Summing over multiples of d among the divisors of c
leaves only \(d=c\).

Set \(a=R^4/u\). The real correction at each hit is
\((a+b_c)/p\), since \(S_c=(p-1)a\). Their sum is at most
\(5^{25}(R^4+K)/B<1/2\), uniformly in c. The denominator of \(Z_c\)
is coprime to Q. Thus
\[
 J_c\equiv-\sum_{\rm hits}a\pmod K,\qquad
 H(c)=-J_c\bmod Q=\#\{u\mid R^4:1+Bcu\text{ prime}\}\bmod Q.
\]
Here \(R^4/u\equiv1\bmod Q\). For c = 1 this is the paired Bernoulli
formula and the original count. The multiplier sum has a single term
there. The construction gives no shortcut for evaluating \(J_c\).

## Prefix/suffix matrices

Let the radix be \(\rho=2\) or Q. Of the 56 unassigned wheel primes,
55 are odd. All 25 factors equal one modulo each of these primes and
modulo Q. Use these 56 odd primes, omitting Q when \(\rho=Q\).
Call this set T, put \(W=2\prod_{t\in T}t\), and take \(A=\rho^l\)
minimal with \(A\ge2W\) in binary or \(A\ge4W\) in base Q.

For each binary address i on T choose an odd suffix \(z_i\) with
\(A/2\le z_i<A\), \(z_i\equiv i_t\bmod t\) for all \(t\in T\), and
\(1+Bz_i\ne0\bmod\rho\). The CRT provides a representative in the
last W positions. In base Q move back one W if the last condition
fails. Since \(Q\nmid W\), at most one of these two positions fails.
All suffixes are below every constructed factor.

For each row i choose a high prefix \(x_i\) and put
\(c_i=Ax_i+z_i\). Impose
\[
 x_i=0\bmod 2R,\qquad
 c_i=1\bmod p\quad\text{at each of the 75 private wheel primes},\qquad
 c_i=2i_t-1-B^{-1}\bmod t\quad(t\in T).
\]
These are compatible CRT conditions on \(x_i\). The progression of
\(1+BR^4 c_i\) is a unit class. At factors of \(2R\) its residue is
one. At each private prime the original exponent four survives.
At \(t\in T\) the residue is \(B(2i_t-1)\), and at the radix prime
the suffix condition applies. Dirichlet's theorem therefore supplies
a positive prefix making this label prime.

Every entry \(c_{ij}=Ax_i+z_j\) is odd and coprime to R. On the
diagonal the private primes eliminate exponents zero, one and two,
so the true count is in \([1,2^{25}]\) and survives modulo Q. For
\(i\ne j\) choose a coordinate t where they differ. Then
\[
 c_{ij}\equiv2i_t-1-B^{-1}+j_t-i_t=-B^{-1}\pmod t.
\]
Every u is one modulo t, so t divides every label, all larger than t.
This gives a nonsingular diagonal matrix \(H(c_{ij})\) over
\(\mathbf F_Q\). A linear representation processing the digits of c
in either direction factors the matrix at the word boundary. Its
dimension is at least \(2^{|T|}\). The argument allows any output on
indices outside the specified domain. Off-diagonal inputs here fail
an elementary small-prime screen.

For example, a rational diagonal over \(\mathbf F_Q\) with denominator
constant one and numerator and denominator of individual degrees
at most \(d_i\) has digit dimension at most \(\prod_i(1+d_i)\).
Indeed a radix-Q section replaces the numerator P by the corresponding
section of \(P D^{Q-1}\), keeping the denominator D by Frobenius.
The individual degrees of this new numerator stay within the original
bounds. That product must therefore reach \(2^{55}\).

## Even after preserving the screen

Restrict further to \(c=1\bmod L\) where L is R times the product
of the union of all wheel primes and all primes through 16,381.
The top label at c = 1 passes this screen. The progression
\(1+BR^4(1+Lj)\) is consequently a unit class. The prime number
theorem in arithmetic progressions gives \(\gg X/\log X\) indices
\(c\le X\) in this class with a prime top label. All private conditions
still hold, so every such index gives \(H(c)\ne0\). The matching upper
bound follows by summing over the fixed finite list of u and bounding
each count by \(\pi(1+BuX)\).

This excludes a finite automaton in any fixed radix r even on that
class. Intersect a putative nonzero-output language with the regular
condition \(c=1\bmod L\). Its counts \(a_n\) on inputs \(c<r^n\)
would have a rational generating function by a finite transition
matrix, allowing leading zeroes. Instead \(a_n=\Theta(r^n/n)\).
At \(z\uparrow1/r\) its generating function diverges logarithmically,
which a rational function cannot do. By Christol's theorem no
algebraic series over \(\mathbf F_Q\) can agree with these coefficients
throughout the restricted class. This asymptotic argument gives no
finite prefix bound on the screened domain.

## Reduced checks

* 64 exact Bernoulli windows with \(R=1,\ B=256,\ Q=5\) gave 12 hits.
* With \(R=120121,\ B=2^{72},\ Q=13\), binary and base-13 matrices
  had the predicted ranks 32 and 16. All 1,280 entries matched direct
  prime checks. For 94 entries the replay also summed von Staudt
  principal parts over divisors before Möbius cancellation and checked
  the rounded residues modulo \(13^3\).
* Rebuilding the actual factors verified the shared modulus, both
  suffix lengths, the two bit choices at every shared prime, the
  diagonal private constraints and the top label's screen.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_subset_series.py
~~~
