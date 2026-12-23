# Integer powers for the cubic read

At depth \(s\ge1\) the terminal control has exact binary linear
complexity **\(3^{s-1}+1\)**. An integer exponent can replace the
fractional exponent through any given precision. For the
[first query](grid_run_locator.md), a single integer replacement
through the whole prefix needs **332,192,823 bits of exponent precision**.
Its first 332,192,807 control bits agree with the original ones.

## Truncating the terminal power

Write \(x_0=w\), \(x_{i-1}^3=x_i+x_i^2+x_i^3\) with zero constant
term, \(r_i=3^i\), \(U_i=x_i/w^{r_i}\) and \(f_i=1+x_i+x_i^2\).
The [cubic calculation](grid_read_cube.py) approximates \(w/v(w)\) by
\[
        U_s^{-1/r_s}=\prod_{i=1}^s f_i^{1/r_i}.
\]
Indeed \(U_{i-1}^3=U_i f_i\). All roots of units here have constant
one. With \(w=W(q)\), the [level-three identity](grid_read_modular.md)
gives \(x_i=W(q^{3^i})\). Thus the limit is \(w/q\), and the first
omitted factor changes the coefficient at \(3^{s+1}\).

For a unit \(G=1+w^d+\cdots\) and distinct exponents \(a,b\) with
odd denominators, the order of \(G^a-G^b\) is
\(d\,2^{v_2(a-b)}\). Removing the power of two from the exponent
leaves an odd numerator and odd denominator, which preserve the
first nonconstant term. Frobenius then scales its exponent.
Here \(\operatorname{ord}(f_i-1)=r_i\) and
\(\operatorname{ord}(U_s-1)=3\) by the product formula.

For \(N=2^mk-16\), \(m=332192807\), \(k=191897\), take
\(l=m+16\). Since \(3\cdot 2^{l-1}\le N<3\cdot2^l\), an integer
\(a\) matches the entire prefix through \(N\) exactly when
\(a\equiv-1/r_s\bmod 2^l\). Matching only the isolated bit can need
less precision. The depth for an exact prefix is
\(\lfloor\log_3 N\rfloor=209590336\).

Two versions allow shorter exponents.

* With \(B=2^m\), take \(a=-1/r_s\bmod B\) and \(c=(1+r_s a)/B\).
  Then \(U_s^{-1/r_s}=U_s^a(U_s^{-c/r_s})^B\). After \(m\) Cartier
  steps the last factor comes out as \(U_s^{-c/r_s}\). It only needs
  precision through \(k-1\).
* For each \(i\) use \(a_i=1/r_i\bmod 2^{l_i}\), with \(l_i\) least
  such that \(r_i2^{l_i}>N\). Then \(\prod f_i^{a_i}\) gives the whole
  prefix. Alternatively take all residues modulo \(B\) and put
  \(c_i=(r_i a_i-1)/B\). The exact correction is
  \((\prod f_i^{-c_i/r_i})^B\). Only \(i\le11\) can enter through
  \(N\), since \(3^{11}<k<3^{12}\).

## Why the control period persists

Put \(r=3^s\). In the [Cartier step](grid_read_cube.cpp), let \(b_0=1\)
and \(\delta_j=b_j\bmod2\), \(b_{j+1}=(b_j+r\delta_j)/2\). This is
the exponent identity
\(x_s^{-b_j/r}=x_s^{\delta_j}(x_s^{-b_{j+1}/r})^2\).
Consequently
\[
     2^n b_n=1+r\sum_{j<n}2^j\delta_j .
\]
The controls are exactly the low-first binary digits of \(-1/r\)
in \(\mathbf Z_2\). Replacing the terminal power by \(a\bmod2^n\)
therefore reproduces them whenever \(a\equiv-1/r\bmod 2^n\).

Let \(L=3^{s-1}\). The residues \(1\le b_j<r\) are the representatives
of \(2^{-j}\bmod r\). The order of 2 modulo \(3^s\) is \(2L\), by
\(v_3(4^a-1)=1+v_3(a)\). The bit period divides \(2L\), and a shorter
period \(d\) would give \(-1/r\) a denominator dividing \(2^d-1\),
so the period is exactly \(2L\). Since \(2^L=-1\bmod r\),
\(\delta_{j+L}=1+\delta_j\).

For the shift \(X\), the minimal polynomial of the control stream
therefore divides
\[
 (X+1)(X^L+1)=(X+1)^2\prod_{i=1}^{s-1}\Phi_{3^i}(X).
\]
All cyclotomic factors shown are irreducible over \(\mathbf F_2\) by
the order of 2. The even period requires the repeated factor, since
otherwise the stream would have period dividing \(L\). For \(s>1\)
the exact period also requires the last cyclotomic factor.

For the remaining factors let \(p=2L/3\) be the previous period. The
three representatives at \(j,j+p,j+2p\) are exactly the three lifts of
\(2^{-j}\bmod 3^{s-1}\). Summing their parities gives
\[
       (1+X^p+X^{2p})\delta_s=\delta_{s-1}+1 ,
\]
where subscripts now denote depth. Any annihilator of \(\delta_s\)
annihilates the right hand side. Adding a constant preserves all
factors coprime to \(X+1\), as seen by applying \(X+1\).
Induction from \(s=1\) proves equality in the polynomial bound.
Its degree \(L+1\) is the linear complexity. The positive reciprocal
digits for the distributed powers are complemented after the initial
bit, so their tails have the same complexity.

## What follows for a finite read

If a stream has complexity \(D\), its first \(2D\) bits already
exclude every shorter linear recurrence. Otherwise applying the
shorter recurrence polynomial gives a stream starting with at least
\(D\) zeros and still annihilated by the degree-\(D\) polynomial.
It must then vanish identically.

At depth 18 this proves exact finite complexity **129,140,164** at
the actual horizon \(m\). It also applies to the eighteenth local
control after distributing the powers. From depth 19 on,
\(2(3^{s-1}+1)>m\), so this argument alone gives no such finite
equality for the deeper terminal control. In particular the
infinite-period calculation supplies no exponential runtime lower
bound for the requested bit. Nonlinear generation, implicit operators
and cancellation at the output are separate questions.

The [replay](grid_read_period.py) checked periods, lift sums and
Berlekamp–Massey complexities for depths 1 through 9, obtaining
2, 4, 10, 28, 82, 244, 730, 2,188 and 6,562. Newton iteration of
the cubic relation agreed with direct fractional expansion for 13,200
coefficients per integer representation at depths 1 through 6.
Flipping the highest required exponent bit gave the predicted first
disagreement at 1,536 in each case. One thread took 0.43 seconds elapsed.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_read_period.py
~~~
