# Nineteen binomial factors from the carries at the prime divisors

For every label of the [quadratic list](proth_cm58wrapfirst.md) put
\(N=n-1=29s^2 2^M,\ M=332192807,\ s=3073+6i,\ 0\le i<2^{26}\),
and \(B=332192870\), so \(n<2^B\). For increasing shifts
\(a_0,\ldots,a_m\), define
\[
 U_j=N/2^{a_j},\qquad
 C=\prod_{j=1}^m\binom{U_{j-1}}{U_j}
   =\frac{U_0!}{U_m!\prod_{j=1}^m(U_{j-1}-U_j)!}.
\]
The factors telescope to one ordinary multinomial.
The following **19 factors** give
\[
               n\text{ prime}\quad\Longleftrightarrow\quad \gcd(C,n)=1.
\]

~~~text
1  2  4  8  16  32  72  193  558  1654  4944  14815  44430
133277  399819  1199447  3598332  10794989  32384962  97154882
~~~

A second schedule of 27 factors gives the stronger conclusion
\(n\mid C\) at every composite. Both apply before trial division.
The first binomial in both schedules is \(\binom{N/2}{N/4}\).
This exceeds the index scale of the [ordinary first-factor
calculation](proth_cm58wraprectify.md). Counting fewer binomials
does not establish a time saving. Direct evaluation remains
exponential in the input bit length. [Replay](proth_cm58wrapdet.py)

## A carry inequality

The multinomial parts are positive integers adding to \(U_0<n\).
A prime \(n\) therefore has no carry in base \(n\), and all
factorials are units modulo \(n\).

For any prime \(p\) and \(P=p^j,\ j\ge1\), put \(Q=\lfloor N/P\rfloor\)
and \(x=N/P-Q\). Consider a step \(a\) to \(a+b\), with
\(D=2^a,\ E=2^b\), assuming \(D\mid Q\). The normalized residues
of the upper and lower indices modulo \(P\) are respectively
\[
 \frac{x}{D},\qquad \frac{(Q\bmod DE)+x}{DE}.
\]
By Legendre's factorial formula this position contributes one
to the \(p\)-valuation of the binomial precisely when the
second residue exceeds the first. Thus absence of a carry implies
\[
             u=Q\bmod DE\ \le (E-1)x < E .                    \tag{1}
\]
When \(E=D\), the only possible \(u\) is zero. One step doubles
the number of forced zero bits in the quotient.

## Growing faster by using all prime divisors together

Assume \(\gcd(C,n)=1\), and write \(n=\prod p^{e_p}\). At \(P=p\)
we have \(Q_p=n/p-1\), always even. This starts the induction
at \(a=1\). If \(D\mid Q_p\) for all \(p\mid n\), then
\(p\equiv1\bmod D\) since \(n\equiv1\bmod D\). Consequently
\(\Omega=\sum e_p\le\lfloor B/a\rfloor=H\).
Choose
\[
           b=\max(a,\,2a-\lceil\log_2 H\rceil).
\]
For \(b=a\) use (1) directly. Otherwise \(E>D\),
\(D^2\mid DE\), and \(HE\le D^2\). Since \(D^2\mid N\),
\[
 \prod_{p\mid n}(1+u_p)^{e_p}
   \equiv\prod_{p\mid n}(n/p)^{e_p}
   =n^{\Omega-1}\equiv1\bmod D^2 .
\]
Here \(u_p=Q_p\bmod DE\). All \(u_p\) are multiples of \(D\).
Expanding the product shows \(\sum e_p u_p=0\bmod D^2\),
while (1) puts that nonnegative sum strictly below \(D^2\).
Thus all the \(u_p\) vanish, extending the simultaneous
divisibility to \(DE\). The displayed schedule is obtained
by repeating this rule until \(7a\ge2B+4\).

## Excluding a composite at the last step

Set \(a=97154882,\ D=2^a\). We have \(3a=291464646<M\)
and \(7a=680084174>2B+4\). Thus \(D^3\mid N\) and
\(n<D^{7/2}/4\). Every prime factor now has form \(1+xD\),
\(x\ge1\), so at most three occur with multiplicity.

With three factors, the sum of their three positive multipliers
is zero modulo \(D\), by reducing the product modulo \(D^2\).
One is at least \(D/3\), forcing \(n>D^4/3\), too large.
With two factors, write \(n=(1+xD)(1+yD)\), \(x\le y\).
Again \(x+y\ge D\), so \(y\ge D/2\).
We have \(xy<D^{3/2}/4\), giving \(x<\sqrt D/2\)
and \(y<D^2\). Invert \(1+xD\) modulo \(D^3\) to obtain
\[
                     y\equiv Dx^2-x\bmod D^2 .
\]
Both sides lie in \([0,D^2)\). Equality would give
\(n=1+(Dx)^3\), impossible since \(\nu_2(N)=M\equiv2\bmod3\).
This proves the 19-factor test using only the carry at \(p\)
for each prime factor. Positions \(p^2,p^3,\ldots\) can detect
additional factors earlier.

## Full divisibility at a composite with 27 factors

Use \(a_j=2^j,\ 0\le j\le27\). Every step doubles the number
of constrained bits. Now \(L=2^{27}=134217728,\ D=2^L\)
and \(2L=268435456<M,\ 3L=402653184>B\).

No proper divisor \(d>1\) can be one modulo \(D\). Otherwise
its cofactor also has that residue and we can write
\(n=(1+xD)(1+yD)\) with positive \(x,y\). As \(D^2\mid N\),
\(x+y\ge D\) and \(xy\ge x+y-1\ge D-1\), giving \(n\ge1+D^3\).

No member of the family is a perfect power. A square is excluded
by \(n=2\bmod3\). For an odd exponent greater than one,
the odd geometric quotient would force the base to be one
modulo \(2^M\), too large. Hence at a composite every
\(p^j,\ 1\le j\le e_p\), is proper. At each such position,
\(Q=n/p^j-1\) is even and cannot be zero modulo \(D\).
So (1) requires at least one carry along the schedule for
each of those \(j\). Legendre's formula gives \(v_p(C)\ge e_p\)
simultaneously for every \(p\mid n\). Thus \(n\mid C\).

## A smaller last denominator for detection at any one small prime

There is another 27-factor schedule
\(0,1,2,4,\ldots,2^{26}\). It starts at \(N\) and ends with
\(D=2^{2^{26}}\), where \(D^3\mid N\) and \(n<D^5\).
This time **every** \(p\mid n\) below \(\sqrt n\) divides \(C\).
The larger first index makes this a separate arithmetic bound.

In general assume \(D\ge32\) is a power of two, \(D^3\mid N\),
\(n\le D^5\) and the doubling schedule ends at \(D\).
A prime divisor \(p<\sqrt n\) with no carry would satisfy
\(D\mid\lfloor N/p^j\rfloor\) for every \(j\), since the schedule
starts with zero shift. Taking successive quotient differences
shows every base-\(p\) digit of \(N\) is a multiple of \(D\).
The low digit is \(p-1\). Write
\[
        p=1+aD,\qquad N=D\sum_{i=0}^h b_i p^i,
        \qquad b_0=a,\quad 0\le b_i\le a,\quad b_h>0 .
\]
Here \(2\le h\le4\) by size. The sum of the \(b_i\) is a positive
multiple of \(D\), so \(a\ge D/(h+1)\). If \(h\ge3\), this gives
\(N\ge Dp^3>D^7/125>D^5\).

It remains to take \(h=2\), \(b=b_2\), and
\(t=(a+b_1+b)/D\). Since \(a\ge D/3\), \(N\ge Dbp^2\)
forces \(b<9\). If \(t\ge2\), then \(a\ge D-b/2\).
For \(b=1\) integrality gives \(a\ge D\). For \(b\ge2\)
we obtain \(N>2D^3(D-4)^2>D^5\). Either is too large.
At \(t=1\), expanding \(N/D\) modulo \(D^2\) gives
\(1+a(b-a)=0\bmod D\). Thus \(a\) is odd and \(b=0\bmod8\).
Now \(b=8\), \(a\ge(D-8)/2\), and
\(N>2D^3(D-8)^2>D^5\), also impossible.

For the general Proth case, replacing \(D^5\) by \(D^6\)
would fail. At \(D=256\),
\(n=210359226990593=251393\cdot836774401=1+12538387\cdot2^{24}\)
has \(D^5<n<D^6\). Both primes pass every carry check through
shift 8, and both fail at 16. On the reduced quadratic family,
\(1+58(55\cdot2^8)^2=26017\cdot441953\) likewise passes
through shift 4 and fails at 8.

## Verification and cost

* Direct factorial products reproduced 511 multinomials and
  3,048 individual binomial valuations. All 122 primes gave units.
* At the smaller \(D^5\) threshold, 2,348 reduced inputs checked
  4,604 small-prime divisibilities. At the \(D^3\) threshold,
  342 inputs checked 946 full prime powers, including 30 labels
  with repeated factors.
* For \(B=71\) the faster schedule is \(1,2,4,8,21\).
  Testing the first carry position for each factor verified
  five primes and 104 composites. Only \(2^{64}+1\) needed
  the last step.
* At actual label 10,988,687 use the [known prime divisor](proth_cm58wrapcolumn.md)
  \(p=420778751\). The 19-factor schedule had a carry at \(p\)
  in factors 1, 2, 3, 6, 8, 11, 13, 15, 17 and 19.
  Modular powers through \(p^{128}\) certified at least 1,729
  carries in the schedule starting at shift zero and 1,735
  in the one starting at shift one. These checks used a supplied
  divisor. Computing the multinomial or detecting the carries
  without the divisor is the open evaluation problem.

The final single-thread nice-19 replay used 0.68 CPU seconds,
0.93 elapsed and 28,147,712 peak resident bytes. Pilots were
additional. No GPU or Colab use.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58wrapdet.py
~~~
