# Finite differences of the divisor test on one central interval

Shifting one central interval forces at least **\(2^{83048207}\)
nonzero binomial coefficients** in the pointwise parity test using
the smaller factor. On the original interval a truncated 2-adic Mahler series
requires an index at least
\[
                     2^{166096415}-2^{83048208}
\]
on one interval of odd trial factors, both for the full label list
and for the [55/64 prefix](proth_eta_triples.md). This bound uses a
known composite. After filtering, a separate bound of
\(2^{166096414}\) holds **if the interval contains any remaining pair**.
For a single [31-bit trial survivor](proth_eta_band31.md) with such a
pair the bound rises to \(2^{166096415}-2^{166096384}\).

The bounds concern approximation of the test at every point.
They allow a closed formula for a whole group of coefficients,
direct summation of the parity, or algorithms that detect an empty
interval from other information.

[Integer replay](proth_eta_mahler.py)

## The floor difference

Set \(m=332192807,\ W=2^m,\ T=2^{26},\ n_t=1+W(2+3t)\).
Use the central interval
\[
 A=2^{166096416},\quad L=A/2,\quad a_j=A+1+2j,\quad 0\le j<L.
\]
Thus \(3TW=6A^2\). For any subset \(U\) of the labels \(0\le t<T\)
the function
\[
 f_U(j)=\sum_{t\in U}
 \left(\left\lfloor\frac{n_t}{a_j}\right\rfloor-
       \left\lfloor\frac{n_t-1}{a_j}\right\rfloor\right)\pmod2
\]
tests whether \(a_j\) divides one of these inputs. At most one
label works, since \(a_j\) is odd and the distinct multipliers differ
by less than \(3T<a_j\). Write \(b=n_t/a_j\) at a hit.
The oriented variant keeps only hits with \(a_j<b\), so each factor
pair has a single smaller factor. Both factors are below \(W\)
because \(0<b<6A\).

For a binary function on \(0\le j<L\), expand in the binomial basis
\[
 f(j)=\sum_{k<L} c_k\binom jk,\qquad
 c_k=\Delta^k f(0)\pmod2,\qquad \Delta f(j)=f(j+1)-f(j).
\]
The coefficient of index \(k\) is the parity of the values at all
submasks of the binary word \(k\), by Lucas' theorem. Equivalently
\((1+X)^k\) modulo two is a product of \(1+X^{2^i}\) over its set bits.
A polynomial of degree below \(k\) has zero \(k\)th difference, even
with rational or 2-adic coefficients when its values on the interval
are 2-adically integral. Hence any odd difference of order \(k\)
forces degree at least \(k\) for a polynomial reproducing the parity.

For a power of two \(d\mid L\), the submasks of \(L-d\) are precisely
the multiples of \(d\) below \(L\). Thus if any progression
\(j=j_0+id\), \(0\le j_0<d,\ 0\le i<L/d\), has odd sum then
\(\Delta^{L-d}f(j_0)=1\). This argument only uses values within
the finite interval.

## A known nonzero coefficient

Put \(D=2^{83048209}\), so \(D^2=4A\). On the progression \(a_j=1\bmod D\)
write \(a_j=1+Dx,\ b=1+Dy\), since \(a_j b=1\bmod W\).
Both \(x,y\) are positive because \(n_t>2A\). The size bound
\(a_j+b<8A\) gives \(0<x+y<2D\). Reducing the product modulo
\(D^2\) gives \(x+y=0\bmod D\), hence \(x+y=D\).
Then
\[
 R=W/D^2=2^{166096389}\mid 1+xy,\qquad
 (x-D/2)^2=1+D^2/4-(1+xy)=1\bmod R.
\]
Here \(R\mid D^2/4\). Every square root of 1 modulo a power of two
at least 8 equals \(1\) or \(-1\) modulo half that power, by
factoring the difference of squares. Since \(R\ge2D\) and
\(|x-D/2|<D/2\), the only possibilities are \(x=D/2\pm1\).
The plus sign would give \(a_j>2A\). The surviving pair is
\[
       a_j=2A-D+1,\qquad b=2A+D+1,\qquad a_j b=1+4A^2 .
\]
This is the [quartic identity](proth_eta_quartic.md) at parameter 64.
The multiplier \(2^{27}\) gives label **44,739,242**, below the
prefix cutoff 57,671,680. It was already excluded by the trial sieve,
with \(n_t=10\bmod25\). In particular its 5-adic valuation is one.

For every subset containing this label there is exactly one hit
on this progression, for either ordering convention. Since \(A\)
is a multiple of \(D\), these are precisely the indices divisible
by \(D/2\). Consequently
\[
              c_{L-D/2}=1.
\]
This includes the full and prefix sums and the ten stored
[histogram bins](proth_eta_histogram.md) containing the witness.
The known exclusion removes this witness from the unresolved sum.

## How many coefficients can be nonzero?

Keep \(0\le j<L\) but start the trials at
\(a_j=2A-D+1+2j\). Now \(3A/2<a_j<3A\), so \(b<4A\).
The same proof of \(x+y=D\) and \(x=D/2\pm1\) applies since
\(a_j+b<8A\). Both roots now fit. At multiples of \(d=D/2\)
the only hits are at \(j=0,D\) and belong to the same witness.
Only \(j=0\) has \(a_j<b\).

For each \(0\le k<L/d\) every submask of \(kd\) is a multiple
of \(d\), including zero. Thus for the oriented test \(c_{kd}=1\)
for all \(L/d=2^{83048207}\) such indices. For the unfiltered
floor difference, \(D=2d\) is also a submask precisely when the
second lowest bit of \(k\) is set. This leaves \(2^{83048206}\)
nonzero coefficients among the same indices. These counts hold for
every subset containing the witness. They bound the cost of listing
the coefficients individually, while the displayed rule gives this
particular subsequence directly.

## Arbitrary retained labels

Return to \(a_j=A+1+2j\). For the oriented variant, two hits cannot occupy indices differing
by \(L/2\), even at different labels. Suppose such a pair exists,
writing \(a'=a+B\) with \(B=A/2\). Reducing the two products modulo
\(B\) gives \(b'=b+Be\) for an integer \(e\). Subtract the products
and divide by \(B\). With \(G=\gcd(B,W/B)\) we get
\[
              b+ae=0\bmod G,\qquad e=-b^2\bmod G .
\]
Since \(8\mid G\) and \(A<b,b'<6A\), the only possibilities are
\(e=-9,-1,7\). The last would force
\(a'b'>(3A/2)(9A/2)>6A^2\).

For \(e=-c^2\) with \(c=1,3\), the difference \(b-c^2a\) is a
multiple of \(G\). Since \(G^2\mid W\),
\[
             (b+c^2a)^2=(b-c^2a)^2+4c^2ab=4c^2\bmod G^2 .
\]
After dividing by four, the square-root rule applied with the odd
unit \(c\) gives \(b+c^2a=\pm 2c\bmod G^2/4\).
This contradicts \(2c<b+c^2a<24A\) and \(G^2/4\ge32A\).
Thus any hit lies in a progression of step \(L/2\) with exactly one
hit, forcing degree at least \(L/2\).

## A fixed label after trial division

Take one input \(n\) whose prime factors all exceed \(Y=2^{31}\).
In every progression of step \(d=L/Y\) there is at most one oriented
hit. Indeed, any two distinct trial factors in that progression
have difference \(2d\,i\) with \(0<|i|<Y\). Their gcd must be one
since both divide the odd input and it has no prime factor below
\(Y\). Their product would then divide \(n\). Each is below
\(\sqrt n\) and exceeds \(A>\sqrt{n/Y}\), leaving an integer
cofactor strictly between 1 and \(Y\). This is impossible.
Any nonempty support therefore forces degree at least \(L-L/Y\).

## Replay

For the small cases use \(m=4r-1,\ D=2^{r+s},\ A=D^2/4,\ T=2^{4s-2}\).
The replay evaluates the exact floor differences at 8,431,616
label and divisor combinations at \(m=19,23,27,31\). Modular inversion
reproduces all 19 ordered hits, including 15 with the smaller factor
in the interval. It checks the planted coefficient in both conventions,
the separation by half an interval and the fixed-label bound for
six nonempty supports after trial division through 8. It also checks
every coefficient at a multiple of \(D/2\) on the shifted intervals
in both conventions. At prize size
it checks the scale inequalities on exponents and reads the witness
bit from the 28-bit trial mask.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_mahler.py
~~~
