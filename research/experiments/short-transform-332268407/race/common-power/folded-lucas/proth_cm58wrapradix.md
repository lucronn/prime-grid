# Shared Proth squarings using polynomial Montgomery reduction

A single sequence of polynomial squares gives a rigorous Proth
test for all selected labels. At the [incoming prize size](proth_cm58wraptorus.md)
the streaming implementation replaces the roughly 465 TB
integer modulus by individual arithmetic operands below 84 MB.
One dense state still requires **464.55 TB**. Even allowing
shorter polynomials at every step, writing enough fixed-width
coefficient slots takes over 98 years at 320 GB/s in the model
below. On reduced inputs this implementation was slower than
direct testing. [Replay](proth_cm58wrapradix.py)

There is also a shortcut to whole polynomial residues without
digit normalization. For the first 5,169,700 survivors the formal
last state is exactly \(4X^{1505070}\) over the field of seven
elements. A prime and a composite of 129 bits have the same six
small-field observations for their entire formal trajectories.
The integer decision for the large group remains open.

## Avoiding the product modulus

Take any \(r\) labels with \(s_i=3073+6i\),
\(k_i=29s_i^2<2^M\), \(n_i=1+k_i2^M\), \(M\ge3\) odd. Set
\[
 C=29\cdot2^M,\qquad F(X)=\prod_i(1-s_i X).
\]
At each label \(X_i=s_i^{-1}\bmod n_i\) satisfies both
\(F(X_i)=0\) and \(X_i^2=-C\). In particular moving a carry
of \(C\) to the column two places higher negates its sign.
These relations hold with shared factors too.

Take the least positive \(t\) with \(\|F\|_1\le C^t\), and
\(L\) the least even integer at least \(r+2t+8\). Assume \(L\le C\).
Represent a state by a polynomial \(A\) of degree below \(L-4\)
with integer digits in \([-C/2,C/2)\). Starting at \(A_0=3\),
find \(Q\) of degree below \(L\) and \(A'\) satisfying
\[
      A^2+FQ-X^L A'=(C+X^2)D.                               \tag{1}
\]
The polynomial \(D\) here records the carries. At each degree
\(j\) take
\[
 v_j=[X^j]A^2+\sum_{a\ge1} F_a Q_{j-a}-D_{j-2},
\]
using zeros at negative or unavailable degrees. Below \(L\) choose
\(Q_j\) as the balanced residue of \(-v_j\bmod C\) and set
\(D_j=(v_j+Q_j)/C\). At and above \(L\), choose \(A'_{j-L}\)
as the balanced residue of \(v_j\) and \(D_j=(v_j-A'_{j-L})/C\).
This is ordinary integer arithmetic with two running carries.

For the width check look at \(j=2L-6,2L-5\). Contributions to
\(|D_j|\) from column \(j-2a\) are discounted by \(C^{-a-1}\).
The square ends by \(2L-10\) with each coefficient bounded by
\(LC^2/4\). The correction \(FQ\) ends by \(L+r-1\), and each
coefficient is bounded by \(C^{t+1}/2\). Including the output
digit gives
\[
 |D_j|\le\frac{L}{4(C-1)}+\frac{1}{2C(C-1)}
                 +\frac{C}{2(C-1)}<1 .
\]
Thus both carries vanish and all subsequent digits are zero.
In the tested full pool \(\|F\|_1=\prod(1+s_i)<2^{29r}<2^M\),
so \(t=1,\ L=11187454<2^{24}\). The column products, sums and
carries fit in \(2(M+5)+26=664385650\) magnitude bits. This
bound is for explicit column arithmetic. The faster prototype
uses FLINT convolutions which can pack several columns internally.

For the convolution implementation, reduce first modulo
\((C+X^2,X^L)\). The balanced digits are unique there by
repeated reduction in base \(-C\) on the two parities.
Compute \(V=-1/F\) in this ring by the low-column procedure
with input 1. The constant term of \(F\) is one. Each step
uses \(Q=VA^2\) with the same reduction, and normalizes
\(A^2+FQ\) before dropping its \(L\) zero digits.

For either implementation,
\[
 b_{i,j}=s_i^L A_j(X_i)\bmod n_i,\qquad
 b_{i,j+1}=b_{i,j}^2,\qquad b_{i,0}=3s_i^L .
\]
The equivalence follows directly from (1). At a prime input
three is a nonresidue by \(n_i=17\bmod24\), and \(s_i^L\) is
a square. Consequently
\[
       b_{i,M-1}^{k_i}=-1\bmod n_i
                \quad\Longleftrightarrow\quad n_i\text{ is prime}
\]
by Euler's criterion and Proth's theorem. The readout uses
Horner evaluation at each \(s_i\) with powers in reverse order,
then raises to the individual multiplier. It also costs work.
The [earlier pooled test](proth_cm58wrappooled.md) instead placed
the different exponents before the common squarings.

## A limit on shortening the states

Freeze the incoming 11,187,444 pairwise coprime labels, before
removing the two witnesses below. Set \(H=\prod n_i\),
\(B=r(M+28)<\log_2 H\) and \(d=r/3-2=3729146\).
Allow any balanced polynomial \(P_j\) agreeing with \(A_j\)
at all \(X_i\bmod n_i\), even one computed by a different method.
In every 52 consecutive states some \(P_j\) has degree above \(d\).

To prove this let \(w^2=-58\), \(u=(M-1)/2\), \(\beta=-2^u w\).
The substitution \(w\mapsto58\cdot2^u s_i\bmod n_i\) sends
\(\beta\) to \(X_i\). Write \(P_j=P_j(\beta)\) in the argument
below. Each is a local unit. For degree at most \(d\) the geometric
series gives
\[
 |P_j|^2<C^{d+2}<2^b,\quad b=(d+2)(M+5),\quad 3b+2<B .
\]
For three successive short states the integer norm of
\(P_{j+2}P_j^2-P_{j+1}^3\) is divisible by every \(n_i\),
since the adjacent ratios square locally. Its magnitude is less
than \(2^{3b+2}<H\). Thus the ratios \(z_j=P_{j+1}/P_j\)
square **exactly** in \(\mathbb Q(w)\).

At \(i=46982847,\ p=950771851\mid n_i\), raising 2, 29, 3 to
\((p-1)/5\) gives 1, 1, 488112493 respectively. Since
\(s_i^2=-1/C\bmod p\), \(s_i\) is a fifth power there.
Every ratio projects to \((3s_i^L)^{2^j}\), a nonfifth power,
so no ratio can be \(1\) or \(-1\).

For a ratio \(z=P/Q\) use the primitive quadratic
\(aT^2+b_1 T+c\) obtained from
\((QT-P)(\bar Q T-\bar P)\). Put \(h=\max(a,c)\).
It is at most \(\max(|P|^2,|Q|^2)\). For a rational ratio other
than zero and \(\pm1\), \(h\ge4\) from the squared reduced
linear factor. For a nonreal ratio its discriminant is
\(-58v^2\) for a nonzero rational \(v\), necessarily integral
by squarefreeness of 58, so again \(h\ge4\).
The primitive polynomial for the square has coefficients
\((a^2,2ac-b_1^2,c^2)\). A prime dividing all three would
divide \(a,b_1,c\). Therefore \(h\) squares exactly on each
transition. From 52 short states we would obtain 51 ratios
and 50 squarings, giving \(\log_2 h\ge 2^{51}>b\), a contradiction.

Charging one write per forced state at \(d+2\) slots of
\(M+4\) bits, even granting free arithmetic and all other
states for free, gives
\[
 \frac{\lfloor M/52\rfloor(d+2)(M+4)}
 {8\cdot320\cdot10^9\cdot31536000}>98.02\ {\rm years}.
\]
This bound concerns contiguous fixed-width coefficient storage
including intermediate zeros. Sparse or implicit representations
and direct jumps to the output are outside its scope.

## Jumping ahead without normalizing

Omit the \(C+X^2\) relation for now. For \(j\ge1\) write
\(D=L(2^j-1)\) and \(h_m=[X^m]1/F\). Then the integer polynomial
\[
 U_j=3^{2^j}\frac{1-F(X)\sum_{m<D}h_m X^m}{X^D}
\]
has degree below \(r\). It equals \(3^{2^j}X^{-D}\bmod F\)
and satisfies the same local readout as the normalized state.
The numerator vanishes through degree \(D-1\) by construction.
Its coefficients after division satisfy
\[
 [X^z]U_j=3^{2^j}\sum_{a=0}^z F_a h_{D+z-a}.
\]

Work over a field of prime order \(p>3\), with \(c_a\) multipliers
congruent to \(a\bmod p\). Choose \(p^e\ge\max_{a\ne0}c_a\)
and \(T=(p-1)p^e\). Then \(F\mid1-X^T\) in this field, since
\(1-X^T=\prod_{a\ne0}(1-aX)^{p^e}\). If \(F\) has positive
degree after reduction, the \(h_m\) repeat with period \(T\).
For \(F=1\) all \(h_m\) at positive indices are zero.
Reduce \(D\) to the range 1 through \(T\).

To compute a coefficient after this reduction choose \(P\) a
power of \(p\) above the highest requested index of \(1/F\)
and above every nonzero-residue multiplicity. Replace \(1/F\)
by \(\prod_{a\ne0,c_a>0}(1-aX)^{P-c_a}\) through that index.
By Frobenius a factor at base-\(p\) digit \(k\) is an ordinary
small polynomial in \(X^{p^k}\). The replay sums products of
coefficients of the two digit polynomials, retaining a carry
for the required sum of exponents and a borrow for \(a\le z\).
The number of digit positions grows logarithmically in the
multiplicities and requested index for a fixed field. This skips
the chain only for the projected unnormalized coefficients.

### The first 5,169,700 live indices

Here \(L=5169710\), last index 31,013,225 and largest \(s_i\)
186,082,423. The group exceeds the prior 5,169,697 selections
for 50% under the mean-1.5 model by three. The seven counts
starting with residue zero are
737756, 737886, 738470, 739217, 738927, 738734, 738710.

At the first square \(Q=-9\sum_{m<L}h_m X^m\) needs no
normalization. Indeed
\(h_m\le\binom{r+m-1}m 2^{29m}\), so
\(9\|F\|_1\sum_{m<L}h_m<2^{60L+6}<2^M\) by a geometric sum.
All low cancellation digits and high output digits fit.
Thus \(U_1=A_1\) exactly. At step two the constant coefficient
\(81h_{3L}\ge81\max(s_i)^{3L}>C\). This already exceeds the
digit range. Both polynomial representations still evaluate
correctly in the candidate rings.

For \(p=7,\ T=6\cdot7^7=4941258\), the degree of \(F\bmod7\)
is 4,431,944. The independent computation expanded the periodic
numerator \((1-X^T)/F\) and matched the queries.

| Step | Reduced D | First nonzero degree | Value modulo 7 |
|---:|---:|---:|---:|
| 1 | 228,452 | 74,074 | 1 |
| 2 | 685,356 | 4,255,902 | 4 |
| 332,192,806 | 3,436,188 | 1,505,070 | 4 |

For the last two rows \(T-D\) is smaller than the reduced
degree. The whole polynomial is \(4X^{T-D}\) since
\(X^T=1\bmod F\) and the formula for \(U_j\) has degree
strictly below the reduced degree. For the first row the
periodic numerator factors as
\((1-X^{100842})^5 V(X)\), where \(\deg V=5104,\ V(0)=1\).
Indeed \(7^7-c_a=5\cdot7^5+e_a\) with \(0\le e_a<7^5\) for
each nonzero residue and \(\sum e_a=5104\). The next nonzero
inverse coefficient after 228,452 occurs at 302,526 and equals
\(-\binom53\bmod7\). The scalar 9 gives the first entry.

### Identical projections with opposite decisions

Take \(M=67\) and the singletons at indices 50,000,760 and
54,850,605. The first label is prime, the second factors as
\[
 146830489892078467\cdot3156929730588544394027.
\]
All three primes passed FLINT and both 129-bit labels pass
trial division through 947,918,838. Both multipliers \(s,t\)
agree modulo every \(p=5,7,11,13,17,19\), with nonzero residue,
and \(s^2=t^2\bmod(p-1)\) for each field. The unnormalized
polynomial for a singleton is the constant \(3^{2^j}s^D\).
Every projection agrees at every step, including the projected
power after raising the reverse evaluation to the multiplier
\(29s^2\). The true candidate-modulus tests give opposite answers.
This rules out a decision using just these projections across
inputs. The index and its candidate modulus carry more information.

## Checks and new exclusions

The streamed and convolution algorithms agreed at every step
on three controls, with all local residues simultaneously checked
against ordinary modular squaring. The comparison of average
digit magnitude lengths excludes signs and framing.

| M | Labels | Squarings | Mean total digit bits | Product bits | Prime indices |
|---:|---:|---:|---:|---:|---|
| 67 | 4 | 66 | 368.2 | 381 | None |
| 127 | 12 | 126 | 1829.4 | 1861 | 8, 11 |
| 395 | 6 | 394 | 2534.4 | 2552 | 54, 69 |

The last group included repeated and shared factors at 37.
An independent implementation used quadratic-pair division
modulo \((-C)^{L/2}\) to recover each correction and output.
It tested 590 squares and 100 stress products with tighter
guards, including eight overlapping pairs and 119 primality
decisions. All passed. Literal integer polynomial division
also matched 420 unnormalized coefficient queries.

On the [20-label control](proth_cm58wrappooled.md) the convolution
method returned the twelve indices in 95.619 CPU ms versus
0.614 ms for direct Proth. For 64 consecutive labels at \(M=511\)
it returned 11 and 16 in 489.745 ms versus 2.730 ms. These
are medians of three runs including setup and final extraction.
The two methods and FLINT agreed in both cases.

Two trial divisors obtained while constructing the degree witness
also allow exact forward projections of the **normalized**
state, because both defining relations hold modulo the divisor.

| Index | Divisor | Final reverse evaluation | Raised to \(k_i\) |
|---:|---:|---:|---:|
| 46,982,847 | 950,771,851 | 846,317,166 | 758,696,366 |
| 50,631,519 | 947,989,561 | 16,812,999 | 351,863,521 |

Divisibility was checked directly and independently. The replay's
mask function applies these two exclusions to the previous archive.
It gives **11,187,442 unresolved** and **55,921,422 composite**.
The SHA-256 of the byte-per-index mask follows.

~~~text
9ea743b5f8fe82b0dc12be9dea4f289962f293fdef8dc1f65e45db2e5b3ae9ac
~~~

The last full replay used 2.38 internal CPU seconds and 223.6 MB
peak resident memory. Development and independent checks were
additional. Each program used one low-priority thread and no GPU
or Colab. The script implements small chains and the specified
full-size projections. The full-size chain exceeds the budget.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapradix.py
~~~
