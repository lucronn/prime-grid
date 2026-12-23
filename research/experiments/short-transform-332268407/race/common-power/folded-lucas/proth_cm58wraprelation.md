# How sparse can a polynomial Montgomery modulus be?

For the [shared Proth squaring](proth_cm58wrapradix.md) keep
the carry rule \(X^2=-C\), where \(C=29\cdot2^M\) and
\(M=332192807\). Let \(s_i=3073+6i,\ 0\le i<2^{26}\), and
\(n_i=1+Cs_i^2\). Select \(r\) pairwise coprime labels, for
example a subset of the [sieved pool](proth_cm58wraptorus.md).
Allow an arbitrary choice of modular square root \(x_i^2=-C\bmod n_i\)
at each label. If \(\gcd(s_i x_i-1,n_i)\) gives a proper factor,
discard the composite and take \(r\) to count the remaining labels.

Suppose an integer polynomial \(F\) vanishes at all these
\(x_i\bmod n_i\), has degree at most \(r+10\), coefficients
of magnitude at most \(2^{80}C\) and is not a multiple of
\(X^2+C\). The last condition holds for a unit constant modulo
\(C\), or for any nonzero polynomial with all digits balanced
in \([-C/2,C/2)\).

| Number of labels | Minimum nonzero coefficients in \(F\) | Excluded recurrence orders for balanced \(F\) |
|---|---:|---:|
| 9,000,000 through 11,187,444 | 366,646 | 1 through 1,955 |
| 4,000,000 through 5,169,700 | 349,995 | 1 through 1,955 |

The recurrence column concerns homogeneous constant-coefficient
relations with signed 64-bit coefficients across the full sequence.
For balanced \(F\) with the first eleven coefficients small,
the stronger bound below reaches \(\lceil r/2\rceil+1\) nonzeros
in the larger group. These constraints concern the relation used to
reduce polynomials. They leave open other carry rules, implicit
products, sparse states and direct computation of a final decision.
[Checks](proth_cm58wraprelation.py)

## Rational roots and simple obstructions

Since \((s_i x_i)^2=1\bmod n_i\), the GCD above equals \(n_i\),
one, or a proper factor. In the first two cases
\(x_i=\epsilon_i/s_i\bmod n_i\) with \(\epsilon_i=1,-1\),
respectively. Put
\[
       P(X)=\prod_i(1-\epsilon_i s_i X).
\]
All its roots are real, nonzero and distinct, including when
signs vary. By Descartes' rule of signs any real nonzero multiple
of \(P\) has at least \(\lceil r/2\rceil+1\) nonzero terms.
With one common sign the minimum is \(r+1\).

The following argument also works with other carry rules that
admit distinct nonzero rational evaluation points \(a_i/b_i\)
of height at most \(S\), with unit denominators. For
\(d=\deg F\), if \(\|F\|_1 S^d<\min n_i\), then
\(b_i^d F(a_i/b_i)\) is an integer multiple of \(n_i\) smaller
in magnitude than \(n_i\). It vanishes over the integers.
Here \(S<2^{29}\), \(d+1<2^{24}\), \(n_i>2^{M+28}\), so every
coefficient of magnitude at most \(2^{7756645}\) suffices.
In particular \(X^d\pm1\) cannot serve as a short cyclic relation.
For \(1-uX^d\) with \(1\le d\le r+10\) and \(|u|\le C\),
the congruence even forces \(u=(\epsilon_i s_i)^d\) exactly
because \(s_i^d+C<n_i\). This can cover at most one label.

A relation with only even exponents gives the same integer
\(F(\sqrt{-C})\) at all labels. For \(d\le2r-2\) this nonzero
integer has magnitude at most \(2^{81}C^r<\prod n_i\), yet must
be divisible by that product. Thus an even relation under the
same height and nondivisibility conditions has degree at least
\(2r\), independently of sign choices.

## Returning to the quadratic ring

Use \(\beta^2=-C\) in the complex numbers. Evaluation
\(\mathbb Z[\beta]\to\mathbb Z/n_i\mathbb Z\) sending
\(\beta\mapsto x_i\) is surjective. Its kernel is generated
by \(1-\epsilon_i s_i\beta\), since this element belongs to
the kernel and its multiplication matrix has determinant \(n_i\).
The ideals are pairwise comaximal because their indices are
coprime. Thus for every relation under study
\[
                  J=F(\beta)/P(\beta)\in\mathbb Z[\beta] .
\]
If \(\deg F\le r+a\), the geometric series and
\(|P(\beta)|\ge C^{r/2}\prod s_i\) give
\[
                  |J|\le 2^{81}C^{(a+2)/2}/\prod s_i .
\]
In the larger group \(\prod s_i>2^{20(r-2^{18})}>2^{83}\sqrt C\)
because fewer than \(2^{18}\) multipliers are below \(2^{20}\).
In the smaller group use \(\prod s_i>2^{83}\).
Write \(J=Q(\beta)\) in balanced base \(-C\) separately on
each parity. A highest nonzero digit at \(h\) gives
\[
 |J|\ge C^{h/2}\big(1-C/(2(C-1))\big)>C^{h/2}/4
\]
by taking just the corresponding real or imaginary part.
Consequently \(\deg Q\le b\), where \(b=a\) in the larger
group and \(b=a+1\) in the smaller. Digits are unique by
successively taking the balanced residue on each parity.
Since \(J\ne0\), the magnitude bound with \(a=-2\) also gives
\(\deg F\ge r-1\) in both groups.

### Small initial coefficients

For the larger group take \(a=10\) and suppose \(F\) is
balanced with \(|F_j|\le2^{7750000}\) for \(0\le j\le10\).
Set \(Q_0=(F/P)\bmod X^{11}\) by formal division. Since
\(P(0)=1\), \(J-Q_0(\beta)\) is a multiple of \(\beta^{11}\)
in the quadratic ring. The coefficients of \(1/P\) through
degree ten have magnitudes at most \((r2^{29})^{10}<2^{530}\),
by expanding the geometric factors. Thus
\(\|Q_0\|_\infty<2^{7750534}\) and
\(|Q_0(\beta)|<C^{11/2}/4\). The same bound holds for \(J\).
A nonzero multiple of \(\beta^{11}\) has magnitude at least
\(C^{11/2}\), forcing \(J=Q_0(\beta)\).
Since \(\|P\|_1<2^{29r}\), every coefficient of \(P Q_0\)
has magnitude less than \(C/2\), so uniqueness gives
\(F=P Q_0\) as polynomials.

For balanced \(F\) of degree at most \(r\) with \(F(0)=1\)
in the larger group, already \(b=0\). The constant \(Q\)
is congruent to one modulo \(C\) and balanced, giving \(Q=1\).
Thus the only such relation for a given sign choice is \(P\).

## Large coefficients and carries

Here the low coefficients may also have full height. For any
nonzero real \(Y=P R\) with \(\deg R\le b\), let \(t\) count
nonzero coefficients of \(Y\) from positions zero through \(Z<r\).
Combined sign changes in \(Y(X)\) and \(Y(-X)\) total at least
\(r\). Adjacent nonzero positions with odd gap contribute one
combined change, and an even gap contributes at most two.
Each contribution is therefore at most the gap. Transitions
starting at a position through \(Z\) contribute at most \(2t\),
and the rest contribute at most \(\deg Y-Z-1\). This proves
\[
                     2t\ge Z+1-b.                           \tag{1}
\]
If these low positions all lie in \([0,h)\) with \(h\ge1\),
their transitions contribute at most \(h-1\) internally and
two across the gap. This gives the stronger
\[
                     Z\le h+b.                              \tag{2}
\]

Write \(P Q-F=(C+X^2)D\) over the integers using the quadratic
ring identity. Choose \(K\le W<r/2\), and write \(A,B\) for
bit bounds on the coefficients of \(P\) through \(K,W\),
respectively. For example if \(3r/K<2^{u-29}\) then \(A=uK\)
suffices by \(\binom rK\le(3r/K)^K\). Use \(m=b+1\le2048\).
For \(j\le K\), the carry formula
\[
           D_j=((P Q)_j-F_j-D_{j-2})/C
\]
gives \(|D_j|<2^{A+82}\) by induction, since \(Q\) is balanced.
Coefficients outside the respective ranges mean zero.

Take rows \((P_j,P_{j-1},\ldots,P_{j-b})\) at all positions
\(0\le j\le K\) where \(F_j=0\).

* With rank below \(m\), take a nonzero polynomial \(R\) of
  degree at most \(b\) from the nullspace. Through \(K\), the
  support of \(P R\) lies inside the support of \(F\). Use
  (1) with \(Z=K\).
* With full rank, let \(\delta\ne0\) be the determinant of
  \(m\) independent rows. The equations on these rows are
  \((P Q)_j=C D_j+D_{j-2}\). Cramer's rule gives
  \(\delta Q=C U+V\) with integral \(U,V\) of degree at most
  \(b\), using the two right-hand columns separately.
  Put
  \[
             E=mA+\operatorname{bitlength}(m!)+82 .
  \]
  Each coefficient of \(U,V\) has magnitude below \(2^E\),
  and \(|\delta|<2^{E-82}\) by the determinant expansion.
  Put \(T=V-X^2U\). Then
  \(\delta F(\beta)=(P T)(\beta)\ne0\) and \(\deg T\le b+2\).

In the full rank case the checked parameters satisfy
\[
         I=E+1+B+\operatorname{bitlength}(b+3)<M .
\]
The coefficients of \(P T\) through \(W\) have magnitude below
\(2^I<C/2\), so they already equal the corresponding balanced
digits of \(\delta F(\beta)\). When normalizing \(\delta F\),
each outgoing carry has magnitude below \(2^E\) by induction,
using \(|\delta F_j|<2^{E-2}C\). At a zero coefficient
the incoming carry is already smaller than \(C/2\), so the
outgoing carry vanishes. This means that a balanced digit can
be nonzero only at a support position of \(F\) or two positions
later. Through \(W\) the support of \(P T\) has size at most
twice the support size of \(F\). Apply (1) with \(Z=W\) and
degree allowance \(b+2\).

| Group | \(b\) | \(K\) | \(W\) | \(A/K,B/W\) | \(I\) | Deficient | Full |
|---|---:|---:|---:|---:|---:|---:|---:|
| Larger | 10 | 733,300 | 1,466,600 | 35, 34 | 332,185,013 | 366,646 | 366,648 |
| Smaller | 11 | 700,000 | 1,400,000 | 34, 33 | 331,800,116 | 349,995 | 349,997 |

## Short recurrences

For balanced \(F\) of degree \(d\le r+10\), suppose a nonzero
integer polynomial \(R\) of degree at most \(h\le1955\), with
signed 64-bit coefficients, satisfies \((RF)_j=0\) throughout
\(h\le j\le d\). This includes a recurrence of order \(h\)
with coefficients in reverse order. The product has coefficient
magnitudes below \(2^{80}C\), is nonzero at \(\beta\) by
balanced uniqueness for each factor, and has degree at most
\(r+10+1955\). Its support through \(K=W\) lies in
\([0,1955)\), since \(d\ge r-1\).

Apply the two branches to \(RF\) with the parameters below.
In the deficient branch (2) forces \(K\le1955+b\). In the full
branch the balanced multiplication expands the initial support
only through \([0,1957)\), so (2) forces \(W\le1957+b+2\).
Both contradict the chosen cutoffs.

| Group | \(b\) | \(K=W\) | \(A/K=B/W\) | \(I\) |
|---|---:|---:|---:|---:|
| Larger | 1,965 | 3,925 | 43 | 331,999,200 |
| Smaller | 1,966 | 3,926 | 41 | 316,799,874 |

Whenever \(F\) is an exact polynomial multiple of \(P\), even
real recurrence coefficients require \(h\ge\lceil r/2\rceil\).
Indeed \(RF\) has support confined to \([0,h)\) and
\([d+1,d+h]\). Combined variations inside those intervals
are at most \(2(h-1)\), with at most two across the gap.

## Checks

At \(M=511\) the replay selected 30 pairwise coprime labels
with all \(s_i\) divisible by 29, using both common and mixed
signs. It formed \(F\) by balancing \(P Q\), then recovered
the two coefficients of \(Q\) by independent quadratic division.
For \(Q=C/29\) the normalized relation can reach degree \(r+2\).
The first and second nonconstant coefficients vanish and give
independent rows with \(b=1\). For \(Q=1-P_1X\) the first
coefficient after the constant vanishes and the rows have
deficient rank. All four cases used the directly recovered
quotient degree bound \(b=1\). They checked divisibility at
every label, each carry, and the two support conclusions.

At radices 4, 8 and 16, take five odd positive multipliers with
pairwise coprime labels, all 32 sign choices and every nonzero
balanced coefficient pair for \(Q\). The replay exercised
10,656 cases, with 290 full rank and 10,366 deficient. These
small experiments check the identities. The quantitative height
inequalities use the separate large-parameter calculations.

The successful replay used 0.219 internal CPU seconds,
0.28 seconds elapsed and 16,859,136 peak resident bytes on
one low-priority thread. Development runs were additional.
GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B proth_cm58wraprelation.py
~~~
