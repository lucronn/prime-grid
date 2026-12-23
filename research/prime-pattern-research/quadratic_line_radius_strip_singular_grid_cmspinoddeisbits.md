# The first four coefficients of the reflected product

## Protocol · 2026-12-19

For the [Eisenstein query](quadratic_line_radius_strip_singular_grid_cmspinoddeisenstein.md)
pair opposite even coordinates in each factor. Expand at \(X^8=1\)
through cubic degree over the binary field. Predict that for
\(16\mid y\) the four possible bins at \(x\bmod16\) are all
equal to a unary square test, hence zero for \(32\mid y\).
Test a further bit as a control. Compare both the full Laurent
product and the shifted coordinates as integer counts before
checking any parity identities. Drop the axial corrections,
the reflection and one side of each pair separately. Reject
each formula on one discrepancy.

Use all positive even centers through 128, then 130 through
512, including multiples of three for the series calculation.
The signed ideal interpretation requires \(3\nmid y\). Use
small integer and binary polynomial arithmetic on one
low-priority core, with a .4 M4 CPU second allowance.

## Four equal bins

Write
\[
  F(q,X)=\sum_{\substack{a>0\ {\rm odd}\\b\ {\rm even}}}
               q^{a^2+b^2}X^{b^2+2ab-a^2},
  \qquad P(q,X)=F(q,X)F(q^3,X^{-3}).
\]
For every \(y>0\) divisible by 16,
\[
 \boxed{\displaystyle
 [q^{2y}]P(q,X)
   =X^2(1+X^8+X^{16}+X^{24})
           [y/16=s^2\ \text{or}\ 3s^2,\ s>0\text{ odd}]
                 \pmod{2,\ X^{32}-1}.}                        \tag{1}
\]
Thus all four signed positions \(x=1,5,9,13\bmod16\) give
the same answer at index \(2x\bmod32\). For \(3\nmid y\)
only the first square alternative can occur.

In shifted coordinates put
\[
 G(q,Z)=\sum_{m\ge0,\ k\in\mathbb Z}
 q^{m(m+1)+k^2} Z^{(k(k+2m+1)-m(m+1))/2}.
\]
Then \(F(q,X)=qX^{-1}G(q^4,X^8)\). Equivalently (1) says
that \([q^{y/2-1}]G(q,Z)G(q^3,Z^{-3})\) is \(1+Z+Z^2+Z^3\)
times the same indicator modulo \(2,Z^4-1\). The shifted
address is \(v=(x-1)/4\). At the scheduled 55M starts the
center is divisible by \(2^{55745323}\), so the four bins
all vanish. The physical query needs many more bits.

## Pairing before multiplication

Set \(t=1+X^8\) and \(U=XF(q,X)\). Define unary series
\[
 A_j=\sum_{a>0\ {\rm odd}}\binom{-(a^2-1)/8}{j}q^{a^2},
 \quad B_j=A_j(q^3),\quad A=A_0,\quad B=B_0,\quad Z_0=A+B.
\]
All power series calculations are over \(\mathbb F_2\). The
first four coefficients of \(U\) are
\[
 \begin{aligned}
 U_0 &= A,\\
 U_1 &= A_1+A^5,\\
 U_2 &= A_2+A_1 A^4+A^{17},\\
 U_3 &= A_3+(A_2+A_1)A^4+A A_1^4+(A_1+A)A^{16}.
 \end{aligned}                                                \tag{2}
\]
For \(b=0\) the contribution is just the four \(A_j\). For
\(b=\pm2k,\ k>0\), write \(u=(a^2-1)/8,\ l=(k^2-ak)/2\).
The paired weight is
\[
          (1+t)^{l-u}\big(1+(1+t)^{ak}\big).
\]
After removing \((1+t)^{-u}\) the coefficients through
degree three depend only on the exponents modulo four.
For odd \(k\) use \(l=(1-ak)/2\bmod4\). The weight before
restoring \((1+t)^{-u}\) is
\[
       t+\binom l2 t^3=t+\big(u+(k^2-1)/8\big)t^3\bmod t^4 ,
\]
since \(\binom l2=((ak)^2-1)/8\bmod2\).
For \(k=2\bmod4\), \(l\) is odd and the weight is
\(t^2+t^3\). For \(4\mid k\) it is zero. Summing with
\(q^{a^2+4k^2}\) gives (2), using
\(\sum_{k>0\ {\rm odd}}q^{4k^2}=A^4\). The reflected
factor replaces \(1+t\) by \((1+t)^{-3}=1+t\bmod t^4\).
Consequently \(X^{-2}P\) through degree three is the ordinary
product of (2) with the same list at \(q^3\).

## Reduction at the frozen first index

The binary unary identity needed here is
\[
                       AB=A^4+B^4=Z_0^4 .                     \tag{3}
\]
Indeed \(m=(a^2+3c^2)/4\) is odd for odd \(a,c\). In the
Euclidean Eisenstein ring an ideal of odd norm \(m\) has
six generators, reducing to each nonzero residue modulo two
twice. Four have form \((a+c\sqrt{-3})/2\) with odd \(a,c\).
Independent signs divide the total number of these elements
by four to obtain the positive-pair count. The ideal count
is \(\sum_{d\mid m}(-3/d)\), by the split, inert and ramified
prime factors. Its parity is one just for a square or three
times a square. This proves (3).

Two further identities are
\[
 A_1B+AB_1=B^4,\qquad A_2B+A_1B_1+AB_2=A_1B .                \tag{4}
\]
Put \(v'=(c^2-1)/8\) here, so the exponent of \(q\) is
\(n=4+8(u+3v')\). The first weight is \(u+v'\bmod2\),
which picks \(n=12\bmod16\) from (3). For the second use
\[
 \binom{-u-v'}2=\binom{-u-3v'}2+v'\bmod2 .
\]
By (3) the surviving exponents of \(AB\) are 4 and 12
modulo 32, so the first term on the right picks \(B^4\)
again. Adding \(AB_1\) proves (4).

Write \(V_j\) for the coefficient of \(t^j\) in \(X^{-2}P\)
with only \(q\)-exponents divisible by eight retained.
Since all \(A_j\) are supported at one modulo eight and
all \(B_j\) at three modulo eight, (2)–(4) give
\[
 \begin{aligned}
 V_0&=0,\qquad V_1=(AB)^2=Z_0^8,\\
 V_2&=(A_1B+AB_1)(A^4+B^4)=Z_0^{16}+B^8,\\
 V_3&= B^8+
        \big(Z_0(A_1+B_1)+Z_0^8+Z_0^{10}\big)^4 .
 \end{aligned}                                                \tag{5}
\]
For the last line the terms
\[
 (A_2B+A_1B_1+AB_2)(A^4+B^4)+A_1BA^4+AB_1B^4
\]
reduce to \(B^8\). The others are
\(AB(A_1+B_1+A^4B+AB^4)^4\), and
\(A^4B+AB^4=Z_0^7+Z_0^9\) by (3).

At \(32\mid 2y\) only \(V_3\) can contribute. Indeed
\(Z_0(A_1+B_1)=AA_1+BB_1+B^4\) has support at 2, 6 and 4
modulo eight, and \(Z_0^{10}\) at two modulo four. Thus
the only surviving term is \(Z_0^{32}\) in the cubic
coefficient. Since \(t^4=1+X^{32}\) and
\(t^3=1+X^8+X^{16}+X^{24}\), this proves (1).

## Replay and one-bit counterexample

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeisbits.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeisbits.py)
checked 400 full factor terms and 516 coefficients in (5)
through exponent 1024. Omitting the unary corrections
changed 29 of those coefficients. Direct and shifted
integer counts agreed on 27,051 terms at 256 even centers,
including 13,450 terms at negative shifted addresses.
All 512 low bin parities agreed. Omitting the reflection
changed 110 bins, and retaining only one side changed 260.
Five of the 32 centers divisible by 16 gave four odd bins.

At \(y=32\) the four bins vanish but the eight shifted
bins modulo eight have mask **0xbb**, with odd positions
\(0,1,3,4,5,7\). Extending the vanishing assertion by one
bit failed on 74 bins across the tested centers. Thus
the shallow cancellation alone gives no cost reduction
for the full prescribed address. Timed **.05 M4 CPU
seconds**, .07 wall and 19,267,584 bytes peak RSS. No
production powers, model fitting, GPU or cloud work.
