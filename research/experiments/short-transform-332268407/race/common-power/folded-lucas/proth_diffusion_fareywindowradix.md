# Checking large-divisor windows at the full exponent with small determinants

**All 128 tested families are empty across all 67,108,864 labels.**
A necessary polynomial condition excluded all 8,589,934,592
label–center combinations in 0.0261 CPU seconds. On the first
family even replacing any one of the five coefficients by an
arbitrary signed integer of up to one million bits, with a smaller
window, gave no hits. This is an exact test of the proposed
centers. It leaves the primality status of each label open.

[Replay](proth_diffusion_fareywindowradix.py) ·
[General shared lattice](proth_diffusion_fareywindow.md) ·
[Previous per-center search](proth_diffusion_fareyjump.md)

## Integer parameters

Let
\[
 Y=2^{55\,365\,467},\qquad D=928s^2,\qquad
 n=1+D Y^6,\qquad s=3073+6i,\quad 0\le i<2^{26}.
\]
This is the actual pool since \(332\,192\,807=6\cdot55\,365\,467+5\).
Use
\[
 C(t)=\sum_{i=1}^5 c_i t^i,\qquad |c_i|<2^B .
\]
The \(c_i\) can depend on the label. We seek any
\(|e|\le X\) with \(\gcd(C(Y)+e,n)\ge\sqrt n\).
A hit with gcd below \(n\) would supply a proper factor.
Here are the two ranges used.

| Coefficient bound \(B\) | Radius \(X\) | Form of the computed test |
|---:|---:|---|
| 93 | \(2^{55\,364\,603}\) | 128 families \(c_i=a_i+b_i s\) |
| 1,000,000 | \(2^{49\,365\,167}\) | One free coefficient in the first family, five choices |

For each family draw five pairs \(a_i,b_i\) in order with
Python Random seed 2026121801, each draw uniform from
\([1-2^{64},2^{64}-1]\). This gives the first bound since
\(s+1<2^{29}\). These are exploratory center choices.
Every exclusion is certified by integer identities. The
second test lets the free coefficient vary separately at
every label, including choices made after seeing that label.

The [uniform argument](proth_diffusion_fareywindowbox.md)
subsequently excluded proper large gcds for all five coefficients
varying simultaneously, including degenerate cases where both
determinants vanish.

## Five columns suffice

In the formal variable \(t\), set \(V=1+D t^6\). Reduce the
following five expressions modulo \(V\), replacing \(D t^6\)
by \(-1\) at most once per term.
\[
                -DC,\ -DtC,\ -Dt^2 C,\ DC^2,\ DtC^2 .
\]
All degrees before reduction are at most eleven. Let \(B_j\)
be the length-five row of coefficients of \(t^j\) in these
remainders. Stack \(B_3,B_4,B_5\) into a matrix \(M\).
Define the following rows of polynomials.
\[
 U_0(t)=-B_0-tB_1-t^2B_2,\qquad
 U_1(t)=D(1,t,t^2,0,0),\qquad
 U_2(t)=D(0,0,0,1,t).
\]
For \(0\le i<j\le2\), form the five-by-five determinant
\(\Delta_{ij}(t)\) with first three rows \(M\), then rows
\(U_i(t),U_j(t)\). Define
\[
           R(t)=\Delta_{02}(t)^2-\Delta_{01}(t)\Delta_{12}(t).
\]
**A hit requires \(R(0)=R(1)=0\) as integers.**
The test uses low-degree polynomials, even though the original
numbers have over 100 million decimal digits.

## Proof with explicit size bounds

For each set of four columns of \(M\), take its signed vector
of three-by-three minors, filling the remaining entry with zero.
Call it \(v\). Then \(Mv=0\). Put
\[
       H_v(t,z)=(U_0(t)+zU_1(t)+z^2 U_2(t))v .
\]
By construction \(V\mid H_v(t,-C(t))\) over the integers.
At a hit, the large gcd divides \(H_v(Y,e)\).

Write \(b=2B+71\). Each \(B_j\) entry has magnitude below
\(2^b\), since \(D+1<2^{68}\) and each square coefficient
is a sum of at most five products. Therefore
\[
 \|v\|_\infty<2^{3b+3},\quad
 |[t^\ell]U_0v|<2^{4b+6},\quad
 |[t^\ell]U_i v|<2^{3b+71}\quad(i=1,2).
\]
In both rows of the table
\(4b+12<\log_2 Y,\ 10b+23<\log_2 Y\) and
\(X\le Y/2^{3b+80}\).
Thus even the sum of the absolute term bounds at \((Y,e)\)
is below \(Y^3<\sqrt n\). This forces \(H_v(Y,e)=0\).

If \(M\) has rank three, these minor vectors span its kernel,
as is seen by fixing three pivot columns and adjoining each
remaining column. Hence \(U_0(Y)+eU_1(Y)+e^2U_2(Y)\) is in its
row span. In the two remaining dimensions this means
\(\Delta_{02}=-e\Delta_{12}\) and
\(\Delta_{01}=e^2\Delta_{12}\) at \(Y\). If the rank is
smaller, all three determinants vanish directly.
Consequently \(R(Y)=0\).

The coefficient sum norm of each determinant is below
\(5!\cdot9\cdot2^{5b}<2^{5b+11}\), by expanding the determinant.
The coefficient sum norm of \(R\) is below \(2^{10b+23}<Y\).
Reduce \(R(Y)=0\) modulo \(Y\). Its constant term must be
zero. Divide by \(Y\) and repeat to prove that every coefficient
vanishes. In particular the two small evaluations are necessary.

## Exhausting labels and coefficients

For a fixed template the replay works in the polynomial ring
over the prime field of order 2,147,483,647, with \(s\) the
variable. In every one of 128 cases the monic gcd of \(R(0)\)
and \(R(1)\) was exactly \(s^{12}\). The only possible root
modulo this prime is zero. Every label is positive and smaller
than the prime.

For one free coefficient, work modulo successive small primes.
For each label residue \(s\) use that coefficient as the
polynomial variable. Retain a residue if the two polynomials
have a common root in the prime field, including both identically
zero. Combine allowed classes with \(s=1\bmod6\) using the
Chinese remainder theorem, discarding classes outside the label
range. This grants independent choices for the unknown coefficient
at every prime. No label survives even that relaxation.

| Free coefficient | Largest intermediate class count | First prime giving zero |
|---:|---:|---:|
| \(c_1\) | 2 | 37 |
| \(c_2\) | 23,328 | 53 |
| \(c_3\) | 7,200 | 53 |
| \(c_4\) | 5,184 | 53 |
| \(c_5\) | 4,320 | 53 |

Here the prime sequence starts at five and omits 29.
At each degree there are \(2^{1\,000\,001}-1\) allowed
integers for the free coefficient. This counts possible parameter
values, with overlap between the five families.

## How often could random centers of this form work?

The same argument gives a distributional bound. At a fixed
label each \(B_j\) has degree at most two in the five coefficients.
Each determinant has degree at most eight because only its first
three rows and possibly \(U_0\) depend on them. The degree of
\(R(0)\) or \(R(1)\) is at most 16. The first computed template
proves that at every actual \(s\), at least one of these is a
nonzero polynomial over the rationals. It also supplies a nonzero
evaluation in the ten affine parameters. A nonzero polynomial
of total degree \(d\) has at most \(d L^{k-1}\) zeros on a
\(k\)-dimensional grid with \(L\) choices per coordinate, by
induction on the final variable. Taking a union over labels
bounds the probability of any hit for one uniform affine template
by \(16\cdot2^{26}/(2^{65}-1)<2^{-34}\).
For five uniform coefficients in the second range, constant
across labels, the bound is \(16\cdot2^{26}/(2^{1\,000\,001}-1)
<2^{-999\,970}\). These estimates assume the stated sampling
laws. A strategy targeting the common zero set could behave
differently.

## Independent checks and cost

A separate implementation explicitly constructed the five
minor polynomials and used all ten pairs of quadratic resultants
instead of the five-row determinant test. Their joint gcd was
\(s^{16}\) for each of the same 128 templates. The two
constructions have different determinant factors and both
exclude all positive labels. A separate enumeration of the
free coefficient over each small field used the original
eight-column determinant, polynomial reduction and direct
testing of every residue until a witness or exhaustion.
It reproduced the five stopping primes. After prime 31 the
respective counts were 2, 14,920, 4,200, 2,710 and 3,066.

The saved replay checks 256 projected identities against
eight-by-eight integer determinants. For 128 positive controls,
replace \(D\) by a cube \(v^3\) and take
\(C(t)=(a t+b)(1-vt^2+v^2t^4)-b\). At \(e=b\) the factor
\(1-vY^2+v^2Y^4\) divides \(n\) and the endpoint.
The program checked the large proper gcd and the necessary
conditions directly on smaller integers. These controls use
deliberately factorable moduli.

One low-priority M4 thread took 0.0261 CPU seconds for the
128 fixed templates and 0.417467 for the free coefficient
checks. Including controls the replay took 0.461886 CPU
seconds, 0.87 elapsed, 43,843,584 peak resident bytes.
The independent checks took 0.047409 and 2.076 CPU seconds.
Development runs were additional. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_diffusion_fareywindowradix.py
~~~
