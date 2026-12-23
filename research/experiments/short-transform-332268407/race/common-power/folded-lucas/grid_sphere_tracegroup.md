# Resolving all 91 square complements just beyond Prime Grid

At the edge of [Prime Grid](<../../../../../../Explore Prime Grid.html>),
the 91 numbers \(2^{29}-t^2>536838145\) for positive odd t contain
**14 primes**. Trial primes through 193 excluded 54 numbers.
Combining two parity tables determined the other 37 answers exactly.
The new table includes traces divisible by three, which contribute
four of the primes.
The [later modulo-five tree](grid_sphere_oddprobe.md) recovered all
91 marks before screening the withheld numbers.

| Information after screening | Binary rank | Individual answers forced |
|---|---:|---:|
| Complete and split trace tables | 33 | 29 |
| [Level-seven rows](grid_record_level7_sphere.md) | 15 | 15 |
| Both | 37 | 37 |

The 14 primes, in increasing order, are

~~~text
536838151   536846263   536852143   536855783   536858143
536863343   536864023   536866151   536867663   536868103
536868511   536869951   536870743   536870791
~~~

The same repetition rule and square corrections gave the correct
prime-count parity in **192 of 192 groups** covering 65,027 numbers
above the viewer ceiling. The groups overlap. For every pair of
complete cells, the sum of their bits equals the sum of the corresponding
two split cells. The 91-position example and the choice of sieve cutoff
were explored during development.

A [fresh test at exponents 39 and 41](grid_sphere_holdout.md) recovered
165 withheld answers after classifying the other inputs. At prize size
the tested equations give only four distinct columns across 12,266,645
surviving candidates. The additional signed rule tested at exponent 43
splits these into eight groups.

| Source exponent | Target exponent | Values above the viewer | Primes | Correct group parities |
|---:|---:|---:|---:|---:|
| 13 | 29 | 91 | 14 | 64 |
| 7 | 31 | 20,066 | 3,522 | 64 |
| 9 | 33 | 44,870 | 7,452 | 64 |

In one replay the prediction and edge reconstruction took 0.256 s
including the viewer's JavaScript. Independent FLINT verification of
all 65,027 labels and group totals took 0.060 s. The repetition rule
also gives **4,139,007 distinct prime factors** at exponent 332,192,841.
It leaves their positions, sizes and square cofactors unknown.
[Executable replay](grid_sphere_tracegroup.py)

## Which groups repeat

Take odd \(D\ge3,\ e=D+2,\ n=2^e-t^2>0\). Choose the sign of
every odd t so that \(t=1\bmod4\), and write \(C=(t-1)/4\).
This counts the reflected entries only once. Mark n when
\(\tau(n)/2\) is odd, with \(\tau\) the positive divisor count.
Since \(n=7\bmod8\), this marks primes and numbers \(n=p u^2\)
with p prime and \(v_p(u)\) even. The latter include the primes
at \(u=1\).

For \(D=2P-s\), where P is a power of two and s is odd, use two
tables of mark parities.

* \(A_P(j)\) takes every t in \(C=j\bmod 2P\).
* \(B_P(j)\) takes \(3\nmid t\) in \(C=j\bmod P\).

The parity restricted to \(3\mid t\) at \(C=j\bmod P\) is
\(A_P(j)+A_P(j+P)+B_P(j)\). All sums of bits use XOR.

Choose a smaller power Q of two with \(0<s<Q,\ 2Q-s\ge\log_2(8Q)\).
Use exponent \(2Q-s+2\) for its two tables. Then
\[
 \boxed{\begin{aligned}
 A_P(j) &= A_Q(j\bmod2Q)+[j=0\bmod2Q]+[j=0\bmod2P],\\
 B_P(j) &= B_Q(j\bmod Q).
 \end{aligned}}
\]
Thus the complete table repeats after toggling the initial entry
of the small table and toggling the first entry of the result.
The exclusion of multiples of three in the earlier sphere calculation
is what makes the second formula different.

## Why the complete trace has one exceptional entry

Put \(q=2^D\) and take the curves
\(E_a:y^2+xy=x^3+a\) over \(\mathbf F_q\), \(a\ne0\).
Write \(t_a=q+1-\#E_a(\mathbf F_q)\), let \(\alpha_a\) be the odd
root of \(X^2-t_a X+q\) and set \(\ell_a=-\log(\alpha_a)/4\)
in \(\mathbf Z_2\).

For each signed t, the number of a with \(t_a=t\) has parity
\(\tau(n)/2\bmod2\). The [class-number argument](grid_igusa_witt.md#from-class-numbers-to-the-filter)
requires only \(n=7\bmod8\) for this step. In detail write \(n=d u^2\)
with d squarefree. The sum of class numbers over conductors dividing u
counts the curves with the stated trace. The maximal order has even
class number unless d is prime, by genus theory. If \(d=p\) is prime
then exactly the p-power conductors have odd class number, by the
order class-number formula. Their count is \(1+v_p(u)\), giving the
claimed parity. All these discriminants avoid the extra-unit cases.

Let \(\mathcal E(W)\) be the binary Artin–Hasse exponential and put
\(X=\mathcal E(W)-1=W+\cdots\). Use the
[Witt splitting coefficients](grid_igusa_witt.md#two-transfer-matrices)
\(g_k(W)\) and their matrices
\[
 M_{ij}=W^{j-i}g_{2i-j},\qquad N_{ij}=W^{j-i}g_{2i-j+1},
 \qquad i,j\ge0.
\]
Negative subscripts give zero, \(g_0=1,\ g_1=W+\cdots\)
and \(v_W(g_k)\ge k\). The complete and filtered trace sums satisfy
\[
 \sum_{a\ne0}(1+X)^{\ell_a}=\operatorname{tr}(M^D)
      =1+\operatorname{tr}(N^D),\qquad
 \sum_{\substack{a\ne0\\3\nmid t_a}}(1+X)^{\ell_a}
      =\operatorname{tr}((MN)^{(D-1)/2}M).
\]
The second identity is the filtered transfer. To obtain the first
one, omit the filter in the splitting product. Summation over a
retains just the choices of indices \(k_i\) with
\(\sum_{i=0}^{D-1}k_i2^i=b(2^D-1)\).
Start at \(b_0=b\) and use \(b_{i+1}=(b_i+k_i)/2\). The displayed
equality gives integral carries and \(b_D=b_0\), and conversely
every closed path gives one such choice. The matrix entries are
\(M_{b_{i+1},b_i}\), with W powers telescoping. Row zero of M
contains only a one at column zero. Deleting row and column zero
gives N exactly. This proves the first trace identity.
[Unit root](proth_diffusion_orbit_trace.md) · [Splitting source](proth_diffusion_character.md)

In particular \(\operatorname{tr}(N^D)\) has order exactly D.
Its row i costs at least \(i+1\) powers of W, and the constant
path at zero gives leading coefficient one. For any dyadic
\(L\le D\) with \(D\ge\log_2(4L)\), the complete parity of marks
over \(C\bmod L\) is therefore **one at zero and zero elsewhere**.
Indeed \(\alpha_a=t_a\bmod4L\). The map
\(C\mapsto-\log(1+4C)/4\) is an isometry on \(\mathbf Z_2\),
preserves zero and permutes the classes modulo L. In the ring
modulo \(X^L\) the powers \((1+X)^j,\ 0\le j<L\) form a basis
and their exponents are taken modulo L.

## Repeating the first few terms

Both \(U=N/W\) and \(U=MN/W\) reduce modulo W to the same
idempotent matrix with first row \((1,1,0,\ldots)\) and all
other rows zero. Thus \(U(I+U)\) has entries divisible by W.
For any power of two f, any \(k\le f\), and \(b\ge k\),
\[
 U^{b+f}+U^b=U^b(I+U)^f=0\bmod W^k .
\]
Powers and traces can be checked at finite truncation since
row i in either U has order at least i. Iterating gives the same
conclusion for a shift by any multiple of f.

For \(A_P\) use \(k=s,\ f=2Q,\ b=2Q-s,\ U=N/W\).
For \(B_P\) use \(k=(s+1)/2,\ f=Q,\ b=Q-(s+1)/2,\ U=MN/W\)
and multiply on the right by M. The complete series after removing
the term one agrees with its smaller counterpart shifted up by
\(2P-2Q\), modulo \(W^{2P}\). The filtered series agrees with
its smaller counterpart shifted by \(P-Q\), modulo \(W^P\).
In both cases changing variable to X preserves the shifts, since
\((W/X)^f=1\bmod X^f\).

Writing \(Y=1+X\), a shift from length L to a dyadic multiple
\(L'\) multiplies by
\[
 X^{L'-L}=(1+Y)^{L'-L}
            =\sum_{i=0}^{L'/L-1}Y^{iL}.
\]
This repeats the smaller vector of coefficients in the Y basis.
The isometry from C to \(\ell_a\) commutes with reduction at either
precision. Restoring the constant one in the complete series
gives exactly the two exceptional terms in the boxed formula.

## Prime corrections and recovery at the grid edge

The replay uses the actual viewer functions for 21,592 distinct
pixel values, checking the reflected mapping at every lookup. The
largest was 536,837,423. Each prime contributes one mark. To count
the extra marks for \(e\le33\), any odd prime r with \(r^2\mid n\)
must have \(r=1,7\bmod8\) because 2 is a quadratic residue modulo r.
Also \(n/r^2=7\bmod8\) so \(r\le\sqrt{2^e/7}\). Lift both roots
of \(t^2=2^e\bmod r\) to \(r^2\) and visit just those progressions.
Strip the largest square from every affected n. Its cofactor is at
most \(2^{33}/49\), within the viewer. Count a correction when this
cofactor is prime p and the square root of the removed part has
even p-valuation.

For the source exponent, XOR the prime flags and extra marks.
Apply the two repetition rules. For the target, XOR away the visible
primes and all extra marks. The result counts primes beyond the
viewer modulo two. The following hexadecimal words give the 32
complete cells first, followed by 16 cells with \(3\nmid t\)
and 16 with \(3\mid t\), from least to most significant bit.

| e | Removed extra marks at e | Prime parity outside |
|---:|---:|---|
| 29 | 218 | 4400298c31025c8e |
| 31 | 382 | 2142135b114b2352 |
| 33 | 704 | 1f1b3aba55337092 |

For 29 use also the [three rows modulo seven](grid_record_level7_rotation.md),
which repeat from 21 to 29. The corresponding corrected 24-bit
word is a02510. Each of the 37 survivors contributes one unknown
binary prime flag with a known column in each system.
Binary elimination of the combined system determines all 37.
The independent check visits signed traces in increasing steps of
four and proves or disproves primality with FLINT. Six further
comparisons of the small and repeated tables agreed on all 384
mark-parity entries.

## Two large exponents

**At \(e=332192841\)** take \(P=2^{28}\) and \(D=e-2>P\).
The complete parity modulo P has its single one at zero. The
[8,192-bit table](grid_cube_pole.md) for \(3\nmid t\) supplies
2,069,504 odd groups, each combining 64 residue classes of C modulo P.
Exactly one of these groups contains zero. On restricting instead to
\(3\mid t\), only that group changes parity. The two disjoint
families therefore give \(2069504+2069503=4139007\) odd groups.
The replay regenerated the 8,192 bits from the stored eigenvalue
using the independent reader.

**At \(e=536870911\)** take \(P=2^{28},\ s=3,\ Q=4\).
The six small complements at exponent seven are
127, 119, 103, 79, 47 and 7. They give \(A_4=11100110\) and
\(B_4=1010\) in increasing cell order. Thus the complete table
is the pattern **0110** repeated, with its first entry toggled.
The filtered table is **10** repeated.

For a parent j modulo P, consider the two complete cells j and
\(j+P\), and the two filtered counts, one for each divisibility
class modulo three. For \(j=1,2\bmod4\), both complete cells are
odd. For \(j=0\bmod4,\ j\ne0\), both filtered counts are odd.
At \(j=0\) the first complete cell is odd. Taking these disjoint
groups gives \(3P/2-1=402653183\) odd counts.

Different traces require different p in \(2^e-t^2=p u^2\), by
[uniqueness of the odd representation](grid_sphere_sections.md#what-the-1024-coefficients-guarantee).
Here \(D=536870909\) is prime. In \(\mathbf Q(\sqrt{-p})\), the
element \((t+u\sqrt{-p})/2\) generates the D-th power of a prime
ideal above two, because its norm is \(2^D\) and its coordinates
are odd. Order one would require an element of norm two, forcing
\(p=7\). Otherwise the class number is at least D. For
\(p\le2^{51}\), the [reduced-form estimate](grid_sphere_order.md#a-finite-class-number-bound)
without a restriction at three gives, for \(B=\lfloor\sqrt{2^{51}/3}\rfloor\),
\[
 h(-p)\le\sum_{a\le B}2^{\omega(a)}
 \le\sum_{a\le B}\tau(a)
 \le B(1+\log B)<496598001<D .
\]
Consequently **at least 402,653,182 of the primes exceed \(2^{51}\)**.

These statements concern factors. A prize candidate would require
an explicit position and primality certificate. The translated
100-million-digit search needs trace precision \(2^{166096393}\)
even before its offset split. At that width the smaller-table
condition fails since the width already exceeds D.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_tracegroup.py
~~~
