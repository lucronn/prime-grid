# A ternary cutoff and a six-dimensional field for the prime product

On the [8,192 by 8,192 rectangle](grid_parallel_pelldiskmiddenserectangle.md),
all 67,108,864 entries pass the same proper-divisor exclusion. This
reduces the four-corner product to two gcds and gives a determinant
quotient over a fixed field of 15,625 elements. Both constructions
return information about the prime entries. Computing that information
at full scale remains open. On the 12 by 12 control, individual tests
were 19.5 times faster than the two-gcd calculation.

[Replay](grid_parallel_pelldiskmiddenserectbin.py) ·
[Related two-sided cutoff on a different grid](grid_parallel_sqcross.md)

## One exclusion on all positions

Write \(a=A+4i,\ b=B+4j,\ n=1+2^a3^b\) with \(A=166096406\),
\(B=104795165\), and \(0\le i,j<s=8192\). Use
\[
 v=69881265,\qquad U=3^v,\qquad H=U/3.
\]
No divisor \(d\) of any n with \(1<d<n\) satisfies \(d=1\bmod U\).
Indeed \(U\mid n-1\), so the complementary divisor would also be
one modulo U. Write \(n=(1+Ur)(1+Ut)\) for positive r and t.
The fractional part would obey
\[
 \left\{\frac{n-1}{U^2}\right\}
 \le \frac{r+t}{U}
 \le \frac{rt+1}{U}
 < \frac{n-1}{U^3}+\frac1U < 2^{-46}.
\]
The minimum of \(\log_2(U^3/(n-1))\) over this grid exceeds
47.09061 by interval arithmetic.

To contradict the inequality at every position, take
\(K=11(s-1)+48=90149\) and compute a single binary prefix
\[
 x=\left\lfloor\frac{2^{A+K}}{3^{2v-B}}\right\rfloor\bmod 2^K.
\]
For each j, examine the leading \(4(s-1)+40\) bits, including
leading zeros, then multiply x by 81 modulo \(2^K\). Offsets
\(4i\) access the first 40 fractional bits after the column shifts.
A bit mask marks identical neighbors. Intersecting it with shifts
of itself by 1, 2, 4, 8 and 16 in sequence tests 32 consecutive
equal neighbors. One final intersection with a shift by 7 tests 39.

Across all 8,192 rows there was no run of 40 zeros or 40 ones.
Each approximate fraction lies between \(2^{-40}\) and \(1-2^{-40}\).
The omitted tail is nonnegative and strictly below
\(16^i81^j2^{-K}\le 2^{-48}\). Thus adding it preserves the lower
bound without wraparound. The full exclusion took 1.15 CPU seconds
on one low-priority thread. It applies to composite and prime labels
alike and does not reduce the survivor count.

## A product using two checkpoints

Let P be the product over any nonempty subset of positions, and let
\(a_*, b_*\) be upper bounds on the two exponents within the grid.
The selected prime product is
\[
 Z=5^{2^{a_*}H}\bmod P,\qquad
 G=\frac{\gcd(P,Z^{3^{b_*-v+1}}-1)}{\gcd(P,Z-1)} .
\]
For any prime divisor p of a composite label, \(v_3(p-1)<v\).
After taking the H-th power, the order of five modulo p has lost
its entire ternary part. Thus if the numerator contains p, so does
the denominator. Their valuations agree because the geometric sum
is \(3^{b_*-v+1}\bmod p\), a unit. This handles repeated factors.
For a prime label n, five has order \(n-1\) by the
[fixed witness argument](grid_parallel_pelldiskmiddenserectangle.md#why-five-suffices).
Hence n divides only the numerator and occurs once, as the exclusion
prevents it from dividing any other label.

The replay finds an odd \(v<b_{\min}\) for controls by checking
\(\lfloor(n-1)/U\rfloor\bmod U>\lfloor(n-1)/U^2\rfloor+1\)
directly. The two checkpoints agreed with independent FLINT primality
and individual order tests on 520 qualifying grids covering 2,454
entries with 97 prime occurrences. Five grids had multiple hits.

For \(A=132,B=95\), median CPU milliseconds from six rotated runs
include construction of P and exclude finding v.

| Side | v | Primes | Four corners | Two checkpoints | Individual |
|---:|---:|---:|---:|---:|---:|
| 4 | 67 | 0 | 1.1065 | 1.0015 | 0.1820 |
| 8 | 75 | 2 | 12.5295 | 10.5000 | 0.8290 |
| 12 | 85 | 4 | 49.0530 | 39.6075 | 2.0275 |

The shorter version still needs the full terminal exponent and a
residue modulo P. For the full rectangle the first exponent alone
has more than 276 million bits.

## Two invertible determinants

Let Y act independently on the residues of each selected n by
multiplication by \(5^H\bmod n\). Use its permutation matrix.
Take \(\gamma\) of order 21 in \(\mathbf F_{5^6}\), for instance
the residue of x modulo \(x^6+2x^4+2x^3+2x^2+1\). Then
\[
 \boxed{\displaystyle
  G\bmod5=\left(\frac{\det(I-\gamma Y)}
                         {\det(I-\gamma Y^3)}\right)^{31}.}
\]

For any composite label, the order of \(5^H\) is coprime to three
at every prime power dividing n, since the prime itself exceeds three.
Every cycle length \(\ell\) is therefore coprime to three.
Cubing leaves each cycle intact up to reordering. Its determinant
factor \(1-\gamma^\ell\) is a unit and cancels.

At a prime label the fixed zero cancels. The other residues form H
cycles of length \(\ell=2^a3^{b-v+1}\), a multiple of nine and
coprime to seven. Each splits into three cycles of length \(\ell/3\)
under cubing. For \(t=\gamma^{\ell/3}\), a primitive seventh root,
the quotient per cycle is
\[
 F(t)=\frac{1-t^3}{(1-t)^3}.
\]
Both numerator and denominator are units. In characteristic five,
\(F(t)^{31}\) is the product of its conjugates at powers 1, 5 and 4
of t. Since \(F(1/t)=F(t)\), use powers 1, 2 and 4 instead.
Set \(M=\prod_{h\in\{1,2,4\}}(1-t^h)\). Multiplication of those
exponents by three gives their negatives as a set modulo seven.
The corresponding product equals \(-M\) because the three exponents
sum to seven. The product over all six nonzero exponents gives
\(-M^2=7\). Thus \(F(t)^{31}=-M/M^3=1/7=3\bmod5\).
As \(H=1\bmod4\), the whole label contributes \(3^H=3=n\bmod5\).

The replay independently walked the two permutations on 2,364,772
states each, using direct enumeration to check the divisor condition.
For 433 it also computed both matrix characteristic polynomials over
the base field and evaluated them in reverse coefficient order.

| Label | v | Residue |
|---:|---:|---:|
| 433 | 1 | 3 |
| 34,993 | 5 | 1 |
| 559,873 | 5 | 1 |
| 1,769,473 | 1 | 3 |

Together the four labels yield 4. As all prime labels are 3 modulo
five, this determines the prime count modulo four. A result of one
is ambiguous between zero hits and a positive multiple of four.

## Cost of expanding the rational function

Replace \(\gamma\) by an indeterminate z before taking the 31st
power. Composite terms cancel identically. For each prime, put
\(k=(n-1)/(3H)=2^a3^{b-v}\). Its quotient becomes
\[
 \left(\frac{1+z^k+z^{2k}}{(1-z^k)^2}\right)^H .
\]
Each of the k denominator roots has multiplicity \(2H\), since
\(5\nmid k\). A numerator root from row \(j'\) has order whose
ternary part is exactly \(3^{B+4j'-v+1}\). It can remove a root in
row j only if \(j'=j-d\) for some \(d\ge1\). All columns from that
row together cover at most the fraction \(2\cdot3^{-4d}\) of the
k roots, by counting those with the required ternary order.
Summing over d gives \(1/40\). The reduced denominator degree is
therefore at least
\[
 \frac{39}{40}\sum_{\rm hits}2Hk
 =\frac{13}{20}\sum_{\rm hits}(n-1).
\]
Even one prime makes a dense expansion infeasible. Direct permutation
walks take n visits per label, and H itself has 110,759,183 bits.
An efficient evaluation at the single field point would need to
avoid both expansions.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectbin.py
~~~
