# Both axes at the prize exponent

The second axis of the [paired grid](grid_cube_cross.md) gives **4,150**
odd offsets in addition to the [first axis's 4,042](grid_cube_pole.md).
At \(e=332192841\), the two families together contain at least
**4,194,304 distinct prime factors** in numbers of the form \(p t^2\).
The factors have unknown sizes. The result uses the existing
9,145 coefficients and does not identify a prime candidate.
[Replay](grid_cube_axes.py) · [Input](grid_cube_pole.bits)

## Reading two tables

Let \(D=e-2,\ P=2^{28}\). Take signed \(x=1+4A\), choosing one sign for
each positive odd absolute value. The column family has \(n=2^e-x^2>0\)
and \(3\nmid x\). The row family has \(n=2^e-3x^2>0\), allowing
multiples of three. Count a hit when the number of divisor pairs is
odd, equivalently \(n=p t^2\) with \(p\) prime and \(v_p(t)\) even.

By the [cubic trace identity](grid_cube_trace.md), the two integer
traces in degree \(2D\) are \(x^2-2^{D+1}\) and \(2^{D+1}-3x^2\).
Their odd roots agree modulo \(8P\) with \(c x^2\) for \(c=1,-3\),
respectively. Thus the character exponents are
\[
 \ell_c(A)=-\log(c)/4-\log(1+4A)/2\pmod{2P}.
\]
The 2-adic logarithm divided by four on \(1+4A\) preserves the
valuation of differences of \(A\). Hence the two maps enumerate the
even and odd exponents modulo \(2P\), respectively, once each.

Use the same six [shift bits](grid_carry_depth.md) as for the column
grid, with sum \(s=2^{15}+2^{16}+2^{19}+2^{20}+2^{25}+2^{26}\).
For each submask \(i\) of \(s\),
\[
 \ell_c(A+i)-\ell_c(A)=-2i/x\bmod 2P .
\]
The first omitted logarithm term has valuation at least 32.
For the binary Artin–Hasse series \(\mathcal E=1+W+\cdots\),
the sum of the shifted multipliers is therefore
\[
 \mathcal E^{-\ell_c(A)}
 \prod_{j\in\{15,16,19,20,25,26\}}
             (1+\mathcal E^{2^{j+1}/x})
 =\mathcal E^{-\ell_c(A)}W^{2s}(1+O(W^{65536}))\pmod{W^{2P}} .
\]
Here \(\mathcal E^{1/x}=1+W+\cdots\) because \(x\) is odd.
In the [character reader](grid_igusa_witt.md), take degree \(2P\)
of this product times \(\tau V_D\). The leading eigenvalue gives
\(V_D=W^D U^D\bmod W^{3D}\) and \(3D>2P\).
The residual degree \(2P-D-2s=9145\) permits dropping the error.
By Frobenius, \(U^D\) can use exponent \(D\bmod16384=7239\)
and \(\ell_c(A)\) needs only 14 bits. The result is exactly the
character distribution of \(W^{7239}U^{7239}\bmod W^{16384}\)
read at \(\ell_c(A)\) for each of the two axes. Each table repeats
after 8,192 offsets.

The independent calculation uses the [blocked scalar reader](grid_cube_verify.py).
Find \(r\) with \(7239r=\log(-3)/4\bmod16384\) by expressing
\(-3\) as a power of five modulo 65,536. Feed \(U\mathcal E^r\)
to the original column reader. The exponent translation produces
the row table. Both calculations agree throughout. The SHA-256 of
the row bits packed in order with the lowest bit first is
**3a58daf858722cc34eebdbdec2ab4d5df737bf0944a1c9edcfe406572fa48cd8**.
Smaller checks compared 824 entries and 704 shifted group values
against direct sphere enumeration.

## Interpreting the overlap

| Column parity | Row parity | Offsets |
|---:|---:|---:|
| 0 | 0 | 2,058 |
| 0 | 1 | 2,092 |
| 1 | 0 | 1,984 |
| 1 | 1 | 2,058 |

Offset zero is odd in the column table and even in the row table.
There are exactly 8,192 ones across 16,384 entries. Changing the
reduced degree to 7,241, 7,243 and 7,245 gives totals of 8,188, 8,226
and 8,124. The observed balance fails at all three nearby depths.

Set the six shift bits of the base \(A\) to zero. The 64-class
groups then partition the classes modulo \(P\), with 512 groups
for each low offset. Every odd group contains a hit. Within a
family, two different hits cannot share \(p\). For \(a=1,3\) and
two solutions \(a x_i^2+p t_i^2=2^e\) with positive coordinates,
\[
 a(x_1t_2-x_2t_1)(x_1t_2+x_2t_1)=2^e(t_2^2-t_1^2).
\]
All coordinates are odd. One parenthesis has 2-adic valuation one,
while the product is divisible by \(2^{e+3}\). Both parentheses have
absolute value below \(2^{e+1}\), so the other vanishes and the
two positive solutions agree. Across families the primes are disjoint,
being 7 and 5 modulo 24, respectively. This gives 2,069,504 plus
2,124,800 distinct prime factors. A common lit offset need not
come from the same point of the sphere.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_cube_axes.py
~~~
