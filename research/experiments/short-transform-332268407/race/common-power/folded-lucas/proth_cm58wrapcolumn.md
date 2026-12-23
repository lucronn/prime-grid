# An entire dyadic column for a 100-million-digit input

On the [26-bit survivor list](proth_cm58wrapfirst.md), index
**10,988,687** is composite with least prime factor **420,778,751**.
This leaves **12,824,928** unresolved and 54,283,936 verified
composites. The SHA-256 of the new mask after clearing just that
index, one byte per raw index, is

~~~text
25bb366610cbe83a56bc79dc3b61dd36a29b547af8c8974a7a73f7e7136dc4c1
~~~

I calculated that prime factor's contribution to the
[128-bit screen](proth_cm58wrapfirst.md) over **every one of the
166,096,409 cutoffs**. After 973 exceptional positions the column
is constant, and all exceptions occur at \(j\le2029\). Building
the prefix and proving the constant tail used 1.194 CPU seconds.
This is one known divisor. Other divisors can contribute to the
full screen, and finding them remains the main unresolved cost.
[Implementation](proth_cm58wrapcolumn.py)

## Verifying the factor

Write \(P=420778751,\ M=332192807,\ s=3073+6i,\ n=1+29s^2 2^M\).
The factor arose by testing divisors of \(2^h-1\) for small \(h\).
Here \(P\) is prime, \(\operatorname{ord}_P(2)=95\), and direct
modular powering gives \(P\parallel n\) at the displayed label.
A segmented prime sieve checked all 24,234,941 primes between
\(2^{26}\) and \(2^{29}\), and found only \(P\). The modular
squares use unsigned 64-bit arrays with intermediates below
\(2^{59}\). Thus the first three complete discrepancies on this
label are \(B_{2^{27}},B_{2^{28}},B_{2^{29}}=0,0,1\).
This supplementary sieve covers just the one index.

## A constant tail from binary carries

Set \(h=95,\ A=(2^h-1)/P\), padded to \(h\) bits, and
\(L_j=\lfloor2^j/P\rfloor\). The column entry from (2) of the
screen is
\[
  V_j(P)=P\left(1-(-1)^{L_j}
               \binom{n/P-1}{L_j}\right)\bmod 2^{128}.
\]
The low \(M\) bits of \(n/P-1\) are the complement of repeated
copies of \(A\), since \(1/P=-A\sum_{b\ge0}2^{bh}\) in the
2-adic integers. Reading from the high end, the \(j\)-bit
word \(L_j\) is the first \(j\) bits of the real binary
fraction \(1/P=0.\overline{A}\).

Compare the lower \(j\) bits of these two operands. Each complete
block of \(h\) positions contains at least
\[
   \min_{0\le t<h}\operatorname{popcount}(A\mathbin{\&}
                   \operatorname{rotate}_t(A))=3
\]
places where the top argument has a zero and the lower argument
has a one. Subtraction must borrow there regardless of any
incoming borrow. By Kummer's theorem the valuation of the
binomial is at least \(3\lfloor j/95\rfloor\). This proves
\(V_j(P)=P\bmod 2^{128}\) for every \(j\ge4085\) through the
final cutoff. Exhausting all 95 rotations costs only small
integer operations. For other divisors the minimum can be zero,
or their binary period can be too expensive to traverse.

For \(27\le j<4085\) replace the upper argument by
\((P^{-1}\bmod 2^{j+128})-1\), using binomial periodicity as in
the screen. For upper argument \(x\) and lower \(y\), evaluate
the valuation by \(\operatorname{popcount}(x-y)+
\operatorname{popcount}(y)-\operatorname{popcount}(x)\). The
remaining unit part uses the following small polynomial tables.

## Computing the odd factorial with short tables

Use \(Q=2^{128}\) and \(F(v)=\prod_{j=1}^v(2j-1)\).
The odd part of \(x!\) is the product over \(l\ge0\) of
\(F(\lceil\lfloor x/2^l\rfloor/2\rceil)\). Each inner argument
can be reduced modulo \(2^{127}\) since the product over all
odd residues modulo \(Q\) is 1. Pair inverses and multiply the
four self-inverse residues to see this.

For \(a\ge2\) fix \(0\le r<2^a\). As a function of \(t\ge0\),
\(F(2^at+r)\) agrees modulo \(Q\) with an integer-valued
polynomial of degree at most \(D=2\lfloor127/(a+1)\rfloor\).
To see this write
\[
 F(2^at+r)=F(r)\prod_{v=0}^{t-1}C(v),\qquad
 C(v)=\prod_{j=1}^{2^a}(2^{a+1}v+2r+2j-1).
\]
The constant of \(C-1\) is divisible by \(2^{a+1}\) by the
same odd-residue product identity. Its degree-\(b\) coefficient
for \(b>0\) is divisible by \(2^{(a+1)b}\).
In the expansion choosing nonconstant factors \(C(v)-1\)
at increasing positions, a choice of degrees \(b_i\) with
\(\sum_i\max(1,b_i)>\lfloor127/(a+1)\rfloor\) vanishes.
For each other choice, summing the products of powers over
increasing positions gives an integer-valued polynomial of
degree at most \(\sum_i(b_i+1)\le D\), by repeated discrete
summation. This includes the empty choice.

Interpolate from \(D+1\) consecutive values using finite differences.
For the falling factorial coefficient of order \(b\), the
denominator is \(b!\). Pad every coefficient with
\(2^{\nu_2(D!)}\), divide out the powers of two explicitly,
invert the odd denominators and evaluate by nested multiplication
at the padded precision. Remove the common padding once at the end.

The run used \(a=7\) and verified the entire prefix again with
\(a=4\), changing the degrees from 30 to 50 and the number of
residue classes from 128 to 16. At \(27\le j\le41\) the script
also used direct exact binomial integers with an extra 50 bits
in the upper argument. All comparisons passed.

## Summing the column

The weight of a full four-dimensional box factors as a product
of four ordinary sums. To cover a prefix of the row indices,
sum complete boxes for the highest digit and recurse on the
one remaining partial box. At most four levels are needed.
Multiply the total weight by \(P\) and add the 973 corrections
\((V_j(P)-P)w_j\). With the fixed test seed 2026121813 the
contribution was

~~~text
d5879c0d4ab2eb271b835503d7962caa
~~~

The SHA-256 of all entries at \(27\le j<4085\), each 16 bytes
little-endian in increasing order, was

~~~text
b48667082f6673b5dd4b3f526963a6862f9212c98c9269ab674580a4e076fc94
~~~

## Scale and replay

With the earlier heuristic mean 1.78825 and independent uniform
prime chances across 12,824,928 survivors, direct testing would
still need about 4,971,096 tries for a 50% chance. At 2,300,000
T4 seconds per try, an independent verification and 1,000 seconds
setup, the estimate is 362,555 T4-years for this family. The
[earlier Mersenne estimate](proth_eta_band34.md) was 110,663
T4-years under its own assumptions. A screen with only one
final test and its verification would get about 2.10 seconds
per candidate on one T4. The single known-column CPU timing
does not measure a complete screening calculation.

The run through the second polynomial check used 2.443 internal
CPU seconds. Including the three extra bands on this label and
rebuilding the whole mask took 21.175 internal CPU seconds,
23.57 elapsed and 519,012,352 peak resident bytes on one
low-priority CPU thread. Exploratory factor selection and checks
were additional. No GPU or Colab use. Omit the final flag for
the column and three additional bands alone.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B proth_cm58wrapcolumn.py --mask
~~~
