# More than \(2^{63}\) gated pairs from one label

At label **174,762**, a family of pairwise coprime factors gives
**9,227,086,736,889,216,463** distinct pairs in the
[histogram tail](proth_eta_histogram.md) with \(3T<a<2^{5170}\).
The [Pfaffian result](proth_eta_pfaffian.md) applies to this entire
width. The contribution to the parity tables is a single toggle
of that label, already supplied by the
[smooth products](proth_eta_products.md).

The label is a known composite. The [replay](proth_eta_bundle.py)
uses short modular powers, explicit subset counts for the small
prefix and a dynamic program for the larger factors.

## A primary product with 59 independent factors

Set \(m=332192807,\ W=2^m,\ T=2^{26},\ L=3T\).
For \(t=174762\), \(h=2+3t=2^{19}\) and
\[
 n=1+Wh=1+2^{2D},\qquad D=3^4\cdot7\cdot197\cdot1487=166096413.
\]

Begin with the 50 fixed integers listed as `CORE` and `LARGER` in the
replay. The first 37 are primes below \(2^{28}\) whose product
\(C\) has 637 bits. The script checks primality by trial division
and verifies that each occurs to exponent one in \(n\).
The independent smooth sieve counted exactly \(2^{37}\) divisors
on this label, which proves that these comprise its entire smooth
part. The next 13 integers are above \(2^{28}\).

The starting factors were found by testing \(4dj+1\) for \(d\mid D\)
and small \(j\), and by trial factoring components of \(2^{2d}+1\).
The check needs only the given integers. For any odd divisor \(d\)
of \(D\),
\[
 F_d^\pm=2^d\pm 2^{(d+1)/2}+1,\qquad
 F_d^- F_d^+=2^{2d}+1\mid n .
\]
For each \(d\) in the following list, process the minus sign first,
then the plus sign.
\[
 189,\ 197,\ 567,\ 591,\ 1379,\ 1487,\ 1773,\ 4137,\ 4461,\ 5319 .
\]
Repeatedly divide by the gcd with the product of all previous
integers until the gcd is 1. Append the remainder \(R_d^\pm\).
All 20 exceed 1. Direct modular powering verifies that each of
the resulting **70 integers** divides \(n\), and successive gcds
certify pairwise coprimality. Some of the larger factors can be
composite. Coprimality makes all their subset products distinct.

The primary product is the product of the 59 smallest integers,
equivalently
\[
 P=C\left(\prod_{q\in\mathrm{LARGER}}q\right)
 \left(\prod_{d\in\{189,197,567,591\}}R_d^-R_d^+\right)R_{1379}^+ .
\]
Its bit length is 4,171. The SHA-256 of its minimal unsigned
little-endian representation is
`fa816510d57f0db04316a8a648d61582cd0c47243958966c0f601585d9f1b998`.
The script also checks \(2^{2D}=-1\bmod P\) directly.

There are **561** subset products below \(L\), including 1.
Generate them from the 37 small primes by keeping only partial
products below \(L\). The largest is 200,271,565. A factor above
\(2^{28}\) cannot occur in this prefix. As all factors are odd,
equality at \(L\) is impossible. Thus the primary product gives
\(2^{59}-561=576460752303422927\) nonempty subset products in the
tail.

## Extending the family within 5,170 bits

Retain the 37 small primes as a common set. Each of the other
33 factors \(q\) is optional. Assign it weight
\(w(q)=\operatorname{bitlength}(q^2)\), and keep any subset \(U\)
of optional factors with
\[
 \sum_{q\in U}w(q)\le
 2\cdot5170-\operatorname{bitlength}(C^2)=9066.
\]
Then \((C\prod_{q\in U}q)^2<2^{10340}\).
Every subset of the small primes is allowed within this group.
The weight of the 22 optional factors in \(P\) is 7,077, so this
family includes every primary subset. The weight threshold is
sufficient and may omit other products fitting the width.

The coefficient sum through degree 9,066 of
\(\prod_q(1+X^{w(q)})\) over the integers is **67,135,892**.
The replay obtains this by descending updates and independently
by splitting the optional factors into sets of 16 and 17 and
counting pairs of subset sums. The empty optional set is included.

| Nested family | Tail pairs after the prefix | Parity |
|---|---:|---:|
| 37 smooth primes | 137,438,952,911 | Odd |
| 59 factors in \(P\) | 576,460,752,303,422,927 | Odd |
| Weight-bounded groups | 9,227,086,736,889,216,463 | Odd |
| All 70 factors without the width cap | 1,180,591,620,717,411,302,863 | Odd |

The third row equals \(67135892\cdot2^{37}-561\).
The last row equals \(2^{70}-561\) and has a product of bit length
28,271. In every row \(a>L\) and \(b=n/a>2^{m-28271}\), so
\(a<b,\ b>2^{166096418}\) and \(b<W\). The modular inverse,
orientation, residue and product cutoffs all hold.

## Combining with the existing rows

Only the empty optional group overlaps the smooth count. Every
nonempty optional group contributes \(2^{37}\) pairs and has
zero parity. The third row therefore adds exactly
**9,227,086,599,450,263,552** pairs beyond the smooth count.
The other labels from the archived larger-prime bands passed the
original trial mask. Here \(5\mid n\), which excludes the label
from those archives.

Using the histogram packing convention, the tail contribution of
each nested family is
`1404808000010000040000010000000800002000000000000400000001000000`.
The increment to the existing packed rows is 32 zero bytes.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_eta_bundle.py
~~~
