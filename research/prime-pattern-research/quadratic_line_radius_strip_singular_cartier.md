# A coefficient recursion on adjacent ternary ratios

## Protocol · 2026-12-19

Independently reproduce the [reverse-cone counts](quadratic_line_radius_strip_singular_reverse.md)
by direct binary sections on the series, without the
Lucas path recurrence. Use nonnegative powers of
adjacent ratios \(r_i=\phi_{3^i}/\phi_{3^{i-1}}\).
Predict simple bounded exponent updates and compact
parity states for fixed short depth. Require agreement
on all eight exact support counts through depth four.
Feed both exponents to the recursion and compare
directly with small complete-row answers for ordinary
single-pole centers, including nontrivial powers.
Count the representations needed after the first
bits before scaling to the full depth. Use one low
priority thread, no production precision or large powers.

## Exact sections with two input exponents

Use \(y_i=\phi_{3^i}(X)\), \(y_0=X\), and
\(r_i=y_i/y_{i-1}\). Each \(r_i\) has positive even
order and involves only even powers of \(X\). The
[quartic equation](quadratic_line_radius_strip_singular_section.md)
implies
\[
                 r_i^{1/2}=y_{i-1}(1+r_i^2).
\]
Indeed \(y_{i-1}^4(1+r_i)^4=y_{i-1}^2r_i\).
Write \(S_c(\sum f_jX^j)=\sum f_{2j+c}X^j\)
for \(c=0,1\). Start with the unit polynomial.
To read one low bit \(c\) of the target degree \(a\)
and one low bit \(e\) of the exponent \(b\) in
\([X^a]y_h^b\), multiply the current polynomial by
\(y_h^e\), then apply \(S_c\). Higher bits of the
exponent enter later since \(S_c(PQ^2)=S_c(P)Q\).

Represent a monomial as \(X^{u_0}\prod_{i=1}^h r_i^{u_i}\).
Multiplication by \(y_h^e\) adds \(e\) to every
exponent. Use \(v_i=u_i+e,\ \epsilon_i=v_i\bmod2\).
The section vanishes unless \(v_0=c\bmod2\).
When it survives, put
\[
 d_j=\lfloor v_j/2\rfloor+\sum_{i>j}\epsilon_i
              \quad(0\le j\le h).
\]
The output is exactly
\[
           X^{d_0}\prod_{i=1}^h r_i^{d_i}
                       \prod_{i:\ 1\le i\le h,\ \epsilon_i=1}
                                      (1+r_i^2).
\]
Every odd power uses the square-root formula once.
This proves the update without any representation
by paths. Cancel identical formal monomials modulo
two. The ratios have algebraic relations, so additional
cancellations between distinct monomials may exist.
On exhausting the target degree, a remaining positive
exponent gives zero. Otherwise take the parity of the
zero exponent vector, since every variable has
positive order.

For each fixed \(h\) all powers are bounded by
\(u_j\le 2(h-j)+5\), preserved since the update
takes at most \(\lfloor(u_j+1)/2\rfloor+h-j+2\).
The formal span is finite at fixed depth even if
the input exponents are arbitrarily long. From the
first bit of the main query, \(a=L-5\) and \(b=M+1\)
are both odd. Its output has a product representation
with \(h\) binomials but **\(2^h\)** distinct formal
monomials when expanded. Therefore direct expansion
is already prohibitive at \(h=209590315\).
At the next bit the added twos do not influence
any parity. Once halved they do influence the next
set of suffix sums. A compact approach needs to
propagate those dependences without expansion.

## Counting without listing

For one initial factor \(y_h\), start with every power
equal to one, with no further exponent bits. To count
nonzero coefficients through degree \(T\), take the
two child states and sum their counts through degrees
\(\lfloor T/2\rfloor,\lfloor(T-1)/2\rfloor\).
Cache by state and bound, using the constant term
at \(T=0\). The [independent replay](quadratic_line_radius_strip_singular_cartier.py)
agreed with the [signed carry calculation](quadratic_line_radius_strip_singular_reverse.md)
on both extrema at every depth.

| \(h\) | Minimum support | Maximum support | Monomials expanded | Distinct states split |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 20 | 20 | 5 | 5 |
| 2 | 18,646,985 | 18,654,200 | 26 | 14 |
| 3 | 14,268,080,772 | 14,268,315,684 | 159 | 61 |
| 4 | 584,886,310,443 | 584,889,070,838 | 894 | 2,075 |

The final two columns count distinct cached inputs
over both production endpoint calculations at a given
depth. The same two-input rule recovered all ten direct
odd-square answers, four positive, at \(h=1,3,5\)
with \(256\mid A,\ A=1\bmod9,\ A\le9000\) and
\(J<256\). The largest input exponent \(M+1\) in
that test used 14 bits.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_cartier.py
~~~

One M4 run took .47 CPU seconds and .49 elapsed
seconds with 83,968,000 bytes peak RSS. It formed
no large powers and used no GPU, cloud or training.
The [one-pole budget](quadratic_line_radius_strip_singular_port.md)
still requires the entire contraction inside the price
per answer. A support count by itself gives no
measured improvement in discovery odds.

