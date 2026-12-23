# All Proth positions in one binary pole

The [middle digit](grid_return_middle.md) can be read from a single
rational product before separating the candidate streams. One pole
order gives the first prime index. With interleaving, its leading
coefficients give the entire prime mask, including multiple hits.
The tested implementation still needs a long orbit.

On the saved 10,188,143-position screen, with the [30 additional
exclusions](grid_return_spectrum.md), the first **419,180,658**
middle digits of the shifted streams agree. At digit 419,180,659
only \(d=7\) changes relative to the reference. That label has no
prime divisor below 8,388,608. It remains unresolved in this test.
The prefix is shared because the fractions nearly coincide. Agreement
alone offers no evidence for selecting a prime. [Replay](grid_return_collect.py)

## How to combine the streams first

Write \(D=2^m,\ m=332192810,\ n_d=1+Dd,\ M=D/2\). For any subset of
the [product grid](grid_return_supply.md) use distinct tags i from zero
through \(N-1\), where \(N=3\cdot2^{24}\). Work over the field of two
elements and impose \(\epsilon^2=0\). Define
\[
 P=\prod_i(1+z^{n_i}+\epsilon(1+X)^i),\qquad
 Q(X,z)=\frac{z^D}{1+z^D}\frac{[\epsilon]P}{P|_{\epsilon=0}}.
\]
The coefficient of \(\epsilon\) is taken after multiplication.
For \(b=1\) or \(B=2^{26}\), set
\[
 G_b(X)=\sum_{j\ge0}X^{bj}
   \left([z^{3^j}]Q+[z^{3^{j+1}}]Q\right).
\]
Then at \(X=1+Y\) the following hold.

* If any prime is present, the pole of \(G_1\) has order
  \(M-i_*\) where \(i_*\) is the smallest prime tag. Without primes
  the pole order, taking zero at a regular point, is at most \(M/2\).
* For \(b=B\) the complete answer is
  \[
   Y^{BM}G_B(1+Y)=\sum_{i:\ n_i\ {\rm prime}}Y^i\pmod{Y^B}.
  \]
  Thus there is no cap on the number of hits. Any selected prefix of
  tags needs only the corresponding leading coefficients.

To see this, let \(a_j(u)\) be one if digit \(j+1\) of u in base
three is one, zero otherwise. Modulo two this is the sum of the
floors of \(3^{j+1}u\) and \(3^ju\). The rational identity
\[
 \sum_{k\ge0}\left(\lfloor kd/n_d\rfloor+\lfloor k/D\rfloor\right)z^k
  = \frac{z^D}{(1+z^D)(1+z^{n_d})}
\]
holds in characteristic two. The floor for \(d/n_d\) increases at
indices \(hD+1\) for \(1\le h\le d\), repeated every \(n_d\) indices.
The other floor increases at positive multiples of D. Summing those
two geometric series and dividing by \(1+z\) gives the formula.
Expansion of P therefore gives
\[
 G_b(X)=\sum_i (1+X)^i A_i(X^b),\qquad
 A_i(T)=\sum_{j\ge0}(a_j(d_i/n_i)+a_j(1/D))T^j.
\]

At a prime, the order L of 3 modulo n has two-part D. The numerator
d is a unit. At time \(L/2\) its residue has become \(n-d\), reversing
the parity. Each middle digit changes the parity, so the mask has
an odd sum in the first half-period. The second half is identical,
by complementation of trits. The generating function for this mask
has denominator \(1+T^{L/2}\) with a zero of order M at one, and a
numerator odd at one. At a composite the order has two-part at most
\(2^{110731054}\) by the [order bound](grid_return_cycle.md).
The reference \(1/D\) has period \(2^{m-2}\) by lifting the exponent.
It cannot cancel a prime pole. Thus \(Y^M A_i(1+Y)\) is regular
with constant term the prime flag. For \(b=1\) the tag shifts the
pole order down by i. Since \(N<M/2\), the first prime has a unique
largest pole. For \(b=B\) the identity \((1+Y)^B=1+Y^B\) spaces all
higher terms at least B apart, giving the mask formula.

## Product structure and tag order

For each choice of a power \(5^a\), \(0\le a\le2\), and a subset of
the 24 ordered blocks other than 5 and 11, use
\(i=a+3\sum_j e_j2^j\), with \(e_j\) the inclusion bit. Include 11
exactly when needed to make the product 1 modulo three. This covers
all unscreened labels once. The replay checks the two sorted axes
separately. These tags differ from the saved mask ordinals.

For the full unscreened product, P has a 26-stage symbolic description.
Start with \(P_+=1+zy+\epsilon,\ P_-=1\), grouping products by residue
\(\pm1\) modulo three. When adding block q with tag stride c take
\[
 P'_s=\prod_a P_{s q^a\bmod3}
            (z,y^{q^a},\epsilon(1+X)^{ca}).
\]
Use \(a=0,1,2\) at 5 and \(a=0,1\) elsewhere. The strides are one
at 5, zero at 11 and \(3\cdot2^j\) for the other blocks. Finally
substitute \(y=z^D\) in the positive group. The number of stages
counts variable substitutions. Expanding the product is expensive.
One can use the unscreened grid for the prime mask since the known
exclusions contribute zero at the target.

## The common prefix on the screened grid

The only surviving multiplier below 325 in the [historical screen](grid_return_control.bits)
is 7 at sorted row 1, column 0, tag 3. The replay also checked the
30 later exclusions and trial division of this label through \(2^{23}-1\).
The following applies to any further subset containing this label.

Set \(J=419180657,\ f=\{3^J/D\},\ s=3^J/D^2\). Two 16-bit slices
of the same integer gave
\[
 \lfloor2^{16}f\rfloor=63002,\qquad
 \lfloor2^{16}s\rfloor=339407.
\]
For each d, the difference from the reference after multiplying by
\(3^J\) is \(s/(d+1/D)\), since
\(d/n_d=1/D-1/(Dn_d)\). Subtract that difference from f. The result
is between \(1/9\) and \(2/9\) for \(d=7\), and between \(8/9\)
and 1 for \(d\ge325\). Thus all integer parts agree through J digits,
and the next two trits are 01 at 7 and 22 elsewhere, including the
reference. The middle-digit masks first differ at \(J+2\).
In \(G_B\) this gives **28,130,737,769,152,512** initial zero bits
followed by the four ones of \((1+X)^3\).

## Checks and cost

The replay forms the product for each reduced group, computes the
first coefficients of Q by series division, and advances the state
\(z^{3^j}\) by cubing modulo the reversed denominator. For a proper
rational series this power remainder gives the linear combination of
initial coefficients at the requested index, by the denominator
recurrence. The state returns because all roots of the denominator
have order prime to three, and their multiplicities are covered by
a power of two. No individual primality flags are needed in this
calculation. Separate long division verified every pooled word. FLINT
and individual Proth tests checked all prime positions.

| m | Labels in order | State period | Mask as integer | First index |
|---:|---|---:|---:|---:|
| 4 | 17, 113 | 112 | 3 | 0 |
| 4 | 17, 209 | 720 | 1 | 0 |
| 4 | 209, 17, 113 | 5,040 | 6 | 1 |
| 6 | 65, 449 | 1,344 | 2 | 1 |
| 6 | 65, 833 | 672 | 0 | — |

The shortest run took 5.95 ms versus 0.29 microseconds for the two
direct tests, averaged over 100 direct calls. On the prize grid even
a linear recurrence tailored to the whole \(G_1\) sequence would
need order at least \(M-N+1\) if any prime exists, by its pole order.
An implicit evaluation of just that pole remains open.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_return_collect.py
~~~
