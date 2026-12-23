# A single lifted coefficient for the signed ternary test

On the [two-exponent grid](grid_parallel_pelldiskmiddenserectangle.md)
the 34,940,628 signed trits can be replaced by **one signed sum**
modulo \(3^{34940628}\). This needs 55,379,586 bits. Two Jacobi
products and their first derivatives suffice at that precision.
The original count screen still applies.

On 280 small inputs the lifted decision agreed with FLINT. After
enumerating the representations the signed part took 17 µs against
46 µs for the individual digits. The cost of obtaining those
representations or the product coefficient still dominates. The
first trit alone already requires width above \(2^{1768999}\)
for a digit recurrence over a full intermediate section.

[Replay](grid_parallel_pelldiskmiddenserectthird.py) ·
[Original signed trits](grid_parallel_pelldiskmiddenserecttrit.md) ·
[Binary section bound](grid_parallel_pelldiskmiddenserectmod4.md)

## Integer lift and characteristic-three version

For even \(t=\pm2\bmod5\) set \(n=1+3t^2\),
\(3^m\mid t,\ n<3^{6m+3}\). Write C for the number of positive
solutions of \(x^2+3y^2=n\), and set
\[
 \chi(0,1,2,3,4\bmod5)=(0,1,1,-1,-1),\qquad
 S=\sum_{x,y>0,\ x^2+3y^2=n}\chi(y)y.
\]
Then
\[
 \boxed{n\text{ prime}\quad\Longleftrightarrow\quad
 \gcd(C,6)=1 \ \text{and}\ S=0\bmod3^m.}
\]
For a prime the sole pair is \((1,t)\). For a composite passing the
count condition use the [signed pairing](grid_parallel_pelldiskmiddenserecttrit.md#signed-ternary-digits).
There is a unique prime p at odd exponent. Write its normalized
generator as \(a_p+b_p\sqrt{-3}\), and \(s=v_3(b_p)<m\).
In the sum over all normalized generators, equal to \(2S\), each
paired contribution is \(\chi(y_1)(y_1-y_2)\) with
\(3^s\mid y_1-y_2\). The difference of balanced trits at index s
is \((y_1-y_2)/3^s\bmod3\). Consequently
\[
 S/3^s=T_s\bmod3,\qquad v_3(S)=s
\]
by nonvanishing of that trit. Carry propagation can change higher
digits. The first nonzero digit suffices.

There is also a version entirely over the ternary field. Put
\(Q=3^m,\ B=(Q-1)/2\), and in \(\mathbb F_3[z]/z^Q\) form
\[
 F(z)=(1+z)^B\sum_{x,y>0,\ x^2+3y^2=n}
    \chi(y)\left((1+z)^y-(1+z)^{-y}\right).
\]
The exponents reduce modulo Q by Frobenius. The coefficient at
\(z^{3^j}\) in \((1+z)^u\) is digit j of u, since the expansion
is the product over digits of powers of \(1+z^{3^j}\). Adding B
gives the balanced digit plus one, whose constant part cancels.
Thus \([z^{3^j}]F=2T_j\). For the same paired generators the
difference of the two powers vanishes through degree \(3^s-1\).
The first nonzero degree of F is exactly \(3^s\). For a prime F
is zero. This explains which derivatives matter even when the
polynomial has many intervening coefficients.

## Two ordinary product derivatives

Set \(K=(t/2)^2,\ E(q)=\prod_{i\ge1}(1-q^i)\) and
\(\theta(q)=\sum_{u\in\mathbb Z}q^{u^2}\). The first factor for
\(x=|6r+1|\) is
\[
 A(q)=\sum_{r\in\mathbb Z}q^{r(3r+1)}
 =\frac{E(q^6)^2E(q^4)}{E(q^2)E(q^{12})}
 = E(q)^2\theta(q)\pmod3 .
\]
The product follows from Jacobi's triple product. For the last
equality cube by Frobenius and use
\(\theta(q)=E(q^2)^5/(E(q)^2 E(q^4)^2)\). Use the exact quotient
at higher precision.

For \(r=1,2\), let \(a_i=50i-25+10r,\ b_i=50i-25-10r\) and
\[
 \Phi_r(z)=z^{2r}q^{r^2}E(q^{50})
  \prod_{i\ge1}(1+z^{10}q^{a_i})(1+z^{-10}q^{b_i}) .
\]
This is \(\sum_{u=r\bmod5}z^{2u}q^{u^2}\) by the same triple
product. Each positive u prime to five appears once up to sign
in the two sums. The weight \(\chi(2u)\,2u\) is even under sign
change, and the characters of \(2r\) are \(1,-1\). It follows that
\[
 \boxed{S=[q^K]A(q)\big(\Phi_1(1)L_1-\Phi_2(1)L_2\big)},\qquad
 L_r=2r+10\sum_{i\ge1}
  \left(\frac{q^{a_i}}{1+q^{a_i}}-\frac{q^{b_i}}{1+q^{b_i}}\right).
\]
Indeed \(L_r\) is the logarithmic derivative in z at one.
All denominators in the q expansions are units even modulo \(3^m\).
The centered polynomial above uses the same products at \(z'=1+z\)
and \(1/z'\) in place of their derivatives. The count is
\([q^K]A(q)(\theta(q)-1)/2\) over the integers.

## A failed simplification using shifts

Keeping only the first nonzero trit of each ordinate would allow a
common series at successively scaled exponents. These levels are
\[
 W_j=\sum_{3^j\mid y}\chi(y)y/3^j\bmod3 .
\]
They all vanish at the following composite, even with the stronger
gate \(C=1\bmod6\):
\[
 t=10509311201292,\quad m=9,\quad
 1+3t^2=19^6\cdot7042845382719148153 .
\]
The large factor is prime. The seven positive ordinates come from
the seven allocations of the factors \(4\pm\sqrt{-3}\) above 19,
holding the large prime's orientation fixed. Here S is
\(-5660245203948\), the true trits are \(0,0,2,0,1,0,1,0,2\),
and \(W_0,\ldots,W_8\) are all zero. The example belongs to the
broader signed-test family. Its t includes primes beyond two and
three.

## A rank bound specific to the lowest trit

For \(v\ge0\) write \(f(v)=S(24v+1)\bmod3\), using the positive
norm sum to define S at any integer. On grid indices
\(v=2^{a-3}3^{b-1}\) this is \(T_0\). Order the factors 2 and 3 of
any such v arbitrarily. Take H to be the first cumulative product
reaching \(2^h\), with \(H=1\) for \(h=0\). Then take R to be the
first product of the next factors reaching \(2^{122s+4}\). Both
overshoot by factors below three. The matrix
\[
 f\big(H(j+Ri)\big),\qquad 0\le j<R,\quad0\le i<v/(HR)
\]
has the following rank bounds over \(\mathbb F_3\).

| h | s | Rank greater than |
|---:|---:|---:|
| 0 | 302,000 | \(2^{18421999}\) |
| 50,000,000 | 29,000 | \(2^{1768999}\) |

These bounds persist if entries are set to zero when the count
is not one modulo six, the norm is not 73 modulo 120, or a trial
prime through \(2^{40}\) divides it. A linear digit recurrence
serving every index of the section factors the matrix through its
state vector in either reading direction. The witnesses below use
indices outside the smooth grid, so the result leaves open a
specialized calculation at just those smooth indices.

Choose the primes
\[
 P=1100285613073=1048945^2+3\cdot4^2=73\bmod360,
 \qquad \ell=2^{61}-45=2\bmod3 .
\]
Use the \(\ell^s\) columns
\(j=15\sum_{k=0}^{s-1}c_k\ell^{2k+1}\), \(0\le c_k<\ell\).
These lie below R. Differences have odd valuation at \(\ell\)
below \(2s\). Write \(D=24HR\). For each column choose u with
\[
 Pu^6=1+24Hj\bmod D,\qquad
 u=0\bmod\ell^s,\qquad u=1\bmod5P.
\]
The required sixth-power residue is one modulo eight and nine.
Modulo powers of two the cubes permute the units and all residues
one modulo eight are squares. Modulo \(3^r\), for \(r\ge2\), the
cyclic unit group has order \(2\cdot3^{r-1}\). Its sixth powers
are all one modulo nine and number \(3^{r-2}\), giving equality
with that class. Fix one solution modulo \(L=5PD\ell^s\).
The [same inclusion-exclusion calculation](grid_parallel_pelldiskmiddenserectmod4.md#rank-after-arbitrary-zero-sections)
on \(2^{11000}\) successive representatives gives a u free of
primes through \(2^{40}\) in \([L,(2^{11000}+1)L)\).

At the row \(i=(Pu^6-1-24Hj)/D\), every other selected entry has
an odd valuation at the inert prime \(\ell\), so it has no
representations. The diagonal norm is \(Pu^6=73\bmod120\).
It has one copy of P and all other exponents are multiples of six.
An inert prime has a single allocation. A split prime of exponent
\(6e\) has \(6e+1\) choices, so \(C=1\bmod6\). Fix the orientation
of P. For any other split prime q the imaginary coordinate of
\(\alpha^{6e-k}\bar\alpha^k\) modulo three is \(-2k b_q\), where
\(\alpha=a_q+b_q\sqrt{-3}\) is normalized with \(a_q=1\bmod3\).
Conjugate allocations \(k,6e-k\) have equal signs in the signed
sum and opposite imaginary parts, by the
[modulo-five rule](grid_parallel_pelldiskmiddenserecttrit.md#signed-ternary-digits).
Their signed imaginary sum is zero. Their total sign over all k
is either \(6e+1\) or 1, up to an overall sign. All normalized real
coordinates are one modulo three. Multiplication thus adds the
imaginary coordinates modulo three, including zero from inert
factors. Only P's coordinate \(\pm4\) survives, times a unit.
Every diagonal entry is nonzero.

Finally \(L<2^{h+183s+59}\), hence
\(Pu^6<2^{41+6(h+183s+59+11001)}\). The exponents are 331,662,401
and 331,908,401. Adding D for the rest of the row fits below the
least index \(v>2^{332192808}\). The row is nonnegative by \(u\ge L\).
Bernoulli's inequality gives \(\ell^s>2^{61s-1}\).

## Replay

Both product derivatives together agreed with direct weights at
all 4,097 coefficients modulo 243. The first factor also matched
\(E(q)^2\theta(q)\) modulo three. Centered expansions on 280 small
inputs agreed with every signed digit and the lifted decision
found the same 51 primes as FLINT. The reduced rank check used
\(P=73,\ \ell=11,\ H=3,\ R=2187,\ s=1\). It enumerated the
diagonal generators and checked all off-diagonal inert valuations
of the eleven-by-eleven minor. The replay used 0.05 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectthird.py
~~~
