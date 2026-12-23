# Independent audit of perfect powers in the negative Pell equation

## Protocol before testing, December 21, 2026

Audit the [fundamental-unit conjecture](gfn_theta_unit.md).
Use continued fractions of the **actual squarefree kernel**,
independent of inversion of the odd-power polynomial. For
even \(2\le B\le128,16,4,2\) at \(k=4,8,16,32\)
respectively, determine the squarefree kernel of
\(B^{2k}+1\) exactly, and find the first positive norm
minus one solution in its quadratic field. Reserve the last
two exponents for transfer. Require the first coordinate
to equal \(B^k\), with examples beyond the original width
bound, examples where the earlier height argument fails,
and at least one nontrivial square divisor. Reject on any
failed equality.

As a reverse control, scan every squarefree
\(1<q\le4097,\ q\equiv1\bmod8\) by continued fractions
through numerator \(2^{128}\). Test all negative solutions
for fourth-power first coordinates, and require actual
proper powers including \(268+65\sqrt{17}\). Require the
elementary descent removing exponent three to agree with
every primitive Pythagorean parametrization through outer
parameter 128. No target labels, no GPU or cloud, and at
most .75 local CPU seconds.

The strengthened prediction is that a proper power with
\(X=B^k,\ k=2^s,\ s\ge2,\ h=\nu_2(B)\ge1\) requires
\[
           B/2^h\ \ge\ 5(2^{2kh+2-s}-1).
\]
The proof will use an additional two binary digits of the
coefficient congruence and exclude exponent three by descent.

## Statement in the full quadratic field

Let \(B\ge2\) be even, \(k=2^s\) with \(s\ge2\),
\(h=\nu_2(B)\) and \(X=B^k\). Suppose
\[
                 X^2-qY^2=-1,\qquad q,Y\in\mathbb Z_{>0}.
\]
If \(X+Y\sqrt q\) is a proper power of the fundamental
unit greater than one in the displayed real embedding, then
\[
                \boxed{\ B/2^h\ge5(2^{2kh+2-s}-1)\ } .
\]
Thus the original range \(B\le2^{2k-s-1}\) is covered.
For \(k=4\) the strengthened condition proves fundamentality
for every even \(B<2550\), with a still larger range when
four divides B. For negative Y apply the result to its
absolute value.

No extra assumption about integral coordinates of the
fundamental unit is required. Write \(q=r c^2\) with r
squarefree. Since \(X^2+1\) is a nonsquare that is one
modulo eight, \(r>1,\ r\equiv1\bmod8\), and \(cY\) is
odd. In \(\mathbb Q(\sqrt r)\) a unit with odd numerators
over two would require \(a^2-rb^2=\pm4\), impossible
modulo eight. All units therefore have integral coordinates
over \(\sqrt r\), even if they would not over \(\sqrt q\).

## Two extra bits and a separate obstruction at three

The existence of a negative-norm unit forces the positive
generator of the unit group modulo signs to have norm minus
one. Its exponent in the proposed proper power is odd.
Choose an odd prime divisor p of that exponent, and write
\[
       X+Y\sqrt q=(A+C\sqrt r)^p,\qquad C^2r=A^2+1
\]
with positive integral A and C. The odd-binomial formula
gives \(X=A f_p(A^2)>A^p\) and \(f_p(A^2)>p\), where
\[
 f_p(z)=\sum_{j\ {\rm odd}}\binom pj z^{(j-1)/2}
                  (1+z)^{(p-j)/2}
       =p+\frac{p(p^2-1)}6 z+z^2g(z)
\]
with g integral. A is even by the norm identity modulo four,
so the factor \(f_p(A^2)\) is odd and \(\nu_2(A)=kh\).
The linear coefficient is divisible by four for every
odd p, and \(4A^2\mid A^4\). Consequently
\[
                f_p(A^2)\equiv p\bmod 4A^2 .
\]

If \(p\nmid A\), the factors are coprime, so each is a
kth power. Every odd kth power is one modulo \(4k\), hence
\(p\equiv1\bmod 4k\). From \(X>A^p\) and \(A\ge2^{kh}\)
we get \(B/2^h>2^{(p-1)h}\ge2^{4kh}\), already larger
than the claimed bound.

If \(p\mid A\), the congruence gives \(\nu_p(f_p(A^2))=1\).
No other prime divides both factors. Unique factorization
in the rational integers now gives
\[
      A=p^{k-1}a^k,\quad f_p(A^2)=pt^k,\quad B=pat,
      \qquad \nu_2(a)=h,\quad t>1\text{ odd}.
\]
Thus \(2^{2kh+2}\mid t^k-1\). By lifting the exponent,
\[
 \nu_2(t^k-1)=\nu_2(t-1)+\nu_2(t+1)+s-1 .
\]
Exactly one of the first two valuations is one. Therefore
\(t\ge2^{2kh+2-s}-1\). To obtain the proposed factor five
it remains to rule out \(p=3\).

For three the polynomial gives
\[
          t^k-1=4A^2/3=3(2A/3)^2 .
\]
Take \(u=t^{k/2}\), a square since \(4\mid k\). The right
triangle with legs \(u^2-1,2u\) has positive area
\(u(u^2-1)\), three times an integer square. This is
impossible by the following descent.

### No integral right triangle of area three times a square

Choose such a triangle of least hypotenuse. It is primitive,
since removing a common factor divides the area by a square
and an integer of the form three times a rational square is
three times an integer square. In the usual primitive
parametrization with \(m>n>0\) coprime of opposite parity,
the area is
\[
                   mn(m+n)(m-n).
\]
These four factors are pairwise coprime. Exactly one is
three times a square, the others squares. The even parameter
is divisible by four.

If m is even, the two odd factors \(m\pm n\) have opposite
classes modulo four, so one must be exceptional. Hence n
is an odd square and m is an even square. Modulo eight,
\(m+n\) and \(m-n\) are then either \(1,7\) or \(5,3\).
Neither pair consists of an odd square and three times an
odd square.

If m is odd, the three odd factors \(m,m+n,m-n\) agree
modulo four, so all are squares. Write
\(m=a^2,\ n=3b^2,\ m+n=c^2,\ m-n=d^2\), with b even.
Now \((c+d)/2,(c-d)/2\) are positive integral legs with
hypotenuse a and area
\((c^2-d^2)/8=3(b/2)^2\). This contradicts minimality
since \(a<m^2+n^2\). The descent excludes p equal to three,
completing the strengthened bound.

## Independent checks and scope

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_theta_unit_audit.py
~~~

The [checker](gfn_theta_unit_audit.py) uses the fact that
each prime divisor of \(B^{2k}+1\) sees B at order \(4k\).
It removes progression divisors in increasing order until
the next possible divisor cubed exceeds the remaining
integer. Every divisor removed is prime since all smaller
prime divisors have already been exhausted. The residual
has at most two prime factors with multiplicity. Testing
if it is a square therefore recovers the exact kernel.
Every positive negative-Pell solution is a convergent of
\(\sqrt r\), since the approximation error is below
\(1/(2(cY)^2)\) and the two coordinates are coprime.
This checks the least solution independently of the
polynomial used above.

All 75 forward cases gave the first solution. Of these,
48 were above the original width bound and 40 failed the
strict old height condition. The nontrivial square part
occurred at \(B=40,\ k=4\), with
\[
          40^8+1=22676816609\cdot17^2 .
\]
Using the actual kernel gave denominator 17 at the first
negative convergent. In the reverse scan, 412 fields gave
540 negative solutions within the cap, including 359
proper powers. The sole fourth-power coordinate was
fundamental. The first two solutions at 17 were
\((4,1),(268,65)\). All 3,358 primitive triangle controls
agreed with the descent.

One low-priority Apple M4 run used .04 CPU and .05 elapsed
seconds, peak RSS 16,760,832 bytes. This independently
confirms the original statement and adds an elementary
strengthening for review. It supplies no prime labels or
new fast aggregate evaluator. Credit 0% saved, 1.0000×
against the [matched rectangle model](gfn_rectangle.md#matched-cost-results)
of 124,636.58 T4-years including deterministic proof and
independent replay. The immediate application is a regulator
lower bound using the entire \(X\), even when the base has
low two-adic valuation. Any further price change requires
a screen or evaluator exploiting that bound.
