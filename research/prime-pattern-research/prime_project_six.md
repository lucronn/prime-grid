# Six addresses in the permuted cubic decoder

## Conditioning and the four-address bound

Use the [secondary-screen protocol](prime_project_sieve.md).
Fix the entire grid, the prime marks and the actual survivor
set \(\mathcal S\), with \(Y=|\mathcal S|\). In particular
these may be dependent. Let \(q=2^{23}\). Independently
draw a uniform invertible binary affine map \(g:e\mapsto x\)
and a uniform binary \(t\)-space \(V\) in \(\mathbb F_q\).
Assign the tag
\[
               (u,\pi(u^3)),\qquad u=x^3,\quad \ker\pi=V .
\]
Condition on the images of the two true indices under \(g\).
If either image is zero, singleton priority already succeeds
on the other, as in the [zero convention](prime_project_dimension.md).
Otherwise let \(A\) be their unordered pair of images and
\(s\ne0\) their sum **after cubing**.

The \(q/2\) unordered pairs \(\{x,y\}\) with \(x^3+y^3=s\)
partition the field because cubing is bijective. Their
differences \(x+y\) are all distinct. Indeed for any
fixed \(d\ne0\),
\[
             x^3+(x+d)^3=dx^2+d^2x+d^3
\]
has at most two roots at the specified value, swapped
by \(x\mapsto x+d\). Thus two distinct pairs have four
distinct points with nonzero XOR. These four points
are affinely independent over the binary field.

For any fixed other pair \(B\), order its two endpoints
by a rule depending only on their field values.
Conditional on the two true images, their inverse images
are uniform over the \((q-2)(q-4)\) ordered completions
of the two true indices to an affine independent tuple.
Indeed each such map on the tuple extends to the same
number of affine bijections, by extending difference
vectors to an ordered basis. At most
\((Y-2)(Y-3)\) of the completions use two additional
survivors. Put
\[
 W_2=\min\left(1,\frac{(Y-2)_2}{(q-2)(q-4)}\right),\qquad
 W_4=\min\left(W_2,\frac{(Y-2)_4}{(q-2)(q-4)(q-8)(q-16)}\right)
\]
where \((a)_j\) denotes the falling factorial. The second
expression is used for \(q\ge32\). For smaller toy fields
put \(W_4=W_2\). The same argument bounds four additional
survivors by \(W_4\) whenever the six field points are
affinely independent. These statements hold with the
projection additionally fixed, provided the field pairs
are specified without consulting the rest of \(g^{-1}\).

## At most nine exceptional third pairs

Fix \(A\) and a second pair \(B\) of the partition.
Let \(C\) range over the other pairs. Six distinct binary
points are affinely dependent exactly when a nonempty
even subset has XOR zero. Two points cannot do this.
The following list exhausts the possibilities.

* Four points cannot be two whole pairs, by the
  distinct-difference property.
* A full \(A\) and one endpoint of \(B\) determine the
  required endpoint of \(C\). The partition then determines
  \(C\), giving at most two choices. A full \(B\) gives
  at most two more.
* A full \(C\) and one endpoint from each of \(A,B\)
  prescribe the difference of \(C\), giving at most
  four choices by the same distinct-difference property.
* All six prescribe the difference of \(C\) as the XOR
  of the first two differences, giving at most one choice.

Thus at most nine values of \(C\) are exceptional for
each \(B\). This is an upper bound allowing overlaps.
Charge each exception by \(W_2\), since both endpoints
of \(B\) must still survive. The argument gives a
uniform bound for every fixed initial pair, including
any special values of its cubic sum.

## Second factorial moment on the actual quotient

Put \(H_s=\ker(z\mapsto\operatorname{Tr}(z/s^3))\),
\(N=q/2-1,\ M=N-1\). For each alternative pair subtract
the true pair's unprojected second sum. By the [cubic
identity](prime_project_dimension.md) these differences
are precisely the \(N\) nonzero elements of \(H_s\).
One difference represents the formal pair through zero,
handled as a singleton. Let \(h\) count the other
colliding false pairs with both endpoints surviving.

Condition on \(r=\dim(V\cap H_s)\) and put \(m=2^r-1\).
Given \(r\) the intersection is a uniform \(r\)-space
in \(H_s\), by invariance under every invertible linear
map of the hyperplane extended to the whole space.
It contains each specified nonzero element with
probability \(m/N\), and two distinct elements with
probability \((m)_2/(N)_2\), since distinct nonzero
binary vectors are independent. This randomization is
independent of the unspecified part of \(g^{-1}\).
Consequently, with \(J=\min\{\binom M2,9M/2\}\),
\[
 \begin{aligned}
  \mathbb E[h\mid r]&\le (m/N) M W_2,\\
  \mathbb E[\tbinom h2\mid r]&\le
   \frac{(m)_2}{(N)_2}
      \left\{\binom M2 W_4+J(W_2-W_4)\right\}\\
      &\le \binom m2
       \left\{W_4+\min(1,9/(N-1))(W_2-W_4)\right\}.
 \end{aligned}
\]
Indeed the number of exceptional **unordered** pairs of
competitors is at most \(9M/2\) by the preceding count.
The second moment therefore costs approximately the
fourth power of the survivor fraction plus an explicit
exceptional contribution. At the physical size
\(9/(N-1)<2.15\cdot10^{-6}\).

Charge a possible colliding singleton by at most \(m/N\)
separately. The more precise factor is
\((m/N)(Y-2)/(q-2)\) since the singleton inverse image
is uniform on the remaining indices. The two possible
dimensions are \(r=t\) with probability
\((q/2^t-1)/(q-1)\) and \(r=t-1\) otherwise, by counting
ordered bases or dual hyperplanes. One can instead
omit conditioning on \(r\) by replacing the one- and
two-direction inclusion probabilities by
\((2^t-1)/(q-1)\) and \((2^t-1)_2/(q-1)_2\) respectively.

For \(T\) proof attempts and random order the loss in
the absence of singleton competition is
\((h+1-T)_+/(h+1)\). Any upper polynomial on the
integers \(0,\ldots,m\) with nonnegative coefficients
on \(h,\binom h2\) can now be averaged using the two
bounds. For example at \(T=2\) the loss is at most
\(\binom h2/3\). These bounds precede the physical
success, proof-budget and execution debits. They use
uniform random subspaces, so a different projection
law needs its own joint inclusion probabilities.
