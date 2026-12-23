# Valuation sources of the all-ones Euler section

## Protocol · 2026-12-18

Set \(T=E^3,\ \Delta=qT(q^8),\ S=qE'/E\) in characteristic
two, and let \(U,V\) take even and odd sections. Test
\[
 U^R(qE^{27})=S T_R+
   \sum_{j=1}^{R-1}U^{R-1-j}(qT^4VT_j),\qquad
 T_j=U^jT=\sum_{m\in\mathbb Z}q^{2^{j+1}m^2+m}.
\]
For \(X=2^a\) take \(R=a-3\). The long low suffix is
all ones before the extra shift by \(q\).

* At \(a=5,7,9\) build the Euler powers directly from
  pentagonal numbers through \(X^2/8\). Check all
  coefficients at every prefix length \(1,\ldots,R\).
  Test the first source against \(U^2(q^2 E^{51})\) and
  check the formula after two more sections. Require a
  counterexample to global replacement by the Gaussian
  product, trying the unrelated index \(N=33\).
* At all odd heights 5 through 19 use every positive odd
  \(w\le\sqrt{X-2}\) and the actual labels
  \(N=(X-1)^2-Xw^2\). Predict an empty boundary and
  equality of the original positive count with the
  first source, even before reduction modulo two. Test
  the real-coordinate sign at \(g=(X-1,w)\) and the
  failure of ignoring content. For negative sign all
  sources after the first should be empty. For positive
  sign the later even and odd totals should coincide.
  Check all 65 radius toy batches and every nonempty
  restricted address class through 13 bits. Compare
  with separate direct positive point enumeration through
  \(a=13\). Reject any mismatch at a target label.
* Count all inputs to the resulting valuation sums,
  including lifts discarded by the endpoint. Use one
  low-priority local thread and small exact controls,
  no target powers, GPU, cloud or prediction labels.

## The first source suffices on every radius label

Take odd \(a\ge5,\ X=2^a,\ A=X-1\) and any positive
odd \(w\le\sqrt{X-2}\). Write \(N=A^2-Xw^2\).
For these labels the following equality holds in
characteristic two,
\[
 \boxed{\quad [q^{(N-9)/8}]\,E^{27}
              =[q^{(N-17)/8}]\,E^{51}.\quad}
\]
In fact the associated positive counts over the integers
coincide. This includes imprimitive input. If \(w=Lt u\)
on the [complete radius](quadratic_line_radius.md), put
\(I=(A^2-9-X(Lu)^2)/8\) and for any address subset
\(\mathcal C\) put \(T_{\mathcal C}(q)=
\sum_{c\in\mathcal C}q^{c(c+1)/2}\).
The corresponding whole-batch version is
\[
 [q^I]E^{27}T_{\mathcal C}(q^{X(Lu)^2})
  =[q^{I-1}]E^{51}T_{\mathcal C}(q^{X(Lu)^2}).
\]
Indeed each retained address \(c\) gives the same termwise
identity with \(t=2c+1\). This includes all thirteen
successive restrictions of the [parity plan](quadratic_line_radius_moments.md).
As unrestricted series the two shifted products differ
already at \(N=33\), where \(33=5^2+8\) but there is no
positive representation by \(x^2+16z^2\).

## A formula for every low prefix

Over the binary field Jacobi's identity gives
\[
 T=E^3=\sum_{i\ge0}q^{i(i+1)/2}
       =\sum_{m\in\mathbb Z}q^{2m^2+m},
 \qquad
 \Delta=qT(q^8)=\sum_{y>0,\ y\ {\rm odd}}q^{y^2}.
\]
For the bilateral identity take \(i=2m\) when \(m\ge0\)
and \(i=-2m-1\) otherwise. If \(\partial=q\,d/dq\),
\[
 S=\frac{\partial E}{E}
   =\sum_{d>0,\ d\ {\rm odd}}\frac{q^d}{1+q^d}
   =\sum_{i\ge0}\Delta^{2^i}
   =\sum_{y>0}(q^{y^2}+q^{2y^2}).
\]
The coefficient counts odd divisors, so it is one when
the odd part of the index is square. In particular
\(S^2+S=\Delta\), and \(TS=\partial T\) has only odd
powers.

Define \(U\sum b_iq^i=\sum b_{2i}q^i\) and
\(V\sum b_iq^i=\sum b_{2i+1}q^i\).
The rules \(U(FG)=(UF)(UG)+q(VF)(VG)\),
\(US=S\) and \(VS=T^4\) give
\[
 U(qE^{27})=U(T\Delta)=U(TS^2)=S T_1,\qquad
 U(ST_j)=S T_{j+1}+q T^4 VT_j.
\]
Here \(T_j=U^jT\) has the bilateral formula in the
protocol since \(v_2(2m^2+m)=v_2(m)\) for nonzero \(m\).
Induction proves the proposed formula for every \(R\ge1\).
Equivalently \(U^R(qE^{27})=qV^R(E^{27})\), so the same
calculation processes the original string of ones.
The third factor has only exponents divisible by \(X\).
It therefore passes through each \(U^r,\ r\le R=a-3\),
with its argument exponent divided by \(2^r\).

The first source can itself be recognized without an
addition table,
\[
 qT^4VT_1=U^2(T\Delta^2)=U^2(q^2 E^{51}).
\]
This uses \(U(T\Delta^2)=T_1\Delta\). The unabsorbed
remainder after two sections is exactly \(S T_2\).
In the first source the odd bilateral index \(2m+1\)
gives exponent \(8m^2+9m+3\) before multiplying by
\(T^4\). Only \(m=1\bmod4\) survives the next two
even sections, yielding
\[
 U^2(qT^4VT_1)=T(q)\sum_{k\in\mathbb Z}q^{32k^2+25k+5}.
\]
The following arithmetic explains the cancellation of
the remainder at the requested coefficient.

## Each source counts a prescribed valuation

Put \(n_w=(N-1)/X=X-2-w^2\). The \(j\)-th source
contributes at \(n_w\) after \(R-1-j\) even sections.
Before these sections it counts an odd integer \(m\)
of either sign and a positive odd \(y\) at
\[
 2^j m^2+(m+y^2)/2=2^{R-1-j}n_w.
\]
Multiplying by \(2^{j+4}\) and adding one gives
\[
      x^2+2^{j+3}y^2=N,\qquad x=1+2^{j+2}m .
\]
For \(0\le j<R\), \(v_2(x^2-1)=j+3\). Given a positive
first coordinate, take its unique sign congruent to one
modulo four. Then \(v_2(x-1)=j+2\), so every positive
point at that valuation is counted exactly once. Index
zero denotes the original \(x^2+8y^2\) odd-coordinate
count. The actual sources start at one.

The even indices \(j=2b\) partition the points
\(x^2+8Y^2=N\) by \(v_2(Y)=b\). The odd indices
\(j=2b+1\) do the same for \(x^2+16Z^2=N\)
with \(v_2(Z)=b\), subject to checking the final
boundary. All these point counts use positive coordinates.

### The boundary is empty

The coefficient of \(S T_R\) at \(n_w\) requires
\[
 n_w-(X/4)i^2-i
\]
to be a positive square or twice a positive square.
This also covers any higher \(j\ge R\) in the two point
counts. In that case \(x^2=1\bmod X\), so choosing
\(x=1\bmod4\) gives \(x=1+(X/2)i\), and the displayed
quantity is \((N-x^2)/X=2^{j-R}y^2\).
Only \(i=-1,0,1\) can give a positive remainder. At
\(-1,0\) the residues are six and five modulo eight.
At \(1\) the remainder is four modulo eight, so would
have to be a square \(v^2\). This would imply
\[
          v^2+w^2=3(X/4-1).
\]
The right side has valuation one at three since \(a\)
is odd. The left side cannot have that valuation.
Thus both partitions are exhaustive at \(j<R\).

## Gaussian and norm-minus-two signs, including content

Two is a quadratic residue at every prime divisor of \(N\).
A prime dividing both \(N\) and \(w\) also divides \(A\),
hence two has odd order there. At any other prime divisor
of \(N\), \(X\) is a nonzero
square, and \(a\) is odd. Consequently all prime
divisors are \(1,7\bmod8\). The labels are nonsquares
by the [radius argument](quadratic_line_radius.md). In
brief a positive square root below \(A\) must be \(1\)
or \(X/2\pm1\) by reducing modulo \(X\). The first
would require \(w^2=X-2\), impossible for odd \(w\).
The others require \(w^2=3X/4-(2\pm1)\), impossible
modulo eight.

The norm-Euclidean rings \(\mathbb Z[i]\) and
\(\mathbb Z[\sqrt{-2}]\) are both Euclidean by rounding
the two coordinates. For the primes occurring here,
both split exactly those that are one modulo eight.
If any prime seven modulo eight has odd exponent,
both counts are zero. Otherwise put
\(D=\prod_{p^e\parallel N,\ p=1\bmod8}(e+1)\).
The Gaussian count including signs and order is \(4D\)
by allocating the split powers between conjugates.
Exactly half have odd first coordinate. In those,
the second is divisible by four since \(N=1\bmod8\).
There are no axes since \(N\) is nonsquare. Removing
signs leaves \(D/2\) positive points of \(x^2+16Z^2=N\).
The other ring has two units, giving \(2D\) signed
points. Its second coordinate is even, so removal
of signs gives \(D/2\) positive points of \(x^2+8Y^2=N\).

**Real sign.** Write \(d=2^{(a-1)/2}w\),
\(g=(A,d)=(A,w)\), \(A_0=A/g,\ d_0=d/g\) and
\(n_0=N/g^2=A_0^2-2d_0^2\). Every odd divisor of \(N\)
is \(\pm1\bmod8\), hence its square is one modulo
sixteen. In particular \(n_0=1\bmod16\).
The real root \(s=A_0/d_0\bmod n_0\) satisfies \(s^2=2\).
By quadratic reciprocity its Jacobi symbol is
\[
          (s/n_0)=(-2/A_0)=:\sigma.
\]
Indeed the symbol of \(d_0\) is one by reducing \(n_0\)
at its odd part and using \((2/n_0)=1\). Reduction at
\(A_0\) gives the remaining factor. Throughout, dividing
the argument by a unit has the same effect on a quadratic
symbol as multiplying by that unit.

**The \(8Y^2\) sign.** Remove \(h=(x,Y)\), writing
\(x',Y'\) for the resulting coordinates, \(n=N/h^2\).
Again \(n=1\bmod16\). The root \(r=x'/(2Y')\bmod n\)
has square \(-2\). At each odd-exponent prime of \(N\)
the ratio \(r/s\) has square \(-1\), and is itself a
square since the prime is one modulo eight. These are
exactly the primes contributing to either symbol after
removing square contents. By reciprocity
\[
 \sigma=(r/n)=(2/x')=(-1)^Y .
\]
For the middle equality reduce \(n\) modulo \(x'\)
and modulo the odd part of \(Y'\). The last uses
\(x'^2=1-8Y'^2\bmod16\) and odd \(h\). This recovers
the [positive-point sign](quadratic_line_fourth.md).

**The \(16Z^2\) sign.** Now take \(h=(x,Z)\),
\(n=N/h^2\) and \(r=x'/(4Z')\bmod n\), so
\(r^2=-1\). The symbol of \(4Z'\) is one as before.
Reduction at \(x'+4Z'\) gives \(n=2(4Z')^2\) there.
Consequently
\[
 \left(\frac{1+r}{n}\right)=\left(\frac{2}{x'+4Z'}\right)=(-1)^Z.
\]
Indeed
\(x'^2=1\bmod16\), so \(x'=\pm1\bmod8\).
At each odd-exponent prime \(p\) of \(N\),
\(((1+r)/s)^2=r\). Euler's criterion gives the
quadratic symbol of this ratio as
\(r^{(p-1)/4}=(-1)^{(p-1)/8}\). The product is
one because \(n=1\bmod16\), all these primes are
one modulo eight, and all square factors are one
modulo sixteen. Thus \((-1)^Z=\sigma\) as well.

If \(\sigma=-1\), **every source after the first
is empty**. This holds in particular for primitive
input, since \(A=7\bmod8\). If \(\sigma=+1\), the
original and first-source counts are both zero. The
remaining odd and even totals agree by the full positive
counts, so they cancel modulo two. This proves the
first-source replacement in both cases. At an individual
higher valuation equality between the two forms is
unnecessary and can fail.

## Joint work for all slopes

For the direct valuation algorithm define \(M=2^{R-j}\).
For an odd \(y>0\) the necessary low congruence is
\[
       m+2^{j+1}m^2=-y^2\bmod M .
\]
The polynomial is a permutation since the difference at
two arguments is their difference times an odd integer.
Precompute its inverse on the \(M/2\) odd inputs.
For the residue \(b\in[0,M)\) the only possible lifts
with \(|x|<X\) are \(m=b+kM,\ k=-2,-1,0,1\).
For each, check if
\[
       \frac{A^2-x^2-2^{j+3}y^2}{X}
\]
is an allowed positive odd square. This visits all slopes
jointly. The miniature code tabulates the squares once.
A streaming version can test the square and slope at each
visit, solving the inverse by successive bits instead of
storing the entire inverse array.

For source \(j\) there are exactly
\(\lceil\lfloor\sqrt{(X^2-1)/2^{j+3}}\rfloor/2\rceil\)
odd \(y\)'s in the scan before rejection. The first
source has \(X/8\) such visits, \(X/32\) inverse
entries and \(X/2\) lifts. At 320 decimal GB/s even
one bit per first-source \(y\) costs more than
\(2^{166096347}\) years. The direct original scan
has asymptotically \(\sqrt2\) times as many \(y\)'s.
The reduction to one source still leaves the Gaussian
coefficient unevaluated at target scale. This visit count
applies only to the explicit scan. It gives no lower
bound for a different scalar evaluator.

The [parity budget](quadratic_line_radius_moments.md)
at 8192 slopes is 927 independent draws plus at most
13 recovery calls. Under the unverified normalized mean
.87, this leaves 19,554–21,918 seconds per answer
after the 75-day reserve, slot costs, deterministic proof
and independent replay. The source identity changes
neither the required probability assumption nor the
direct testing estimate.

## Replay

The [standalone section checks](quadratic_line_radius_euler_sources.py)
passed on 34,284 coefficients at twelve prefix levels,
76 individual label-source bits, and 88 positive point
enumerations. Among 722 toy labels, 137 results were
odd. All 20 imprimitive examples had positive sign.
Ignoring content would have predicted empty higher
sources incorrectly on nine. Five had different
distributions across the higher levels. Both exact
count identities held on all labels. All 1528 positions
in 65 batches and 13,351 nonempty address subsets agreed.
These short lists become singletons before thirteen
restrictions. The termwise identity covers the full
width without that limitation.

The M4 used .28 user and .03 system CPU seconds, .34 wall
seconds and 48,906,240 bytes peak RSS. The scan constructed
87,372 odd inverse entries and tried 1,677,780 lifts
including discarded cases, with 87,380 first-source
\(y\)'s. The pentagonal and point checks share one program.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_euler_sources.py
~~~
