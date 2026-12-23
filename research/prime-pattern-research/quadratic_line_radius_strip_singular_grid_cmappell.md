# A single odd-square numerator on the five-witness group

## Protocol · 2026-12-19

The [ordinary Lambert calculation](quadratic_line_radius_strip_singular_grid_cmordinary.md)
gives an unfiltered shifted series \(A/L\). Prior [ideal
counts](eta.md) treat several negative Jacobi witnesses when
small factors have been screened. Use the first witness,
five, without screening. Predict an exact replacement
of the entire numerator by \(\Delta(t)+\Delta(t^5)\)
on the progression \(N=7\bmod8,\ 5\nmid N\) if the
mark is weighted by \([(N/5)=-1]\). Predict that
\(\Delta(t^5)\) alone suffices for every trace parent
with \(x=1\bmod8\), including the traces divisible by
three. Check the correction when five divides \(N\)
and the error on using the single term for \(x=5\bmod8\).
Compare the masked coefficient with divisor counts, the
direct odd-square representation of \(2N\) and complete
ordinary field multiplicities. Reject any proposed formula
at one mismatch. Use all \(N=8j-1,\ 1\le j\le1024\)
and then through 4096. Use whole dyadic groups on odd
heights 3–11 and extend the integer checks through 15.

For \(n=2k+1\), let \(F_5\) be the binary sum of
\((1+z)^{m(a)}\) on field parameters with negative
witness at five. Predict the complementary set, including
zero, is the image of \(h^5(1+h)\) with multiplicity two.
Check its equivalent sixth-degree map \(w^6+w\) as well.
Use a mod-four power sum and count the circular binary
carries. Predict vanishing through degree \(k-1\) and
\([z^k]F_5=F_{k-1}^{\rm Fib}\bmod2\). Compare affine
traces with the actual fibers through 11, check every
binary power sum against the mod-four formula through
nine, and compare the tiling count before reduction at
odd heights through 19, using only weight-\(k\) indices
at the larger heights. Keep a control ignoring the
double-cover division and another assuming a leading
one for all heights. Price direct use of the numerator
and distinguish the first order from a specific address
at production depth. No target powers, training or cloud.

## Collapse to one odd-square series

Use \(X=\Delta(q)=\sum_{u>0\ {\rm odd}}q^{u^2}\) and
\(Y=\Delta(q^5)\) in characteristic two. Let
\(L(t)=\sum_{j\ge0}t^{j(j+1)/2}\), so \(X=qL(q^8)\).
For \(N=7\bmod8\), write \(N=5^e B,\ 5\nmid B\) and
\(H_B=\tau(B)/2\bmod2\). Then
\[
 \begin{aligned}
 [(B/5)=-1]H_B
   &=\#\{u,v>0:\ u^2+5v^2=2N\}\bmod2\\
   &=[q^N](X^7+Y^8/X)\\
   &=[t^{(N+1)/8}]\frac{\Delta(t)+\Delta(t^5)}{L(t)}.
 \end{aligned}                                                     \tag{1}
\]
Here \((B/5)\) is a Legendre symbol. The correction at
five matters on arbitrary inputs, e.g. \(N=15\) gives
the solution \((u,v)=(5,1)\). There are no such inputs
in the target family.

For the first identity use the ring of integers of
\(\mathbb Q(\sqrt{-5})\), of discriminant \(-20\). It
has exactly two proper classes, represented by the reduced
forms \([1,0,5]\) and \([2,2,3]\), by the bound
\(a\le\sqrt{20/3}\). The unique prime ideal over two
is nonprincipal because two is not a norm. Every ideal
of norm \(N\) is nonprincipal too, since \(N=3\bmod4\)
and an odd norm \(u^2+5v^2\) is one modulo four.
Multiplication by the prime above two therefore takes the
norm-\(N\) ideals bijectively to principal ideals of norm
\(2N\). The only units are the two signs. The generators
have both coordinates odd by reduction modulo four.
Conjugation has no fixed ideal here, since the only possible
axes would have even norm of even two-adic valuation.
The number of positive pairs is thus half the number
of norm-\(N\) ideals.

After removing the ramified prime five the ideal count
is \(\sum_{d\mid B}(-20/d)\). When \((-20/B)=-1\)
this vanishes by pairing divisors. When \((-20/B)=1\)
the two signs agree in each divisor pair, so half the
sum modulo two gives \(H_B\). There are no equal pairs
since \(B=3\bmod4\), and \((-20/B)=-(B/5)\) by
reciprocity. This argument includes every square cofactor.

For the second identity use the binary modular equation
\(XY=(X+Y)^6\).
[Nicolas–Serre, equation (14)](https://arxiv.org/abs/1204.1036)
Each positive norm pair in (1) contributes at \(2N\)
in \(XY\), hence at \(N\) in its square root
\((X+Y)^3\). The components at seven modulo eight are
exactly \(X^2Y+Y^3\) by the supports of \(X,Y\).
Multiplication by \(X\) gives \(XY(X+Y)^2=(X+Y)^8\).
Dividing back proves the expression and replacing
\(q^8\) by \(t\) gives the final coordinate.

### The actual trace class

Now put \(Q=2^n,\ n=2k+1\) odd, \(N_x=4Q-x^2>0\)
and \(x=1\bmod4\). Since \(4Q\) is nonsquare modulo
five, \(e=0\) everywhere. The [first reciprocal moment](quadratic_line_radius_strip_singular_grid_cmtrace.md)
gives \([q^{N_x}]X^7=S_1(N_x)\). For \(n\ge3\) this
is
\[
                         S_1(N_x)=\frac{x-1}{4}H_{N_x}\pmod2 .
\]
Indeed the [field trace formula](quadratic_line_radius_strip_singular_grid_alltheta.md)
has \(x=1-Q+4m(a)\) and \(m(a)=\operatorname{Tr}(a)\bmod2\).
The latter follows from the first reciprocal hyperplane
sum. The parameter set is Frobenius-stable, so its power
sum \(S_1\) is binary. Taking the absolute trace preserves
that sum because \(n\) is odd. Each individual absolute
trace here equals \((x-1)/4\bmod2\).

Thus all \(x=1\bmod8\) satisfy, with no exceptions for
\(3\mid x\) or for positive square content,
\[
 \boxed{\quad [(N_x/5)=-1] H_{N_x}
      =[t^{(N_x+1)/8}]\,\Delta(t^5)/L(t).\quad}                   \tag{2}
\]
The single numerator selects the complementary witness
at \(x=5\bmod8\). For signed residue \(w=1\bmod8\)
and depth \(h\ge1\) put
\(P_{h,w}=\sum_{y=w\bmod2^{h+2}}t^{(y^2-1)/8}\).
The required five-only sum is therefore
\[
               [t^{2^{n-1}}]P_{h,w}\,\Delta(t^5)/L(t).
\]
The [full bilateral mask](quadratic_line_radius_bilateral.md) can be
used unchanged. All other slots have coefficient zero
by (2), even when they are prime. At \(H=n+2=332192847\)
the retained residues are \(x=0,\pm1\bmod5\). They have the
[short proof witness](quadratic_line_radius_strip_singular_grid_allproof.md)
\(t=1,\ t^2+4=5\), with initial trace three.

## How far the selected field word vanishes

Write \(E_a:y^2+xy=x^3+a\) over the field of \(Q=2^n\)
elements. The traces \(x_a\) are as above. Let
\[
  C=\{a\ne0:(N_{x_a}/5)=-1\},\qquad
              F_5(z)=\sum_{a\in C}(1+z)^{m(a)} .
\]
Let \(\mathsf f_j\) denote the Fibonacci numbers
\(\mathsf f_0=0,\mathsf f_1=1\). For \(n=2k+1\ge3\),
\[
         \boxed{ F_5(z)=\mathsf f_{k-1} z^k+O(z^{k+1}) .}       \tag{3}
\]
At production \(k=166096422\) is divisible by three, so
the order is exactly \(k\). The Fibonacci sequence modulo
two has period three. This argument counts field powers
and circular carries. It is independent of recurrences on
the signed representation tree.

### A two-to-one parametrization of the complement

Let \(D=\mathbb F_Q\setminus C\), including zero. Then
\[
      D=\{h^5(1+h):h\in\mathbb F_Q\}
       =\{(w^6+w)^5:w\in\mathbb F_Q\},
\]
and each point has exactly two preimages under either map.
The second expression substitutes \(h=1+w^5\), a bijection
for odd \(n\). For the first, at each nonzero \(a\) there
are six distinct geometric roots \(h\) of \(h^5(1+h)=a\)
by the derivative \(h^4\). Each gives a separable isogeny
of degree five by the [explicit formula](quadratic_line_radius_strip_singular_grid_cmshift.md).
Its nonzero kernel abscissas are the two roots of
\(u^2+hu+h^3=0\), hence recover \(h\) by addition.
The six parameters therefore label the six lines of
\(E_a[5]\) equivariantly under Frobenius. The lines fixed
over the field correspond to eigenlines of the characteristic
polynomial \(T^2-x_a T+Q\bmod5\). Its discriminant
\(-N_{x_a}\) is nonzero and minus one is square, giving
two roots precisely for \(a\notin C\). The parameter zero
has the two preimages zero and one directly.

### An exact residue calculation modulo four

Let \(M=Q-1\), and for \(0<i<M\) let \(S_i=\sum_{a\in D}a^i\).
This is a bit because \(D\) is Frobenius-stable. Lift the
field elements to their Teichmüller representatives in the
unramified extension of the two-adic integers. Two integral
lifts of the same residue agree after squaring modulo four.
Thus for every \(h\) the square of
\(\widehat h^5(1+\widehat h)\) equals the square of the
lift of \(h^5(1+h)\) modulo four. Since \(S_{2i}=S_i\),
the two-to-one count and summation of powers of all \(M\)-th
roots of unity give
\[
         2S_i\equiv
          M\sum_{\substack{0\le j\le 2i\\ M\mid10i+j}}
                    \binom{2i}{j}\pmod4 .                       \tag{4}
\]
Each row has at most two terms. The direct power sums on
\(C\) agree with \(S_i\) since the full-field powers vanish.

Set \(A=2i-j,\ B=j\) temporarily, and denote binary weight
by \(\nu\). The order of the binomial coefficient is
\(c=\nu(A)+\nu(B)-\nu(i)\), the number of binary carries
when adding \(A+B\). The congruence says
\(5A+6B=0\bmod M\). Place a pair of bits on the circle of
\(n\) positions for each input bit at \(s\), at
\((s,s+2)\) for \(A\) and \((s+1,s+2)\) for \(B\).
These raw bits represent a positive multiple of \(M\).
Successive circular carries must end at the all-ones word
since each reduces the weight by one and preserves a nonempty
set of bits. Thus \(2(\nu(i)+c)\ge n\). For \(\nu(i)<k\)
every term in (4) vanishes modulo four. At \(\nu(i)=k\)
a term survives exactly when \(c=1\), and then contributes
one to \(S_i\).

### The matching count

At \(\nu(i)=k,\ c=1\) there are \(n+1\) raw bits, hence
exactly one circular carry. The configuration before that
carry must have a triple at some position, a hole immediately
after it, and singletons elsewhere. Let the unique integer
carry in \(A+B\) be from position \(p\). Then \(A_p=B_p=1\)
and \(A_{p+1}=B_{p+1}=0\). On the circle the shared pair
already supplies singletons at \(p,p+1\) and a double at
\(p+2\). The triple must be there. Its third hit can only
come from \(A_{p+2}=1\), since \(B_{p+1}=0\). This uses
cyclic indices. At \(p=n-1\) both low bits vanish because
the sum is even and the unique carry is higher. At \(p=0\)
neither input can have an extra bit at index \(n\), since
this would also duplicate the singleton at \(p\) or \(p+1\).
The case \(n=3\) is impossible since the hole would be at
\(p\) itself.

For \(n\ge5\), the forced third input supplies \(p+4\)
as well. The remaining positions \(p+5,\ldots,p+n-1\)
are a line of length \(n-5\) to tile by pairs at distance
one or two. No pair across the two ends can avoid the
already prescribed positions. A distance-one pair at the
start leaves a shorter line. A distance-two pair forces
the next vertex to pair with the fourth, using four
positions. These are precisely tilings of a length
\(k-2\) row by one or two units, counted by
\(\mathsf f_{k-1}\).

Conversely each tiling places the corresponding \(A\) or
\(B\) bits uniquely, with no additional overlap and no
bit at \(p+1\). To convert the circle to integers, if
\(p\ne0\) move the possible lone bit at zero to index \(n\).
If \(p=0\), retain both low bits. The sum is even, has
weight \(k\) with exactly one carry, and is less than
\(2M\), since at most \(k<n\) positions in \(1,\ldots,n\)
are occupied in the sum. This recovers an allowed \(i,j\)
in (4). The sum of the \(S_i\) over weight \(k\) is
therefore \(n\mathsf f_{k-1}\bmod2=\mathsf f_{k-1}\bmod2\).

Finally expand \(\prod_{u\in U}(1+z\operatorname{Tr}(a u))\)
where \(U=\{u\ne0:\operatorname{Tr}(1/u)=0\}\). A degree
\(j\le k\) term has exponent on \(a\) of binary weight
at most \(j\) after circular carries. Equality requires
distinct bit positions. Each specified set of \(k\) such
positions has coefficient one: sum the products of the
corresponding \(u^{2^s}\) over distinct \(u\)'s. In the
inclusion-exclusion for equalities, any block of at least
two positions contributes a non-power-of-two exponent below
\(M\) and sums to zero, while each singleton sums to one
by the [hyperplane powers](quadratic_line_radius_strip_singular_grid_alltheta.md).
The constant term is zero since \(|C|=Q/2\). The preceding
power-sum calculations prove (3).

## Checks and price

The [replay](quadratic_line_radius_strip_singular_grid_cmappell.py)
compares integer divisor counts, positive norm enumeration,
binary formal division and direct affine traces. The first
1,024 and later 3,072 norm labels all agreed with (1).
Of 819 labels divisible by five, 190 failed if treated
as returning zero. Of 3,277 unit labels 1,639 were selected,
576 of those marked. Applying the five-only result to every
unit label failed 546 times.

All 360 signed trace labels through height 15 agreed.
On the 179 labels with \(x=1\bmod8\), 19 marked and
selected traces divisible by three were included. All 1,156
occupied parents on these residues matched, including
368 odd ones. Using the single term on \(x=5\bmod8\)
failed 80 times. The 2,723 nonzero field parameters
through height 11 all passed the multiplicity check, and
the two parametrizations agreed including zero. All
672 power checks at heights 3, 5, 7 and 9 agreed with
(4). Omitting the division by two gives zero on every
double fiber and loses the leading one at heights 5, 7,
11 and 13. The carry counts at heights 3, 5 through 19
were \(0,5,7,18,33,65,120,221,399\), each exactly
\(n\mathsf f_{k-1}\). The always-one guess fails at
3, 9 and 15.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmappell.py
~~~

One M4 run took .27 CPU seconds, .29 wall seconds and
18,104,320 bytes peak RSS. There was no production sieve,
training, accelerator or cloud. These are deterministic
equalities on complete small populations.

A lag-21 group with 23,726,567 slots has at least
\(3\lfloor23726567/5\rfloor=14235939\) selected positions.
For each, the digit threshold \(N>2^{332192806}\) leaves
more than \(2^{166096399}\) positive odd \(v\) satisfying
\(5v^2\le (N+1)/8\). In expansion of (2), duplicate
arguments of \(1/L\) across two slots require
\[
            (u-v)(u+v)=(N_i-N_j)/40
\]
after ordering the slots by their distinct labels. If
integral, the right side is below \(2^{332192844}\).
The [elementary divisor estimate](quadratic_line_radius_strip_singular_grid_cmsection.md)
bounds the number of such pairs by \(2^{20893125}\).
Losing at most twice the number of collisions across
fewer than \(2^{50}\) pairs of slots leaves over
**\(2^{166096422}\)** distinct inverse arguments even on
the smaller selected population. Literal expansion fails
the idealized \(2^{61}\)-bit traffic ceiling per answer.

The numerator collapse is exact, with no measurement of
prime enrichment or acquisition throughput. The unfiltered
28-call assumptions need a separate recalculation for this
selection. One next test is to exploit the two-to-one cover
over the field directly, evaluating a complete residue in
the binary word from a mod-four field sum before expanding
its powers. The first-order result alone covers only
moduli \(2^h\le k\), far below lag-21 precision.
