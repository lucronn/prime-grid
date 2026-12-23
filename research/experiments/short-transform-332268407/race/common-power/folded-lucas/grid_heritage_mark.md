# A 24-bit count and a 169-bit locator for the prime product

For 8,388,608 labels let G be the product of the primes in the list,
with empty product one. In the construction below **G modulo
14,348,907** determines the exact count. This takes 24 bits, the
minimum fixed length for distinguishing all counts from zero through
\(2^{23}\). A separate **169-bit residue of \(G^2\)** determines
the count and all positions when the count is at most three.

The shared gcd gave the right answers on two reduced grids. On the
large grid the [replay](grid_heritage_mark.py) tested the decoder on
384 synthetic subsets. The remaining problem is computing either
residue of the gcd directly. The period argument below shows why
reducing the input seed to a fixed small modulus cannot do this for
arbitrary seeds on a grid containing a prime.

## Defining the labels

Use the least of the [32 selected coefficients](grid_heritage_variants.md),
called K. Keep \(D=4096,\ P=524287\) and use
\[
 h=48158,\quad W=2^hPK,\quad m=3^{15},\quad
 q=16777259,\quad J=2^{23},\quad c=64.
\]
For \(0\le i<J\), select one of two integers at each bit of i to form
\[
 t_i=t_0^*\prod_{j=0}^{22}u_{j,i_j},\qquad
 B_i=W t_i^2,\qquad N_i=1+B_i^D .
\]
The shared multiplier is \(t_0^*=524457059209480726796227\).
It is odd and solves
\[
 W(t_0^*)^2\equiv\pm1\bmod m,\qquad
 (W(t_0^*)^2)^D\equiv-2+q\bmod q^2 .
\]
For the first congruence choose the sign equal to W modulo three.
The required square is one modulo three. In this group of order
\(3^{14}\) raise to \((3^{14}+1)/2\) to take a square root.
For the second, q is prime and \(3\bmod8\), so \(-2\) is a square
modulo q. Hence \((-2+q)W^{-D}\) is in the odd-order subgroup of
squares modulo \(q^2\). The inverse exponent of \(2D\) modulo
\(q(q-1)/2\) gives the desired root. Use the Chinese remainder
theorem and add \(2cmq^2\) to the least nonnegative solution.

Set \(R=2mq^7\). For \(x=q^2 2^j\), take \(u_{j,0}=cR+1\)
and \(u_{j,1}=cR+v\), where \(0\le v<R\) solves
\[
 v\equiv1\bmod 2m,\qquad
 v\equiv1+6x+18x^2+36x^3\bmod q^7 .
\]
The second residue is the exponential of \(6x\) truncated after its
cubic term. Multiplication gives
\[
 t_i\equiv t_0^*\exp(6q^2 i)\bmod q^7.
\]
In particular the \(t_i\) are distinct already modulo \(q^3\).
All labels have 100,001,499 to 100,002,123 digits by interval
logarithms at the two extremes. Every B is even and coprime to
three, and \(2^{81102}\le B_i<2^{2h}\). The sign conditions on
K still exclude every prime through \(2^{28}\).

## Obtaining the product

Put
\[
 C=W\left(t_0^*\prod_j\operatorname{lcm}(u_{j,0},u_{j,1})\right)^2,\qquad
 E=C^D/2,\quad H=\operatorname{lcm}_i N_i .
\]
Here E has 369,538,021 bits. The [common Euler identity](grid_heritage_variants.md#detecting-every-prime-at-once)
gives \(G=\gcd(H,3^E+1)\). In fact for any integer a,
\[
       G(a)=\gcd(H,a^E+1)=
       \prod_{\substack{i:\ N_i\ {\rm prime}\\ (a/N_i)=-1}} N_i.
\]
Every prime dividing the gcd requires \(2^{hD}\) in its predecessor
by the order of a. A proper factor of a label cannot have this
property since the complement would share it and \(B_i<2^{2h}\).
At a prime label E is an odd multiple of \((N_i-1)/2\). This also
proves the formula when a vanishes modulo some of the labels.
All prime labels are five modulo twelve, so a equal to three
selects all of them.

## Decoding

Let k be the number of selected prime labels.

**Count.** Each label is two modulo m, so \(G(a)=2^k\bmod m\).
The order of two modulo m is \(2\cdot3^{14}=9565938>J\), since
\(\nu_3(4^u-1)=1+\nu_3(u)\) for positive u. Parity is given
modulo three. For each successive power of three one of the three
possible extensions of the count matches. The replay also checks
both extreme counts and 259 other count inputs.

**Positions.** Work modulo \(q^7\) and let \(A=(W(t_0^*)^2)^D\).
Then \(N_i=1+A\exp(12Dq^2i)\). As \(N_i=-1+q\bmod q^2\),
\[
                   G(a)^2=1-2kq\bmod q^2.
\]
This alone recovers k since \(J<q\). For \(1\le k\le3\) put
\(b=A/(1+A),\ s=12Dq^2,\ S_j=\sum_i i^j\), summing just the k
selected indices. The residue
\[
 L=\tfrac12\log\left(G(a)^2(1+A)^{-2k}\right)
   =bs S_1+\frac{b(1-b)}2s^2 S_2+
          \frac{b(1-b)(1-2b)}6s^3 S_3\bmod q^7
\]
uses only \(\log(1+z)=z-z^2/2+z^3/3\), as \(q^2\mid z\).
The identity follows by multiplying the truncated series, or by
adding the logs for each index. Since \(b=2\bmod q\), the three
coefficients have exact q-adic valuations 2, 4 and 6.

Divide by \(q^2\) and invert the remaining first coefficient
modulo \(q^2\). This gives \(S_1\) exactly as \(S_1<3J<q^2\).
Subtract the first term and repeat after division by \(q^4\).
Here \(S_2<3J^2<q^2\) is also exact. The last term gives \(S_3\)
modulo q. Newton's identities give the monic polynomial of degree k
whose roots are the selected indices modulo q. Each root is already
in range. This needs only the 169-bit residue of the square.

## A limitation on direct evaluation

Even just \(G(a)\bmod m\) as a function of the integer seed a has
least positive period **G**, the full product of all prime labels.
Clearly G is a period. Suppose T omits a prime label p. The nonsquares
in \(\mathbf F_p\) form a nonempty proper set, so translation by T
cannot preserve that set. Choose a residue a there whose membership
changes. At every other prime label r choose a residue such that
both a and \(a+T\) lie outside the nonsquares. The two allowed
sets intersect as each has \((r+1)/2\) elements. Combine the choices
by the Chinese remainder theorem. The two counts differ by one, so
the residues differ. This proves the period assertion.

Consequently any procedure using a solely through its residue modulo
a fixed integer must include every prime label in that modulus to work
on all seeds. A specialized formula at seed three would require a
different argument. For the tempting reduction before the gcd,
\(3^E+1=1\bmod m\), so taking the gcd of the two reduced inputs
always returns one.

## Checks and search model

The reduced examples use \(D=4,\ W=31\cdot2^h,\ q=11,\ c=1\)
and two index bits. At \(h=351\) the exact gcd was one. At \(h=352\)
the combined modulus had 9,903 bits and the gcd selected the 2,472-bit
prime at index zero. Both results agreed with separate Proth tests.
For each grid the locator also decoded all 15 subsets of size at most
three. At large size 64 synthetic subsets at each size 0, 1, 2, 3, 4
and 31 tested counts and the locator's three-position limit.

With independent outcomes and rough-integer probability
\(e^\gamma\log(2^{28})/(D\log B_i)\), using either endpoint for
all labels gives **67.70%** probability of one to three hits.
This is a model for the number the locator could return given its
input. Neither the prime count nor the projected gcd has been
computed for the large family.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_heritage_mark.py
~~~
