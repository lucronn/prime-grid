# A five-squaring prime witness and the cost of forcing the seed

A deliberately chosen starting trace certifies **377,599** with
five modular squarings. It skips the entire odd-index step of the
[full Lucas certificate](grid_sphere_lucas.md). Applying the same
formula to 13,897 reduced labels yielded only this one success among
649 primes. A wider catalogue certified two of 63 primes on a smaller
grid. A failed short witness leaves primality open. A fresh test on
16,384 smaller inputs using the target grid positions yielded
**zero certificates among 443 primes**, even with an extra odd power.

A symbolic construction that forces the required odd power before
reducing modulo the candidate has a separate lower bound. In the
field and arithmetic model below, the setup alone requires at least
**166,096,290 products or divisions** for every target label.
[Executable replay](grid_sphere_seedskip.py)

## Short witness

Write
\[
 A=2^{2b+1}-j^2,\quad n=2^{2r}A-2^{r+1}j-1,\quad
 n+1=2^{r+1}h,\qquad h=2^{r-1}A-j .
\]
Use \(b\ge1,\ r\ge2b+2,\ j\) odd with \(A>0,\ 3\nmid1+2^rj\).
The residue \(s=(2^r A-j)/2^b\) satisfies \(s^2=2\bmod n\), since
\((2^r A-j)^2-2^{2b+1}=A n\).
For a trace t iterate \(x\mapsto x^2-2\bmod n\) for \(r-2\)
steps. If the result equals \(s\) or \(-s\) then **n is prime**.
The comparison uses a shift by b and the known integer \(2^r A-j\).

Indeed at any prime divisor p, write \(t=z+z^{-1}\) in the field
of size \(p^2\). The terminal trace is that of \(z^{2^{r-2}}\).
A trace whose square is two doubles to zero and then to \(-2\),
so this element has order eight. The order of z is exactly
\(2^{r+1}\). Frobenius fixes z or takes it to its inverse, giving
\(p=\pm1\bmod 2^{r+1}\). The [proper-divisor exclusion](grid_sphere_lucas.md#certificate)
forces \(p=n\).

For \(r=7,\ b=2,\ j=-3,\ A=23,\ n=377599,\ h=1475\), take
\[
 t=2+2^{-r}=2+2^r A-2j=5+4s=2952\bmod n .
\]
The entire path is
\[
 2952\ \longrightarrow\ 29525\ \longrightarrow\
 227131\ \longrightarrow\ 160581\ \longrightarrow\
 21849\ \longrightarrow\ 93663.
\]
The final equality \(4\cdot93663+2947=377599\) proves the claim.
An explicit odd preimage here is \(D_{1475}(160582)=2952\bmod n\),
where \(D_k(z+z^{-1})=z^k+z^{-k}\).

At a prime the norm-one group of the quadratic extension is cyclic
of order \(2^{r+1}h\). The qualifying traces with Legendre signs
\((t-2\mid n)=1,\ (t+2\mid n)=-1\) are exactly the traces of
nonsquares in this group. The discriminant is nonsquare, and
\(t+2\) is square precisely for a square in the group. For the
reverse implication, if \(u^2=t+2\ne0\) then \((z+1)/u\) is a
norm-one square root of z. There are \(2^{r-1}h\) qualifying traces,
pairing inverses. Exactly \(2^{r-1}\) correspond to elements of
order \(2^{r+1}\), giving an exact success fraction \(1/h\) for
a uniform qualifying trace. The sparse seed has its own distribution.
The replay checked every residue at two primes. It found 8 successes
in 440 qualifying traces at 1,759 and 32 in 7,328 at 29,311.

## Scaled tests

The replay tried all labels for \(4\le r\le128,\ 1\le b\le6\)
within the stated constraints, using \(t=2+2^{-r}\). The formula
was chosen after inspecting a reduced grid. Independent FLINT
primality checks gave 649 primes out of 13,897 labels. The only
success was 377,599.

For \(4\le r\le24,\ 1\le b\le4\) it tried
\((a+c s)/2^u\) with \(|a|,|c|\le8,\ 0\le u\le3\), removing
zero, opposite signs and common factors of two with the denominator.
The 456 formulas on 458 labels yielded 42,891 pairs with the two
Jacobi signs. The 63 primes contributed 6,652 qualifying pairs.
Four formulas reached the endpoint.

| Prime | Successful trace |
|---:|:---|
| 1,759 | \((7+s)/4,\ (1+5s)/8,\ (4+s)/8\) |
| 377,599 | \(5+4s\) |

## Fresh test on the surviving grid

I kept \(b=27\) and used the 12,266,645 signed indices left by the
[Lucas sign screen](grid_sphere_orbitsigns.md). In each of the
four sorted residue classes I took the midpoints by rank of 512
equal portions. For each of these 2,048 positions I substituted
\(r=57,67,\ldots,127\). All eight values respect the original
congruence modulo three. This changes the integers whose primality
is checked. FLINT classified each reduced label, and the
[complete Lucas test](grid_sphere_lucas.md) confirmed every prime.

The seed \(t=2+2^{-r}\) has a cheap necessary condition for success.
Write \(T=2^r,\ Q=2^{2b+1},\ C=Q-(j-4)^2\). Then
\[
  (t-2\mid n)=1,\qquad
  (t+2\mid n)=(4T+1\mid n)=(4T+1\mid |C|).
\]
Indeed \((2\mid n)=1\) and \(4T+1=1\bmod4\). Apply reciprocity,
use \(16n=C\bmod(4T+1)\), and apply reciprocity again. The modulus
\(|C|\) is odd and below \(2^{55}\) here. Direct Jacobi symbols
confirmed both identities on all reduced inputs. At full size
1,036 sampled indices had the required second sign of \(-1\).
This condition only selects places where this seed could work.

To test many short odd powers together I also tried \(D_d(t)\) for
\[
  L=\operatorname{lcm}(1,3,\ldots,255),\qquad d=\gcd(h,L).
\]
At a qualifying prime, the order of the corresponding element
is \(2^{r+1}u\) with \(u\mid h\). The extra step succeeds exactly
when \(u\mid d\), covering every success possible from any odd
power through 255. A cyclic group of order \(2^{r+1}h\) gives
success fraction \(d/h\) for a uniform qualifying trace, since its
odd component must lie in the subgroup of order d.

Of the 16,384 inputs, 8,227 qualified, including **203 of the 443
primes**. The power d exceeded one at 4,731 qualified inputs.
Neither version succeeded. The summed uniform-trace expectation for
the extended test was \(9.15\cdot10^{-29}\). At full size L has 355
bits and \(h>2^{r+25}\), giving \(d/h<2^{-166096063}\) in that model.
The experiment supplies no basis for extrapolating the single
five-squaring result to this strip.

## Which formal identities are available?

For the target parameters \(r=166096393,\ b=27\), split
\(r=md+\ell,\ 0\le\ell<d,\ 1\le d\le r\). Replace \(2^m\)
by X and reduce in characteristic zero modulo
\[
 f(X)=2^{2\ell}A X^{2d}-2^{\ell+1}j X^d-1 .
\]
This allows rational expressions in any chosen chunk of the
power of two, subject to the candidate equation. Let
\(K=\mathbf Q(\sqrt2)\), \(T=2^b\sqrt2-j\), and let \(\theta\)
be the positive root with \(\theta^d=1/(2^\ell T)\).

**The degree is exactly \(2d\).** First,
\(\sqrt2=(2^\ell A\theta^d-j)/2^b\) belongs to
\(\mathbf Q(\theta)\). Also A is not a perfect power. It is
7 modulo 8, ruling out squares. In an odd power \(A=a^k\)
we would have \(a=7\bmod8\), \(3\le k\le19\), since
\(7^{21}>2^{55}\). The replay tried every such pair below
\(2^{55}\), just 41,587 cases. In none was \(2^{55}-a^k\) square.
Hence the prime multiplicities of A have gcd one.

Put \(e=[\mathbf Q(\theta):K]\le d\). Taking norms to
\(\mathbf Q\) in \(\theta^d=1/(2^\ell T)\) gives
\[
        {\rm Norm}(\theta)^d=(-2^{-2\ell}/A)^e.
\]
At the odd primes of A this forces \(d\mid e\), proving the degree
and irreducibility of f. The replay also factored 60 sample
polynomials over the integers and checked the square-root identity.

**Every totally real element of \(\mathbf Q(\theta)\) lies in K.**
Write such an element as \(\sum_{i=0}^{d-1} c_i\theta^i\) over K.
Under the d embeddings fixing K, its images are obtained by
multiplying \(\theta\) by all d-th roots of unity. Reality of
every image gives
\(c_i\theta^i=c_{d-i}\theta^{d-i}\) for \(1\le i<d\)
by Fourier inversion. Independence of the powers over K kills all
nonconstant terms except possibly \(i=d/2\). Under the other
embedding of K, T is negative, so that term would be purely imaginary.
Its coefficient must vanish too.

A finite-order trace \(z+z^{-1}\) is totally real. If the order
has two-part \(2^a\) with \(a\ge4\), taking the odd power of z
leaves a primitive \(2^a\)-th root whose trace has degree
\(2^{a-2}>2\). Thus the formal field can provide traces with
two-part at most eight. The known s already reaches eight. An
identity at a particular integer specialization can still be
stronger, as in the example.

## Cost of an explicit symbolic odd-power seed

Suppose the starting trace is \(S=D_h(t)\) with
\(t\in\mathbf Q(\theta)\) as an identity in the preceding formal
field. In the torsion case \(D_k(t)=2\) gives
\(D_k(S)=D_h(2)=2\), with the two-part of k at most eight.
This persists on reduction whenever the expression for S has
invertible denominators. Indeed f is primitive, so it divides the
cleared integer polynomial over the integers by Gauss's lemma.
The reduced order then divides k, too small for the short witness.
The other case has a height cost even if the calculation of S
bypasses t.

Use absolute logarithmic height \(H\) in bits. For an algebraic
number w of degree D with primitive irreducible polynomial of
positive leading coefficient a,
\[
 H(w)=D^{-1}\log_2\left(a\prod_i\max(1,|w_i|)\right).
\]
For a nonzero w of infinite order,
\[
                      H(w)>1/(16D^2).                          \tag{1}
\]
Here is an elementary proof. The case \(a>1\) is immediate.
For algebraic integers height zero would bound the coefficients
of the monic polynomials of all powers, forcing finite order.
Choose a prime \(4D<p<8D\) by Bertrand's postulate. The \(w_i^p\)
are distinct. Indeed if \(L=\mathbf Q(w)\), \(F=\mathbf Q(w^p)\)
and \(k=[L:F]<p\), then
\({\rm Norm}_{L/F}(w)^p=(w^p)^k\). Bézout gives a p-th root
of \(w^p\) in F. It equals w since L cannot contain a primitive
p-th root of unity of degree \(p-1>D\). Hence \(L=F\).
The \(w_i^p\) are disjoint from the \(w_i\) by positive height.

The two monic polynomials with these two sets of roots agree
modulo p by Frobenius. Their nonzero resultant is divisible
by \(p^D\) by evaluating their difference at all \(w_i\).
The Vandermonde determinant on the combined roots therefore
has absolute value at least \(p^D\), because the two internal
discriminants are nonzero integers. Hadamard's row bound gives
\[
 p^D\le(2D)^D 2^{(2D-1)(p+1)D H(w)} .
\]
This proves (1).

Take \(w+w^{-1}=t\), so \(D\le4d\le4r<2^{30}\). From
\(H(w^h)=h H(w)\) and the local triangle inequality,
\(H(w^h+w^{-h})\ge h H(w)-1\). The smallest A is 94,338,007,
so \(h>2^{r+25}\) and
\[
                       H(S)>2^{r-40}.                          \tag{2}
\]

For an explicit arithmetic budget, allow \(\theta\) and integer
constants, additions, subtractions, shifts, products and divisions
in characteristic zero. Count a shift by u as u free bits. Allow
a total of \(2^{64}\) free bits including input constant bit
lengths, one per addition or subtraction and 28 for \(\theta\).
The last allowance follows from \(H(\theta)\le
\log_2\|f\|_1/(2d)<28\), using the Mahler measure bound by
the sum of absolute coefficients.

Track the projective height of the joint list \((1:x_1:\cdots:x_k)\)
of all intermediate values. It is the normalized sum over places
of \(\log_2\max(1,|x_1|_v,\ldots,|x_k|_v)\). Appending a sum
or difference increases it by at most one. Adding an integer
constant or shifting costs at most the stated bits. Appending a
product at most doubles it. For a quotient \(x_i/x_j\), scale
the new projective list by \(x_j\), leaving coordinates of degree
at most two. The same doubling bound follows by the product
formula. Thus M products or divisions give at most \(2^{64+M}\)
height. By (2), \(M\ge r-103=166096290\).

The bound concerns identities in the formal field. Modular
shortcuts using further identities specific to the integer input
are outside this model. The reduced witnesses supply no measured
speedup at prize size.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_sphere_seedskip.py
~~~
