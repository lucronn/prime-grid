# Square content by rotation and real quadratic sections

## Protocol · 2026-12-18

On the [pre-sieved line](quadratic_line_cubes.md), all prime
divisors of \(N\) split in \(\mathbb Q(\sqrt2)\) and \(N\)
is odd and nonsquare. Test a quarter turn on ordered pairs
of integral ideals with product of norms \(N\), followed by
reflection on the orbits. Predict that its fixed orbits give
an unweighted coefficient
\[
             \#\{(h,x,y):h^2(x^2-2y^2)=N,\quad
                  h>0,\quad |x|>2y>0,\quad x=1\bmod4\}.
\]
Compare modulo two with \(\tau_4(N)/4\), with square content
in the ordinary reduced norm cone and with unordered integer
factor pairs of square gcd. Include imprimitive inputs, an
ordinary-count failure, a fourth-power false mark and square
inputs where the action ceases to be free.

1. Use the seven [small lines](quadratic_line_triple_sum.md),
   \(k=4,5,6,\ Z=1,2\) with the same parameters and the
   additional \(A=511,Z=t_0=1,R=8\) case. Also test every
   nonsquare odd split integer through 4096 and the planted
   examples \(17\cdot7^2,\ 17\cdot7^4,\ 7^2\cdot17^2\).
   Enumerate the rotation and reflection literally on the
   prime-ideal allocations. Check the fixed orbit count over
   the integers. Controls may factor. The coordinate evaluator
   receives only \(N\) and uses no factorization, content gcd
   or primality oracle. Reject any disagreement.
2. For \(h\le H=\lfloor N^{2/7}\rfloor\) use an affine
   section of \(x^2-2y^2=N/h^2\) modulo a power of two,
   without testing integer divisibility by \(h^2\). Lift
   \(y=y_0+2^{r+1}j\) and predict an affine progression for
   \(x\bmod 2^{2r+1}\). Count and recover its box hits by
   the [previous floor sums](quadratic_section.py), checking
   the integer equation at the end. Test both parities of
   \(y\). Compare the affine formula at \(r=1,2,3,4\)
   with direct roots and try a deliberately constant lift.
   For \(h>H\) test small coordinate pairs and recover
   the scale from an integer square root. Require examples
   on both sides of the cutoff. Compare against direct
   enumeration of the same triples and count all empty work.
3. Try to bound the full section cost by
   \(O_\epsilon(N^{3/7+\epsilon})\) per input, using the
   number of possible norm values at each precision. Give
   an independent lower bound on the number of prefixes
   for this literal method at target size. Check ordinary
   wrapped parities on the seven small lines, with starts
   and odd strides \((0,1),(R-1,3),(R/2,5)\) and lengths
   \(1,R/2,R\). Charge setup and proof/replay before
   considering any improvement. One low-priority CPU core
   with tiny inputs, no target powers or prediction labels.

### Residue obstruction before the second replay

Test whether an arbitrary fixed congruence weight on the
**unscaled** reduced coordinates can give the square-content
parity. Require a prime and a prime times a square with
identical mod-two histograms of \(N,x,y\bmod144\), with
both prime bases larger than \(2^{25}\). Try, in order,
\(\alpha=(144s+127)+1568\sqrt2,\ 45\le s\le60\) and
\(\pi=(144j+1)+144\sqrt2,\ 64\le j\le255\).
Require all three products of \(\alpha\) by the two prime
orientations squared and by their norm to remain inside the
positive cone. Verify primality by trial division. Attempt
to extend this to any fixed modulus by the prime element
theorem in sectors, distinguishing that statement from an
occurrence on the finite target line.

## Quarter turn and reflection

Write \(O=\mathbb Z[\sqrt2]\). Since every rational prime
dividing \(N\) splits, choosing integral ideals \(I,J\)
with \({\rm N}I\,{\rm N}J=N\) amounts to splitting each
prime exponent into four ordered parts. Thus there are
\(\tau_4(N)=\prod_{p^e\parallel N}\binom{e+3}{3}\)
ordered pairs. Act on them by
\[
             R(I,J)=(J,\bar I),\qquad S(I,J)=(\bar I,J).
\]
Here \(R^2\) conjugates both entries. A self-conjugate
ideal supported on split primes is a rational ideal \((h)\),
by equality of the two exponents above each prime. Hence
\(R^2\) has no fixed pair when \(N\) is nonsquare and
every rotation orbit has size four.

The relation \(SRS=R^{-1}\) gives a reflection on rotation
orbits. Odd rotations exchange the two ideal norms, which
are unequal, so a fixed orbit requires \(S=1\) or \(S=R^2\)
on a representative. Exactly one ideal is rational. Write
that ideal first, then choose the other up to conjugation.
Every remaining orbit cancels with a different reflected
orbit modulo two. This gives an integer count of the fixed
orbits and its parity
\[
 C(N)=\sum_{h^2\mid N}\frac{\tau(N/h^2)}2
       \equiv \frac{\tau_4(N)}4\pmod2.
\]
No condition on the content of the input \(A+d\sqrt2\)
enters the action. For example, \(N=(7\cdot17)^2\) has two
short orbits and the free-orbit argument fails.

For an odd nonsquare norm \(m\), each conjugate pair of
ideals of norm \(m\) has exactly one generator \(x+y\sqrt2\)
with \(x>2y>0\). Indeed \(O\) is norm Euclidean and
\(1+\sqrt2\) is a unit of norm minus one. Choose a totally
positive generator. Its first real embedding divided by
\(\sqrt m\) varies by powers of \(3+2\sqrt2\), and
conjugation inverts that ratio. The open interval
\((1,1+\sqrt2)\) is a fundamental region up to conjugation,
equivalent to \(x>2y>0\). The two boundaries would require
\(m\) square or even. This identifies \(C(N)\) with the
unweighted coefficient
\[
 [q^N]\sum_{h\ge1}\sum_{x>2y>0}q^{h^2(x^2-2y^2)}.
\]
For a single representation \((X,Y)=(hx,hy)\) at norm
\(N\), the number of preimages is
\(\tau(\gcd(X,Y))\), odd exactly at square content.
More directly, assign the two exponents above each split
prime to an ordered rational factor pair \(a,b\). The
exponent of its gcd is their minimum, also the exponent
of the ideal's rational content. Conjugation exchanges
the factors. Thus the square-content count agrees **over
the integers** with the number of \(a<b,\ ab=N\) with
square gcd. Its parity gives the same answer as \(C(N)\).

## Why a fixed congruence filter on unscaled coordinates fails

Take
\[
 \alpha=8335+1568\sqrt2,\quad \pi=9505+144\sqrt2,\qquad
 p=64554977,\quad q=90303553 .
\]
Trial division verifies that their respective norms \(p,q\)
are primes above \(2^{25}\). At \(p\) the cone contains
just \(\alpha\). At \(p q^2\) it contains exactly
\(\alpha\pi^2,\ q\alpha,\ \alpha\bar\pi^2\), as direct
substitution checks all three and \(\tau(pq^2)/2=3\).
Their contents are \(1,q,1\). They are all congruent to
\(\alpha\) modulo 144. Both norms are \(2\bmod9\) and
\(1\bmod16\). The full histogram of the triples
\((N,x,y)\bmod144\), with multiplicities taken modulo two,
therefore agrees, while square-content parity differs.

For any fixed modulus \(M\), hold this \(\alpha\) fixed and
choose a prime element \(\pi=U+V\sqrt2\equiv1\bmod M O\)
with \(0<V/U<\eta\), for a sufficiently small fixed
\(\eta>0\). Such elements exist with arbitrarily large norm
by applying Mitsui's theorem in dilates of an open convex box
inside that sector. The volume grows quadratically and the
fixed-modulus error is of smaller order. The sector lies
strictly in the cone above, so an inert prime ideal of
square norm cannot occur. Its totally positive generators
are rational primes times powers of \(3+2\sqrt2\), all
outside the open cone. Exclude the ramified prime and \(p\)
by taking large norm. As \(V/U\) tends to zero both products
with \(\pi^2,\bar\pi^2\), after dividing by \(U^2\), tend
to \(\alpha\) inside the cone. The same three-to-one
collision follows. This rules out a function of any finite
set of these mod-two residue histograms on general split
norms, by taking the lcm of their moduli. Realization on
the finite line is a separate question.
[Mitsui's theorem as stated by Kai, Theorem 1.2.1](https://arxiv.org/pdf/2209.11816#page=2)

## Coordinate evaluation without a gcd or a factor list

To fix the sign of the odd first coordinate, replace \(x>2y\)
by \(|x|>2y,\ x=1\bmod4\). The sign change gives exactly
one signed choice for each positive \(x\). Let
\[
 H=\lfloor N^{2/7}\rfloor,\quad
 X=\left\lfloor\sqrt{2N}/h\right\rfloor,\quad
 Y=\left\lfloor\sqrt{N/2}/h\right\rfloor .
\]
For \(1\le h\le H\) odd, use the box \(|x|\le X\),
\(1\le y\le Y\). The norm equation forces \(y\) even
when \(N=1\bmod8\), odd when \(N=7\bmod8\). Put
\[
 r=\max(1,\lceil 2\,{\rm bitlength}(Y)/3\rceil),\quad
 M=2^{2r+1},\quad D=2^{r+1},\quad
 u=N(h^2)^{-1}\bmod 2M .
\]
For each allowed \(1\le y_0\le\min(D,Y)\), take
\(y=y_0+Dj\). Solve \(x_0^2=u+2y_0^2\bmod2M\)
with \(x_0=1\bmod4\), uniquely modulo \(M\).
Writing \(x_0=1+4w\) gives
\[
 w+2w^2=(u+2y_0^2-1)/8\bmod M/4 ,
\]
with odd derivative and one solution modulo two. The
entire section has the affine form
\[
        x=x_0+2y_0 D x_0^{-1}j \pmod M .
\]
Squaring verifies the linear term modulo \(2M\) and
\(D^2=2M\) kills the quadratic error. The unique root
condition proves the converse. Two Euclidean floor sums
count the box hits of any prefix of this progression.
Bisecting nonempty prefixes recovers individual coordinates.
Test the exact integer equation and the strict cone at
each hit. All inverses used here are odd residues modulo
powers of two. For \(h>H\), enumerate the smaller cone
with bounds \(X,Y\) evaluated at \(H+1\), using positive
\(x\). Test \(h=\lfloor\sqrt{N/(x^2-2y^2)}\rfloor\)
by the exact equation. The evaluator can stream its
parity, retaining only the current section and recursion
stack. The replay stores the small output lists to check
the bijections.

### Cost of the sections

Set \(T=\sqrt N/h\). There are \(O(T^{2/3})\) prefixes
at one small scale. For any reported box hit the nonzero
signed norm is \(u\bmod 2M\) and has absolute value
\(O(T^2)\), giving \(O(1+T^2/M)\) possible norms.
For each norm \(v\) there are at most \(\tau(|v|)\)
ideals, each contributing \(O(1+\log T)\) generators
in the box. Both embeddings are \(O(T)\) and therefore
bounded below in magnitude by \(|v|/O(T)\). Multiplication
by the fundamental unit changes the first magnitude by
a fixed ratio. This bound covers negative norms and
unreduced generators produced before the cone filter.
The divisor bound and polynomial costs in the bit length
give, for every fixed \(\epsilon>0\), a total of
\[
 O_\epsilon\left(N^\epsilon
 \left(\sum_{h\le H}(\sqrt N/h)^{2/3}+N/H^2\right)\right)
                 =O_\epsilon(N^{3/7+\epsilon})
\]
per input. The literal scan over all scales and second
coordinates takes \(O(\sqrt N\log N)\) probes.

For the target let \(b=4k+1\), so \(N>2^b\), and put
\(j=\lfloor2b/7\rfloor=94912238\). Every odd \(h\)
in \([2^{j-1},2^j)\) is covered. There are \(2^{j-2}\)
such scales and \(Y\ge2^c,\ c=(b-1)/2-j=71184178\).
Each has at least \(2^{\lfloor2c/3\rfloor}\) prefixes,
even with the minimum of \(D,Y\) in the loop. The
implemented procedure therefore constructs at least
**\(2^{142368354}\) prefixes per label**. A stream of
one bit per prefix at 320 decimal GB/s would require over
\(2^{142368287}\) years. This bound concerns the stated
loops. It does not price an implicit coefficient oracle.

## Replay and decision

Run [quadratic_line_content_theta.py](quadratic_line_content_theta.py)
with the [one-thread command](quadratic_line_supply.md).
The direct-root replay gave 69,904 checks, with 47,168
errors after suppressing the slope. The 390 small split
inputs, including \(17\cdot7^4\), gave 854 rotation
orbits and 538 reflection-fixed orbits. All coordinate
lists agreed with the direct scan. Omitting content gave
11 errors against square-content parity, while requiring
primitive coordinates gave one. The latter removes the
false mark at \(17\cdot7^4\).

The seven small lines had 134 labels, three imprimitive
inputs and 17 imprimitive cone representations. There
were 1,584 rotation orbits, 402 fixed orbits and 63
matching wrapped parities. The section replay generated
9,419 scales, 398,847 prefixes including 299,409 empty
ones, 1,020,606 floor sums and 109,801 box hits for 401
small-scale solutions. The 28,143 large-scale probes
recovered one additional solution. The sections used
1.065 CPU seconds. The literal 1,425,540 probes used
0.201 seconds. The final low-priority M4 run took
1.66 CPU seconds, 1.69 wall seconds and 59,473,920 bytes
peak RSS. The first replay used 1.66 CPU seconds.

The tests establish finite arithmetic agreement with
separate integer and ideal counts. They used no predictive
holdout, training, accelerator, target-size powers or
cloud resources. There is no measured discovery gain.
For this family the [conditional direct cost](quadratic_line_cubes.md)
is 364,394–601,461 T4-years for 50% including proof and
independent replay. Even one label exceeds the entire
acquisition allowance on the explicit section method.
The remaining question is whether the scaled cone series
admits a direct aggregate evaluation over the queried
slopes, avoiding both the scale loop and the large
coefficient scan.
