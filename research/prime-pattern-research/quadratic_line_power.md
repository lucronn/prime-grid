# Sparse quartic reduction and shared powers

## Protocol · 2026-12-18

Test the next experiment in the ledger against
[the real line](quadratic_line_start.md). Use the
same \(k=83048208,\ K=2^k,\ A,D,r\), now taking
\[
 L=2^j,\ X=K/L,\quad L/8<m<L/4\ (m\ {\rm odd}),
 \quad \sigma=\pm1,\quad b=\sigma-mX,\quad c=b-K .
\]
Use \(j=256\) for the short variable multiplier.
Also check how the reduction changes at
\(j=27682734\), the old shift. Recheck the
valuation, exact proof and price, including
exponent sparsity. Use identical odd screening
and both gcds. The supply and small-transform
replays are separately declared by the
prime-researcher agents. No labels for training.

1. Normalize the known generator by units to
   \(\Gamma=1+XW\). Test the inverse and
   coefficientwise centered Montgomery reduction
   at radix \(R=1024K\), with signed binary
   powering. Bound all coordinates, count the
   genuine long squares, nonshift products, stored
   digits and setup. Check whether initialization
   and final comparison need a long reciprocal.
   Compare every state and both outcomes against
   independent scalar arithmetic. Require a proof
   for every shortcut used to exclude a candidate.
2. Use \(j=5,6,7,8\) at \(k=4j+8,6j+12\),
   both signs and all odd \(m\) in range. In
   addition take \(j=12,k=46\) with both endpoints
   and a middle value. Test initial reduction,
   random bounded vectors with a fixed seed and
   every square, signed bit correction and final
   equality in the deterministic test. Include
   rejected inputs in algebraic tests. Verify
   primality in small controls with FLINT and
   plant a passing example if needed. Test
   folded carries and the degree of a fixed
   carry branch over exact integer polynomials.
3. On a single sign and a block of \(2^{25}\)
   consecutive odd parameters, price sharing by
   affine quotient updates, polynomial or rational
   lifts, and a common odd exponent. Try to prove
   a lower bound on compressed states by evaluating
   the entire progression at the zero of its
   linear generator. Require the claimed restriction
   to apply to the actual finite sample, including
   overlapping integer norms if the principal
   ideals are still coprime. Test with shared
   rational transitions and controlled counterexamples,
   including nonunit denominators. Do not apply an
   exact arithmetic lower bound to arbitrary predictors.
4. Check all small pairs for the resultant
   bound on the odd parts of the exponents. Use
   both a literal LCM and a positive control with
   a smaller odd seed. Check randomized-base
   coverage on tiny verified primes. Include CRT
   state size, candidate recovery, and the cost of
   proving and independently replaying one result.
   Compare cheap coefficient and common-exponent
   approaches with the required improvement under
   the same unmeasured T4 model. Retire a pure
   constant gain before larger experiments.

Use RTK one-core, small exact integers and the
existing local packages. No GPU, cloud service or
target-size power.

### Refinement before the sharing and seed controls

Work on the two signs at \(j=10,k=48\) with
all odd parameters in range, miniature wheel through
127 and both gcds. Test differences of the ideals by
the norm of the fixed slope. Evaluate candidate
rational functions both directly in each scalar
quotient and at the common linear zero, with
denominators, vanishing factors and extra multiples
of the generator. Plant a nonzero defect supported
on exactly half the slots by a product of the
corresponding generators. Price this explicit
interpolation. Check the short-digit reuse
criterion for common inputs with several valuations,
including high carry variation. For the odd part
include every pair on each sign and the small
prime \(N=449\) as a fully exhaustive randomized-base
control. Check the resultant symbolically and by
integer gcd. Verify the 52-step height claim and
common-exponent price by small integer bounds
on bit lengths.

## The short parameter and proof

For both signs keep the [real generator and sieve](quadratic_line_start.md).
Set \(P=L^2-2Lm-m^2,\ T=L+\sigma(L+m),\
H=2L^4-P^2,\ J=L^2+2T^2\). Then
\[
 d=PX^2+2TX,\qquad N=1-4JX^2-8PTX^3+2HX^4 .
\]
Here \(P,T,H\) are odd, \(7L^2/16<P<47L^2/64\),
\(L^4<H<2L^4\), and \(|T|<9L/4\).
The small endpoint shifts \(\pm1\) keep \(b\)
in the prescribed interval. In particular
\(2K^4<N<4K^4\), \(v_2(d)=k-j+1\) and
\(v_2(N-1)=2(k-j)+3\). For \(j=256\) the last
value is 166,095,907. The
[parameter supply proof](quadratic_line_supply.md)
checks the full wheel through \(2^{25}\), both
primitive gcds and the cost of choosing starts.

For a prime the [reciprocity argument](quadratic_single.md)
gives \(2^{(N-1)/4}=-1\bmod N\).
Conversely this congruence forces every prime factor
to be one modulo \(F=4X^2\). With \(k\ge3j\),
\(N<F^3\), so a composite would be
\((1+Fi)(1+Fl)\) with \(i,l>0\).
For \(k\ge4j+5\) this is impossible:
\[
 \frac{N-1}{F}=\frac{HX^2}{2}-2PTX-J,\qquad
 \left(\frac{N-1}{F}\bmod F\right)
       =7X^2/2-2PTX-J\in(3X^2,4X^2).
\]
Indeed \(H=7\bmod8\), \(X\ge32L^3\) and
\(2|PT|<4.5L^3\), \(J<12L^2\).
But \(il<N/F^2<L^4/4\) implies
\(i+l\le il+1<3X^2\). Thus one congruence
suffices for the target. Where only the weaker
size premise holds the usual integral discriminant
check is available. Independently recheck the
parameters, input, size and complete congruence
before claiming a prime.

The exponent is
\[
 E=(N-1)/4=H\,2^{4(k-j)-1}-PT\,2^{3(k-j)+1}
                      -J\,2^{2(k-j)} .
\]
Use the binary digits of each small coefficient
with its own sign. This avoids the long borrows
of an unsigned encoding. At \(j=256\) the blocks
are disjoint. Their total length is bounded by
\(9j+12=2316\) bits. From the leading bit this is
**332,192,831 squarings** and at most 2,316 cheap
corrections. A negative digit halves the residue
after adding \(N\) if odd. The signed identity
also works in ordinary scalar arithmetic. At
\(j=27682734\), \(v_2(d)=55365475\) recovers
the earlier shift. The neighboring exponent blocks
can overlap there and require carries. The
short-multiplier advantage is specific to small \(j\).

## One affine inverse, exact bounded arithmetic

In the [real field](quadratic_real_companion.md) use
the integral basis \(1,\theta,t,\theta'\), where
\(t=\sqrt2,\theta^2=2+t,\theta'=(t-1)\theta\).
The original generator is
\[
 (1+\theta')(1+c\theta+K\theta^2).
\]
Divide by the two units \(1+\theta'\) and
\(1+\sigma\theta\), each of absolute norm minus
one. Since \(\theta/(1+\sigma\theta)=\sigma t-\theta'\),
this leaves
\[
 \Gamma_m=1+XW_m,\qquad
 W_m=\sigma L\theta-T(t-\sigma\theta'),\qquad
 W_m=W_0+mU,\qquad U=\theta'-\sigma t .
\]
Here \(N(\Gamma_m)=N,\ N(W_m)=2H,\ |N(U)|=2\).
The norm statements follow by expansion, or by
the leading coefficient in \(X\) for \(W_m\)
and in \(m\) for \(U\). The [known residue map](quadratic_line_start.md)
annihilates \(\Gamma_m\) and sends one to one.
By equal indices the quotient is exactly
\(\mathbb Z/N\), also for the accepted composites.

All coordinate bounds below use the maximum
absolute coefficient. The multiplication table
gives \(\|vw\|\le7\|v\|\|w\|\), and conjugation
permutes the last three coordinates up to signs.
We have \(\|W\|\le9L/4,\ \|\Gamma\|\le9K/4\).
Multiplication by \(W\) needs only shifts, additions
and multiplication of four coordinates by the
same \(j\)-bit \(m\). Take \(R=1024K,\ Y=R/X\).
Since \(k\ge2j+10\), \(R\mid X^2\), so the
Montgomery inverse modulo \(R\) is just \(1-XW\).

### Reduction with a short second digit

Represent \(z\) by \(M=Rz\bmod\Gamma,\ \|M\|\le32K\).
For \(P_*=M^2\), use centered residues in each
coordinate and form
\[
 P_0=[P_*]_X,\quad P_1=(P_*-P_0)/X,\quad
 C=P_1-WP_0,\quad q_1=[C]_Y .
\]
The reduction is exactly
\[
 M'=\frac{C-q_1}{Y}-\frac{X}{Y}Wq_1
    =\frac{P_*-\Gamma(P_0+Xq_1)}R .
\]
The low digit \(P_0\) costs no multiplication.
The folded high digit \(q_1\) has just \(j+10\)
bits. The two products by \(W\) have operand
lengths \(k-j\) and \(j+10\) respectively against
the shared short multiplier, with four coordinates
each. At the old shift the variable multiplier
could itself have 27,682,734 bits.
The combined quotient digit has magnitude at most
\((R+X)/2\). Hence
\[
 \|M'\|\le 7(32K)^2/R+(63K/8)(1+1/Y)<16K.
\]
Doubling stays inside the input bound. To halve,
add \(\Gamma\) times the vector \(M'\bmod2\),
then shift. The result has magnitude at most
\((16K+63K/4)/2<16K\). This proves closure
for every signed bit. Direct multiplication of the
four coordinates and a split number-theoretic
transform are separate ways to supply \(P_*\).
[Independent transform and traffic checks](quadratic_line_ntt.md)

### Initialization and final equality

Write \(W^\#\) for the product of its other three
conjugates. Round
\(q=2048L W^\#/(2H)\) coordinatewise to the nearest
integer. Since \(\|W^\#\|<559L^3,\ \|q\|<2^{20}\),
the only division is by a number with at most
\(4j+2\) bits. Start with \(2R-\Gamma q\), whose
height is at most \(63K/8+2^{20}<8K\) in the
tested range. For the final test set \(V=M+R\)
and check \(\Gamma[V]_X=V\). Indeed any integral
quotient \(V/\Gamma=V\Gamma^\#/N\) has height
below \(7\cdot1056\cdot559/2<2^{21}\), which
is below \(X/2\). Its value modulo \(X\) is \(V\).
This checks the exact signed equality even when
the state has a noncanonical representative.

## Cost and controls

The [Montgomery replay](quadratic_line_power.py)
tested 126 cases, two primes and 18 gcd rejections.
All 24,226 reductions matched the full inverse,
including 1,008 seeded inputs. It checked 23,218
proof squarings, 19,780 scalar state comparisons,
all final signed tests and independent scalar
powers. The six \(k=46,j=12\) controls exposed
overlap between signed blocks. The replay merges
their carries and retains the inputs. The final
small exponents used 4,724 nonzero signed digits
against 8,554 ordinary ones. The 12 fixed-carry
polynomial tests are explained in the
[batch analysis](quadratic_line_share.md).

For comparison keep the previous **scalar**
6.6899224 ms per square and price each doubling
or halving at 1 ms. These are historical projections.
The old path charged a long upper bound for
doublings. The new count gives **25.721604 days**
per path by signed scalar powering. It does not
measure the speed of the new field kernel. Budget
75 days and 1 ms per raw index for \(2^{26}\)
indices, including sieving, arithmetic setup,
rejections, recovery and retries. At this reserve,
ten full trials and one independent replay fit.
A single proof and replay leave 237.780069 days
for selection. Batches or reruns exceeding the
reserve must be charged additionally.

At the [previous local-density endpoints](quadratic_line_start.md),
a sensitivity calculation gives 4,725,323 to
5,171,096 direct tests and **332,994 to 364,408
T4-years** with replay. These numbers apply the
same singular-factor scenarios at \(B=2^{25}\)
to the short parameter. The finite supply
calculation establishes many different candidates.
Prime frequency and independence on the new
progression are unverified. Even at the favorable
endpoint, the independent full-state write schedule
alone costs over 6,459 T4-years at 320 GB/s.
A cheaper reduction in isolation is inadequate.

The final M4 replay used 0.72 CPU seconds, 0.86
wall seconds and 60,342,272 bytes peak on one
low-priority core. Use the [one-core command](quadratic_prefix.md).
Pilots and independent checks were additional.
