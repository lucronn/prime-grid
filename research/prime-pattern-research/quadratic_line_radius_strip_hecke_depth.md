# How far do the successful order-nine screens transfer?

## Protocol · 2026-12-19

Use the four [simultaneous raw screens](quadratic_line_radius_strip_hecke_nine.md)
that work on all nine sign classes modulo 27. Let \(R\)
be the product of the specified prime powers and \(Q\)
its radical. At \(A=8mR\) use the first positive
\(m=2\bmod3\), coprime to \(Q\), such that \(A=4\bmod9\).
The row with \(N=A-3u^2=1\bmod81\), odd \(u>0\),
\(N>0,\ (u,Q)=1\), should have zero marked parity.
An additional digit gives the test \(N=1\bmod243\).
Evaluate directly at this target and also check the
coarser answer on the cheaper products. Reject universal
transfer of a screen on the first nonzero finer class.

For each of the two cheapest products, if the target bit
vanishes, test the other two children and up to three
subsequent compatible indices until a failure is found.
For the other two products, use just the first index,
testing the target first. Use a short timed sample before
the largest row, aiming for at most a few M4 CPU seconds.
If necessary substitute exact cheap compositeness
witnesses before invoking divisor counts. Check fixed
prefixes with independent trial division or a second
exact implementation. No prime-rate fitting or production
coefficients.

## All four fail at the next digit

At positive \(N=13\bmod24\) use the exact bit
\(f(N)=\tau(N)/2\bmod2\). The three children of 1 modulo
81 are \(1,82,163\bmod243\). The table gives the number
of one bits in each child. Only their parity matters.

| \(R\) | \(m\) | 1 | 82 | 163 |
| --- | ---: | ---: | ---: | ---: |
| \(1321\cdot2203^2\) | 5 | 607 | 571 | 600 |
| \(1321\cdot2251^2\) | 2 | 328 | 294 | 336 |
| \(1321\cdot2251^2\) | 11 | 529 | 490 | 465 |
| \(7^3\cdot1321^3\) | 5 | 3,551 | 3,624 | 3,529 |
| \(43^9\) | 5 | 58,015 | unqueried | unqueried |

Each product gives **odd parity at one modulo 243**
at one of these indices. Each complete three-child
row has an even total, as predicted. At \(43^9\)
the single odd child already disproves the proposed
transfer. The [order-nine identity](quadratic_line_radius_strip_hecke_nine.md)
implies exactly one of its two siblings is also odd.

For every product, a universal annihilation on **all**
unit sign classes at any finer ternary precision would
imply this target bit was zero by summing descendants.
Thus the order-nine result is sharp in depth for uniform
raw cancellation by these four choices. The examples
are unrestricted raw centers. They leave open an identity
confined to special centers, a single prescribed deeper
descendant, or an interaction with an additional screen.

### Exact inexpensive checks

Since \((A-N)/3=1\bmod3\), its square roots modulo 81
are one sign pair. For odd \(u\) choose one root modulo
162 and enumerate the entire signed interval. Exactly
one sign of each eligible positive parameter is visited.
On the two smallest products a separate unsigned
positive enumeration checked all three children together.

At \(A=40\cdot43^9=20103704477473720\) the selected
root is 29 modulo 162. The [sieve](quadratic_line_radius_strip_hecke_depth.py)
assigns a label to its first divisor \(q\le B\) by
the two roots of \(3u^2=A\bmod q\), including the
zero-root case, where \(B^3>A\). Remove \(43\mid u\).
The 987,128 retained positions break down as follows.

* 846,642 with \(q\parallel N\). Then \(f(N)=1\)
  exactly when \(N/q\) is square.
* 54,493 with \(q^2\mid N\). Use the exact divisor count.
* 85,993 without such a divisor. A composite mark
  would require \(N=r s^2\) with prime \(r>B\) and
  \(s>B\), contradicting \(B^3>A\). A deterministic
  primality check is exact here.

A direct count on the first 512 signed positions agreed.
All children of the smaller products use direct divisor
counts. The four prime-power products correspond to the
valuation screens, with every multiple of a screen
prime removed. These are deterministic counterexamples.
Sampling error and yield estimates do not apply.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_hecke_depth.py
~~~

An independent C11 calculation used positive parameters
29 and 133 modulo 162. It found 493,565 and 493,563
retained positions with 29,062 and 28,953 marks. It
sieved through 272,000, stripping even valuations and
resolving a first odd valuation by its exponent and a
square test. Of 95,487 residuals, 58,015 were prime,
using deterministic strong-prime bases 2 through 23
at prime arguments in that base list. This covers the
full range below \(2.02\cdot10^{16}\). There were
51,367 unscaled primes and 6,648 composite marks.
The main replay, pilot and independent check including
ephemeral compilation used 1.41, .16 and .51 M4 CPU
seconds and 1.52, .20 and 1.55 wall seconds, with
53,854,208 bytes peak RSS. No GPU, cloud or fitting.

## Further test · does adding more auxiliary primes suffice?

Use the exact \(p,e,D\) of the [in-band construction](quadratic_line_radius_strip_cofactor.md).
Seek a rigorous counterexample to **uniform** raw cancellation
on all the finer sign classes below its one-modulo-81 class,
even with the \(p^{2e}\) comparison, full sieve and more
auxiliary screens. Use small representatives of the center
CRT with cofactor one and price how many additional bits
the counterexample tolerates. This tests an identity
across all positive centers with the indicated valuations.
The test does not assume those small representatives
meet the production size band. Check the exact CRT
and both row contributions at reduced wheel depths and
both exponent parities.

### A uniform obstruction with 31 million extra CRT bits

Take \(p=51200101,e=2161856,D=3^{69863443}\).
In addition to \(43^9\) allow any finite set of distinct
prime powers \(q^{b_q}\) with \(q>2^{24}\), \(q\ne p\),
\((-3p/q)=1\), subject to
\(\prod_q q^{b_q+1}\le2^{31000000}\). Demand exact
valuations at all of them and remove \(q\mid u\) at
each. This local feasibility condition is necessary for
centers \(p^{2e}(p+3v^2)\) divisible by \(q\).
The following obstruction applies to **every** such
list, including the empty one.

Use \(y=1\) and the same CRT as the cofactor construction
at \(2,3,p\) and every prime through \(2^{24}\), including
the exact nonlift at 43. For each extra prime lift a
root of \(p+3v^2=0\bmod q^{b_q}\), with derivative
\(6v\) a unit, and choose a nonlifting next digit.
Take the least positive simultaneous representative.
For \(P=P_{24}\), the period bound gives
\[
 v<24pP43^9\prod_q q^{b_q+1}<2^{55286730}.
\]
The [scale bounds](quadratic_line_radius_strip_cofactor.md)
give \(p^e<2^{55364370}\). Consequently
\[
 k=p^ev,\qquad A=p^{2e}(p+3v^2),\qquad
             k<\sqrt{A/3}<2^{110651101}<D .
\]
In the sign class \(u=\pm k\bmod D\) the only positive
parameter below \(\sqrt{A/3}\) is \(k\). This parameter
is a unit at 3, 43 and every extra screen prime.
Its label is \(p^{2e+1}=1\bmod81\). The raw upper
row has bit \((e+1)\bmod2\). The scaled lower row
has the single parameter \(k/p\), label \(p^{2e-1}\)
and bit \(e\bmod2\). Their difference is one.

Thus even a simultaneous screen at those exact valuations
and the actual \(p^{2e}\) cannot give zero raw difference
uniformly on **all** fine sign classes above one modulo
81. The witness obeys the full small-factor sieve and
the chosen valuation at \(p\). It is below the prize
band and the pure-power label fails the full ternary
proof class. An argument depending on that specific
class, large size or the extra cofactor could still work.

The added check uses wheel cutoffs 43 and 127, three
extra feasible primes at each, exact valuations one to
three and exponents one to four. All 72 comparisons
matched direct divisor counts. Running just the added
function used .12 M4 CPU seconds, .23 elapsed seconds
and 29,147,136 bytes peak RSS.




