# A complex measurement of the first isolated prime

The [sparse graph](proth_cm58wraplogprune.py) recovered the first
prime on the 13 reduced lists at odd exponents from 7 through 31.
At exponent 31 it retained 14,828 vertices out of a residue group
of size \(2^{31}\). Direct Proth tests were faster. At the full
exponent the correction from the saved sieve is computed below.
The main coefficient is still unknown.

## Recovering an index

In the [wide progression](proth_cm58wraplogroot.md) put
\(M=332192807,\ D=3\cdot 2^M,\ a=1+2^{M+1},\ Z=2^{28}\),
\(n_i=a+iD,\ x_i=n_i/D,\ s=20+94000\,\mathrm i\).
Use formal Dirichlet multiplication and take
\(A_D=\sum_{r<D}[r]\) over positive integers with no prime
divisor through \(Z\). Evaluate its logarithm by substituting
\([r]\mapsto r^{-s}e_{r\bmod D}\) in the residue group algebra.
Extract the coefficient at \(a\) and scale by \(D^s\).

For \(1\le i<Z\) the coefficient at ordinary integer \(n_i\) in
\(\log A_D\) is minus one on rough composites and zero otherwise.
This follows from the [finite logarithm identity](proth_cm58wraplogmellin.md).
The position \(i=0\) has divisor 97. Adding the sum of \(x_i^{-s}\)
over the original trial survivors thus leaves the prime terms and
a tail. Deeper exclusions must still contribute to this correction
because \(A_D\) uses exactly the original cutoff.

The [spiral decoder](proth_cm58wraplogspiral.py) uses magnitude
to identify the winding number, then angle to locate the index.
For a single leading term \(x^{-s}\), the log radius divided by
\(-20\) gives \(\log x\), and the negative phase gives
\(94000\log x\) modulo \(2\pi\). For a perturbation of relative
size at most \(e=0.000597\) and \(x<74711040\), the winding error
is bounded by
\(-94000\log(1-e)/20+\arcsin(e)<2.808<\pi\).
The resulting index error is at most
\(74711040(\exp(\arcsin(e)/94000)-1)<0.475\).
These are conditional statements. Nearby primes can violate the
perturbation hypothesis. Any recovered number still needs a
primality proof.

## The projected derivative and its cost

Set \(U=A_D-1\) and
\(V=\sum_{1<r<D}[r]\log r/\log D\) with the same factor cutoff.
Use \(V/(1+U)\) in place of \(\log A_D\), before multiplying by
\(D^s\). Each coefficient gains the factor
\(\log n/\log D\), including in the correction.
For products below \(C=2^{351992411}\), 24 successive factors
\(1+(-U)^{2^j}\), \(0\le j<24\), suffice for the geometric inverse
since \(Z^{2^{24}}>C\). The replay uses 47 products including
squarings. With exponent \(9/8\), the absolute Dirichlet mass of
\(U\) is bounded by \(8Z^{-1/8}<0.708\) and that of the expanded
derivative by 3. This bounds the scaled truncation error by
\(3(74711040D)^{20} C^{-151/8}<3\cdot2^{-48}\).

Keep a unit residue \(r\) when \(r(a/r\bmod D)<C\), using
the least positive representative of the complement. A product
edge from \(u,v\) survives when
\(uv(a/(uv)\bmod D)<C\). For any formal word of product below
\(C\) and residue \(a\), reducing subproducts to their positive
residues can only decrease these sizes. The chosen binary
parenthesization therefore retains every such word. Arithmetic
at reduced precision in the replay uses midpoints. Independent
factor enumeration and a divisor recurrence retaining interval
radii agreed at odd exponents 7 through 17.

Every unit \(1\le r<C/D=2^{19799604}/3\) is necessarily a
vertex, even before inspecting the actual complement. One in
three consecutive integers on average is a unit modulo \(D\).
This forces **more than \(2^{19799600}\) vertices** for this
graph. Faster graph construction alone cannot make it feasible.

## Completed full-size correction

The [ball arithmetic replay](proth_cm58wraplogcorrection.py)
read all 23,300,718 positions from the original sieve, with 544
endpoint checks against independently evaluated powers. The
SHA-256 of the ordered indices as little-endian uint32 is
`d466556e1ece665e1ef3b0ffbb0197152d4fd9891ff5ab25162f5bac83bd5dae`.
It used 35.50 CPU seconds on one thread. The two values below
are pairs of real and imaginary integer numerators over
\(2^{580}\), in ordinary and derivative order.

~~~text
17861364704743652041722309476948255742691864663676861927495882279198399844614760434966240297189357885961662921133693103786183394141282215648589753485768365
75884680951591749804124875143033441322824071022330565095502393212751697387899169258354292724273686378188142622063808674838369085174429666669929478877403156

17861364880727142383873912344652719781901417173480600215542970550957882029509072356421171728838558304988700376925143636798225016348456013730289173615285105
75884681699266114099774809792402114058803294488823745229092647174144721604923449355197528057869691274423618832817684238216624510511382089761051002549770988
~~~

After multiplying errors by \(74711040^{20}\), the respective
bounds are \(4.26\cdot10^{-18}\) and \(1.50\cdot10^{-18}\).
Replacing \(x_i\) by \(i+2/3\) contributes less than
\(2^{-1000}\) in the same units. These numbers contain the
known survivor contribution only. Neither supplies the missing
residue coefficient or a new prime label.
