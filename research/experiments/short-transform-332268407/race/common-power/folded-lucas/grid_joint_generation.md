# A paired Euler test on two Gaussian norms

A single Gaussian powering sequence tests two distinct integers, and one zero
comparison certifies both. In [1,394 small pairs](grid_joint_generation.py)
it identified 15 double hits, 213 single hits and 1,166 double misses.
The exact reduction already costs the combined width of the two candidates.
Even preserving just the joint pass bit gives the same bound for universal
additive carries. This rules out a saving from this particular sign symmetry.

## The candidates

Take an odd positive t and an integer h with
\((t+1)^2<2^{h+1}\). Put \(u=t2^h\) and require \(u\equiv\pm2\bmod7\).
Set
\[
 N_s=1+2u(u+s),\quad \pi_s=1+s u(1+i),\quad s=\pm1.
\]
These are the two norms in the [Sophie Germain identity](proth_eta_quartic.md).
They are coprime since they are odd, coprime to u and differ by \(4u\).
For each sign,
\[
 N_s\text{ prime}\quad\Longleftrightarrow\quad
 7^{u(u+s)}=-1\bmod N_s .
\]
Indeed the two residues modulo seven are 5 and 6, both nonsquares.
Both labels are 1 modulo four, so quadratic reciprocity and Euler's
criterion give necessity.

For sufficiency, at every prime divisor the order of seven is divisible
by \(T=2^{h+1}\) since \(u(u+s)\) has exactly h powers of two.
A composite would therefore be \((1+aT)(1+bT)\) for positive integers
a and b. Comparing coefficients,
\[
 a+b+Tab= Tt^2/2+st .
\]
Since \(t<T/2\), we have \(ab\le(t^2-1)/2\). Hence
\(a+b\le ab+1\le(t^2+1)/2<T/2-t\).
But the least positive residue of \(a+b\) modulo T is \(T/2+st\),
a contradiction.

## One joint endpoint

Use Gaussian arithmetic modulo
\(\Pi=\pi_+\pi_-=1-2iu^2\). Compute
\[
 B=7^u,\qquad A=B^u,\qquad J=-u(1+i),\qquad
 E=(A+1)(B+1)+J(A-1)(B-1).
\]
The residue of J modulo \(\pi_s\) is s. Consequently
\(E=2(AB+1)\bmod\pi_+\) and \(E=2(A+B)\bmod\pi_-\).
As B is a unit and each \(\pi_s\) is primitive, these are the two
Euler tests above. In particular **both labels are prime exactly when
\(E=0\bmod\Pi\)**. Separate reductions of E return both individual bits.
For \(u=320\) the result certifies 204,161 and 205,441.

## A limit even for the Boolean result

The index of \(\Pi\mathbb Z[i]\) is \(V=4u^4+1=N_+N_-\).
An integer is divisible by \(\Pi\) exactly when it is divisible by V,
since the Gaussian generator has real part one. Thus integer states
alone attain all V classes. Conjugating the result changes the modulus.

Suppose a reduction rule can add a fixed Gaussian carry to A for
arbitrary A,B while preserving just whether E vanishes. Taking \(B=1\)
makes \(E=2(A+1)\), so applying the rule at \(A=-1\) forces the carry
to lie in \(\Pi\mathbb Z[i]\). Even at any earlier stage of the
powering, on a pair of primes a universal additive carry preserving
the final joint pass bit must lie in that same ideal. To see this,
consider the preimage of the pass set at a stage of left-to-right
binary powering, fixing the saved B during the second power. It contains
the true intermediate value. During the first power a variable state
z gives \(B=c z^{2^r}\) with c a unit and r the remaining squarings.
In the field of \(N_s\), a nonzero z passes only if
\(B^{u+s}=-1\). This cannot hold for every nonzero z. Otherwise
cyclicity forces \(2u(u+s)\mid2^r(u+s)\), hence \(2u\mid2^r\),
impossible since \(r\le\lfloor\log_2 u\rfloor\). In the second
power the projection of the pass set excludes zero since the saved B
is a unit. A nonzero additive period in either field would fill that entire
field by repeated translations. Thus the carry is zero
in each field. This argument allows different carry lattices at each
stage. It concerns universal reductions, leaving specialized identities
along a fixed orbit open.

Requiring conjugation to act on the reduced Gaussian states further
forces the carry lattice into \((\Pi)\cap(\bar\Pi)=(V)\), of index
\(V^2\), since \(\Pi+\bar\Pi=2\) and V is odd. This extra cost applies
to retaining arbitrary Gaussian states with a well-defined conjugation.

## Scale and replay

Take \(h=166096405\) and \(t=15+70j\) or \(55+70j\) for
\(0\le j<1250000\). They give five million distinct candidates.
Indeed \(2^h=2\bmod7\), the t bound holds, and the intervals
\([N_-(u),N_+(u)]\) are disjoint for successive u differing by more
than one. Each label exceeds \(2^{2h+1}>10^{100000000}\) by
\(2^{28738}>10^{8651}\) and \((2h+1)8651>100000000\cdot28738\).
The joint state needs over 664,385,622 bits. Each binary power takes
\(h+\lfloor\log_2 t\rfloor\) squarings plus the nonleading set bits
of t in multiplications. Both powers together still require at least
332,192,810 squarings at the combined width.

The replay uses \(5\le h\le42\) and odd multiples of five below 2,000
meeting the bounds. For each endpoint it compares Gaussian reduction,
integer modular powering and FLINT primality. The minus-only and
plus-only counts were 89 and 124. The large family was checked by
inequalities alone and its prime count is unknown.

~~~sh
rtk proxy nice -n 19 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B grid_joint_generation.py
~~~
