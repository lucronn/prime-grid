# Can a binary carry preserve any fixed transform coordinate?

## Protocol · December 23, 2026

Use the eleven-field [parity carry](gfn_discovery_parity_grid.md)
and its signed projection guarantee. Work on the complete
guarded arithmetic interface. Give a deterministic predictor
the entire old input and square in one field, all input parity
bits, the multiplier, the table and the field parameters.
Repeat for all five S planes observed together. Look for a
single common observation whose possible next outputs have
full affine span over each observed field.

* For one field q use an even multiple of q just above the
  square root of S. For all S fields use the common even
  multiple \((d-2)S\). Check the uniform inequalities for
  both choices over the published parameter strip. Use sparse
  monomials and neighboring pairs in the negacyclic ring.
* On both public timing bases run the existing integer parity
  carry on short signed rings with both global draw extremes
  and a mixed table. Use multipliers one and three. Check the
  complete emitted digits, representatives in the observed
  fields, the signed seam and the modular rank of the images.
* Require full rank on every tested observation class and a
  counterexample if the unit property of the carry polynomial
  is removed. Reject any violated guard, rounding margin,
  predicted output or rank. A check on sparse legal inputs
  measures the universal identity, leaving the frequency of
  such inputs on particular trajectories open.
* As a stronger single-field check repeat around the square
  root of twice S. Require the same output parity for all
  witnesses as well as the same input parity.
* Use one low-priority CPU thread, no new candidate outcomes,
  devices, holdouts or campaign price changes.

## Extension after the sparse replay

The sparse run cleared the rounding bound with room to try
dense witnesses. For a single field choose the nearest even
multiple of q to \(\sqrt{2S}\) and allow every polynomial
with coefficients from −8 through 8. For all S fields try the
first even multiple of S strictly above \(\sqrt d S\), with
ternary coefficients and at most 1,500,000 nonzero entries.
Before rerunning, require uniform guard and rounding inequalities
at physical length, exhaustive sign-class counts in dimension
four, and exact integer carry checks on dense signed patterns
under all previous tables and multipliers. Count the number
of distinct outputs consistent with one observation. Report
only an information bound for reconstructing a whole image.

## Result

**Zero fixed root coordinates can bypass the carry by exact
same-field reuse on the guarded domain.** At one identical
observation the possible outputs span all \(n=2^{21}\) coordinates.
This holds separately in every field. It also holds in every S
field when the observer sees all five old S planes jointly.

For reconstructing an entire next field by an additional fixed-width
message, the [integer check](gfn_discovery_field_reuse.py) gives
these worst-case lower bounds.

| Information already available | Target | Additional bits |
| --- | --- | ---: |
| One old field, its square, input and output parity | Its next field | 8,572,030 |
| All five old S fields, their squares and input parity | Any one next S field | 3,323,886 |

Both statements allow arbitrary deterministic functions of the
listed observations, with the job parameters and the entire draw
table known. They cover field residues in any fixed invertible
linear representation, including complete transformed planes.
The bounds concern exact reconstruction for every guarded input.
An implementation can obtain information from the other fields,
stored integer digits, earlier history or noncanonical aliases.
The argument leaves those paths and the cost of processing the
additional information open.

## Carry identities and error budget

Use the published [binary carry](gfn_discovery_parity_grid.md#arithmetic-and-restart-checks)
in \(\mathbb Z[X]/(X^n+1)\). Write \(Jv=Xv\), so the coefficient
crossing index zero changes sign. Let \(C=dS\), \(Q=ST\),
\(H=C-J\), \(a\in\{1,3\}\) and \(c=x^2\).
The integer reconstruction has \(r=c\bmod S\),
\(b=(c-r)/S\), \(D=dr+Jb\). Consequently

\[
 e=aD-Hh=ad c-Hk,\qquad k=ab+h,\qquad
 k_i=\left\lfloor\frac{a c_i}{S}+
       \frac{a(Jb)_i}{C}+U_i+\delta_i\right\rfloor .
\]

Here \(4/65536\le U_i\le1-4/65536\). The
[integer projection](gfn_discovery_parity_check.py) bounds
\(|\delta_i|\) by the sum of the six-word mass divided by
\(2^{49}\), the absolute lift level divided by \(2^{25}\)
and \(3T/(C_{\min}(C_{\min}-1))\). Its mass is below
\(2^{32}\) and the level at most 13, so even the loosened
bound \(\epsilon=0.000008017\) suffices. The construction
allows any errors inside the bound. It uses no independence
between draws or steps. Each lifted S cofactor multiplier is
at most 13, with signed inverse magnitude below its prime,
so \(|r_i|<65S\).

At every S prime, \(H=-J\bmod q\). At each of the six T
primes, \(2n\nmid q-1\). Since n is a power of two, a solution
of \(C^n=-1\bmod q\) would have order \(2n\), which is impossible.
In either case H is invertible modulo q, by

\[
 (C-X)\sum_{i=0}^{n-1} C^{n-1-i}X^i=C^n+1 .
\]

The same identity holds at every transform root in a splitting
field. A shift alone cannot vanish at any such root either.

## Sparse witnesses of full rank

Use \(p=0\), \(X^j\), and \(X^j+X^{j+1}\) for \(0\le j<n/2\).
Each input \(x=mp\) below has \(|x_i|<C\) and
\(|c_i|\le2C^2<0.995Q\), using \(Q\ge5450C^2\).
Their input parity maps are zero because m is even.
The zero input also has zero output.

### Any single observed field

Fix \(t=1\) or 2. Take m to be the first multiple of \(2q\)
above \(\sqrt{tS}\). The entire old input and square modulo q
are zero for every p. From \(S\ge C_{\min}/662\) and
\(q\le1,103,626,241\),

\[
 0<m^2/S-t\le3u+u^2<2.453\,10^{-13},\qquad
 u=2q/\sqrt S .
\]

Every coefficient of \(p^2\) has magnitude at most 2, hence
\(|b_i|<70\). The sum of the perturbations in the floor,
excluding the draw, is at most
\(6(3u+u^2)+210/C+\epsilon<4/65536\).
Thus \(k=at p^2\) exactly, giving

\[
 e=ad(m^2-tS)p^2+atJp^2,\qquad
 e\equiv-atHp^2\bmod q .
\]

For \(t=2\) the entire output parity map is zero as well.
Monomial squares give every even position. Subtracting the
two endpoint squares from each neighboring pair gives twice
each odd position, with the last endpoint equal to \(-1\).
Since \(2atH\) is invertible, the outputs span the whole field
plane. Even \(p=1\) changes the value from zero at every root.

### All five S fields together

Set \(m=(d-2)S\). Now all five old S images vanish, and their
bounded inverse words are exactly zero. Thus \(r=0\),
\(D=(d-2)^2 S Jp^2\), and \(e=Jh\bmod S\).
The ideal argument of the rounding operation before the draw is
\(a(d-2)^2 Jp^2/d\). The rounded h differs by less than one.
Since \(344\le d\le662\), a zero entry stays zero and every
nonzero entry keeps its sign and has magnitude below 4,000.
Therefore the support modulo each S prime is exactly that of
\(J^2p^2\). Monomial inputs give one pivot at each even
coordinate. Each neighboring pair gives one new odd pivot
after removing its even components. This rank proof allows
the actual coefficients to depend on the complete table.

For either observation, a nonzero linear functional cannot be
constant on these outputs. Applying any fixed invertible
transform or any nonzero stored scale preserves the conclusion.

## Dense families and message size

### One plane, even with the new parity

Choose m as the nearest multiple of \(2q\) to \(\sqrt{2S}\).
For all \(p\in\{-8,\ldots,8\}^n\), set \(A=64n\).
Then \(|(p^2)_i|\le A\) and
\(\rho=|m^2/S-2|<1.227\,10^{-13}\) using \(u=q/\sqrt S\)
in the previous bound. We have \(8m<C\),
\(|c_i|\le A(2+\rho)S<S^2\) and \(|b_i|<3A+65\).
The remaining rounding margin

\[
 4/65536-\epsilon-3A\rho-3(3A+65)/C
\]

exceeds \(3\,10^{-6}\). The sparse \(t=2\) identity therefore
holds for this entire alphabet, with both parity maps zero.

Two equal output vectors would give equal squares modulo q.
Since \(2A<q\), the integer negacyclic squares coincide.
The polynomial \(X^n+1\) is the cyclotomic polynomial of
order \(2n\), irreducible over the rationals. In the quotient
field equality of squares implies \(p=\pm p'\). Conversely,
changing the global sign preserves the output residues. There
are exactly \((17^n+1)/2\) distinct next images. The ceiling
of the base-two logarithm gives the first bit bound.

### All five S planes

Let t be the smallest even integer strictly above \(\sqrt d\),
and take \(x=tS p\) with ternary p of support at most
\(M=1,500,000\). We have \(t<d\), \(|(p^2)_i|\le M\) and
\[
 1+2\epsilon<t^2/d\le1.23,\qquad
 \frac{|c_i|}{C^2}\le\frac{1.23 M}{344}<0.995\cdot5450 .
\]
Again \(r=0\), \(e=Jh\bmod S\), and
\(h_i=\lfloor at^2(Jp^2)_i/d+U_i+\delta_i\rfloor\).
Two distinct integer values of \((Jp^2)_i\) have pre-floor
arguments differing by more than one at the same draw.
The two rounded values remain distinct modulo every S prime
because \(|h_i|\le5,535,001<q/2\).
Each output therefore determines the integer square, hence p
up to a global sign.

The largest term of \(\sum_j\binom nj2^j=3^n\) occurs at
\(j=\lfloor2(n+1)/3\rfloor\le M\), with ties allowed.
There are at least \(3^n/(2(n+1))\) distinct outputs after
allowing both signs. The script evaluates both bit ceilings
by exact integer arithmetic.

## Replay and scope

The two public radices, lengths 8 and 16, two multipliers,
both extreme tables and a seeded mixed table gave 7,176 sparse
and 864 dense signed squares. The replay synthesized legal
inverse representatives using the original field scales and
ran the actual integer transport, projection and emission.
It checked 1,158,432 inverse words and 552 negative endpoint
cases. All 528 single-field and 120 joint-observation rank
tests reached the respective ring length. At \(q=17,n=8,C=3\)
the carry polynomial has a root at 3, and the rank dropped
to seven. Dimension-four enumeration gave 41,761 and 41
sign classes respectively.

The earlier [same-table overlap](gfn_carry_overlap.md)
and [affine reuse](gfn_carry_affine.md) bounds estimate
the probability of matches under trajectory conditions.
This deterministic test instead excludes a universal copying
identity on the arithmetic interface. It leaves trajectory-specific
shortcuts, adaptive field selection, joint cross-field routines
and alternative digit encodings open. It gives no lower bound
on transform arithmetic or campaign time.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_discovery_field_reuse.py
~~~

The final replay used 9.87 CPU / 10.35 wall seconds on one
low-priority thread, with 92,274,688 bytes peak RSS. The
initial sparse replay used 6.65 CPU / 6.68 wall seconds.
Small preliminary parameter checks were additional.
