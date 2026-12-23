# A prime family with a power-of-two theta index

Take \(r=166096393,\ b=27,\ e=2r+2b+1=332192841\).
Every query uses exactly the coefficient at \(2^e\). The candidates are

\[
       n_j=2^e-(1+2^r j)^2,\qquad
       |j|\le189812531,\quad j=3,5,9,11\bmod12.
\]

There are **126,541,688 distinct candidates** above \(10^{100000000}\).
The full sieve through 65,535 left 23,684,705 without small prime
factors. A single Lucas sequence gives a deterministic primality
test for each candidate. At most 29 parity queries find a hit if
either of two initial answers is one.

The [class-order bound](grid_sphere_order.md) proves that all
101,200,319 nonsquare small-prime parts in the sieve below give zero
parity. A [mirror search](grid_sphere_mirror.md) finds additional
shared factors among survivors. The [aligned grid gaps](grid_strip_alignment.md)
give the two progressions for each divisor. Extending them
[through 16,777,215](grid_strip_lift.md) leaves **15,797,851**
possible primes and **16,902,373** unresolved parity terms.
Reusing prime pixels from the [paired grid](grid_cube_cross.md)
eliminates 851 additional candidates and settles 70 known composites.
That left 15,797,000 possible primes and 16,901,452 unresolved terms.
The [full Prime Grid scan](grid_record_normscan.md) extended coverage through
536,838,145 and left **13,075,787 possible primes** and **13,989,325
unresolved terms**. The [coarse cell reader](grid_sphere_bucket.md)
extended screening to the end of the 29-bit interval. The two masks
gave 42 additional candidate exclusions and three parity determinations
on known composites, leaving **13,075,745 possible primes** and
**13,989,280 unresolved terms**. The [difference scan across exponents](grid_sphere_cross.md)
found another 809,077 composites and settled 56,957 old composite
terms. Its 12,266,668 survivors were pairwise coprime. The
[Lucas sign screen](grid_sphere_orbitsigns.md) eliminated 23 more,
leaving **12,266,645 possible primes** and **13,123,223 unresolved terms**.
Use grid_sphere_orbitsigns.remaining_labels() for the current signed indices.
The [shorter order bound](grid_sphere_shortorder.md) reduces verification
of a supplied trace from 166,096,392 to 83,082,900 modular squarings.
Generating the trace from seed four consumes the savings. A separate
[sparse seed test](grid_sphere_seedskip.md) produced a full-order
witness for one of 649 reduced primes.
The [shared Lucas recurrence](grid_sphere_sharedtrace.md) cuts the
product count in one dense full-list batch by a factor of 2.73.
The modulus still occupies over 509 TB. The [modulo-five tree](grid_sphere_oddprobe.md)
adds group equations and splits the survivors into 38 groups, each
with at least 244,508 members. The equations also involve outside
labels whose contributions remain unknown.

The [Pell coordinate filter](grid_sphere_pellfilter.md) gives
prime-count parity directly on this strip. Four horizontal counts
suffice for the first two questions. Building them by enumerating
the full sphere remains infeasible. Starting with eight groups
instead of two reduced missed nonempty strips from 80 to seven
on 384 larger controls with supplied parity answers.

The trial counts and probability model below use the original
cutoff of 65,535.

Under the independent rough-cofactor model below, the lower
probability of selecting a prime is **58.85%**, conditional on
obtaining the exact queries. The power-of-two target reduces the
index manipulation to even sections, but each first probe still has
algebraic degree \(2^{166096393}\) over the perfect theta base after
the first 166,096,396 sections. The prize-size bits remain unknown.
[Replay](grid_translate_family.py)

Two more ways to express each missing bit are a
[single coefficient of a trace product](grid_igusa_code.md) and a
[three-coefficient unit-root calculation](grid_igusa_witt.md).
The [scalar recurrence bound](grid_igusa_scalar.md) applies even
when tracking just one of these group answers. A
[three-block search](grid_sphere_rare.md) computes both on smaller
examples and compares the cost with direct Lucas tests.
The [lifted digit calculation](grid_code_inverse.md) drives the
full search on small instances. The [carry calculation](grid_carry_window.md)
proves cancellations in its first product reaching the target index.
The [cubic trace computation](grid_cube_pole.md) groups 64 classes
at a time for the intermediate depth-28 projector. Of the 8,192
offsets, 4,042 have odd parity, including zero.
The [other axis](grid_cube_axes.md) yields 4,150 odd offsets in
the companion family using the same coefficients.
The [screening limit](grid_strip_limit.md) estimates
the cost of further trial division under a separate random model.

## Size and guaranteed proof

More generally choose \(b\ge1,\ r\ge2b+2\), put \(e=2r+2b+1\),
and take odd \(j\) with \(3\nmid 1+2^r j\). The exact range for
positive values is \(|j|\le J=\lfloor\sqrt{2^{2b+1}}\rfloor\),
since \(2^r>2(J+1)+1\) and the gap between distinct integers is
at least one. Equal candidate values would give equal signed labels
or \(2^r(j+j')=-2\). At full size, \(2^{55}-J^2=94338007\), so
\(n_j>2^{2r+26}>10^{100000000}\). Every candidate is 7 modulo 24.

For \(n=n_j\) compute
\(V_0=2,\ V_1=-2/3,\ V_{k+2}=V_1 V_{k+1}-V_k\bmod n\). Then

\[
                     n\text{ prime}\iff V_{(n+1)/4}=0\bmod n .
\]

In the ring with \(w^2=-2\), set \(g=(1+w)/(1-w)\).
The denominator has norm three. We have \(V_k=g^k+g^{-k}\),
so the test asks for \(g^{(n+1)/2}=-1\). For prime \(n\),
both \(-2\) and 3 are quadratic nonresidues. Thus
\((1+w)^{n+1}=3\) and \(g^{(n+1)/2}=3^{1-(n+1)/2}=-1\).

Conversely put \(d=2^{r+1}\). Then

\[
       (n+1)/d=2^{r+2b}-j-(d/4)j^2
                         =-j-d/4\bmod d
\]

is odd. If the test passes, the order of \(g\) at every prime
divisor \(p\) is a multiple of \(d\) and divides
\(p-({-2}/p)\), by Frobenius at \(p\). Hence \(p=\pm1\bmod d\).
Since \((d-1)^3>2^e\), a composite must be
\((A d+1)(C d-1)\), using \(n=-1\bmod d\). Both \(A,C<2^{2b}\)
by bounding each factor by \(2^e/(d-1)\).
This would give \((n+1)/d=C-A\bmod d\), impossible because
\(d/4-|j|>2^{2b}\). The replay uses a binary Lucas ladder followed
by \(r-1\) applications of \(V_{2k}=V_k^2-2\).

## Reading the labels

In characteristic two put
\(W=\sum_{a>0,3\nmid a}q^{a^2}\), \(U=W+W^4\),
\(\Delta=\sum_{a>0,\ a\text{ odd}}q^{a^2}\). By the
[theta formulas](proth_eta_field.md), \(U^3=\Delta(q^3)\).
Therefore \(U^7=U^4\Delta(q^3)\) counts positive solutions to
\(x^2+3y^2=n\) at \(n=7\bmod24\). The residue forces \(x\) twice
an odd integer prime to three and \(y\) odd.

This coefficient is \(\tau(n)/2\bmod2\). In the Eisenstein integers
the number of ideals of norm \(n\) is zero if any inert prime
has odd valuation, and otherwise is the product of exponent-plus-one
over the split primes. Each ideal has six generators, exactly two
in \(\mathbf Z[\sqrt{-3}]\) since the units cover the three nonzero
residues modulo two twice. Removing signs divides the resulting
count by four. Both axes are excluded by the residue. If an inert
prime has odd valuation, at least two do since \(n=1\bmod3\).
This also makes \(\tau(n)/2\) even. Every prime contributes one,
and every composite one has the form \(p s^2\) with \(p\) prime
and \(s>1\).

Write \(Z_{h,a}=\sum_{t\in\mathbf Z,\ t=a\bmod2^h}q^{t^2}\).
To read the parity in the class \(j=c\bmod 2^l\), ask for

\[
             [q^{2^e}]\,U^7 Z_{r+l,\,1+2^r c}.
\]

Labels with \(3\mid1+2^r j\) contribute zero automatically.
Test \(c=1,3\bmod4\) in turn. In the first odd class, query
one child at each successive modulus. Take that child for a one,
the other for a zero. Parity stays odd. At \(2^{b+2}>2J\)
the class contains one label. This costs at most \(2+b\) queries,
and permits other hits in the same initial class. Apply the Lucas
test to the output.

## Why the index alone does not give a short calculation

For an initial query put \(h=r+2,\ T=2^{h+1}\). Taking \(h+1\)
even sections gives a series whose \(T\)-th power is

\[
        A_a= Z_{h,a}\,\Pi_{-a^2}^{T}(U^7),
\]

where the projection retains the indicated residue modulo \(T\).
Indeed every exponent of \(Z_{h,a}\) is \(a^2\bmod T\).
The [cyclic theta tower](proth_eta_field.md) over
\(\overline{\mathbf F}_2(W)\) has degree \(2^{h-2}\). It contains
these products, and its units act simultaneously on \(a\) by
multiplication and on the projection residue by their squares.

For every odd \(a\), the projected factor has a one at \(7s^2\)
for some \(s<21T\). Solve \(7s^2=-a^2\bmod T\), possible since
\(-1/7=1\bmod8\), and choose \(s=1\bmod21\) by CRT.
The divisor formula above gives a one because
\(7\nmid s\). Thus every product has leading order below
\(3088T^2<2^e\). The involution exchanges \(a=3\) and \(T/4-3\)
up to sign. For these representatives the orders of \(Z\) are
the indicated squares, whereas the projection begins at a number
1 modulo three. The two products therefore have distinct leading
orders modulo three. Since every nontrivial subgroup contains the
involution and the group is transitive on odd classes up to sign,
each orbit has the full size \(2^{h-2}=2^r\). The separable degree
persists over the perfect closure, where taking \(T\)-th roots
also preserves it. This bounds a field representation of the
section, leaving an isolated-coefficient method open.

## Trial counts and model

For odd primes through 65,535, divisibility requires \(p=\pm1\bmod8\).
At each power \(p^k\) the two roots are
\(j=\pm 2^b\sqrt2-2^{-r}\bmod p^k\).
The replay lifts them until neither can lie in the signed interval.
For each odd valuation step the sieve removes its progression
and restores the prior eligibility only on the next even step.

| Label mod 12 | Trial survivors | Nontrivial square small-prime part | Nonsquare small-prime part |
|---:|---:|---:|---:|
| 3 | 5,920,031 | 414,435 | 25,300,956 |
| 5 | 5,922,912 | 413,837 | 25,298,673 |
| 9 | 5,920,010 | 414,020 | 25,301,392 |
| 11 | 5,921,752 | 414,372 | 25,299,298 |

For a model comparison keep each exact small-prime part \(S\),
and independently replace its cofactor by a uniform integer in
the same dyadic interval \([X,2X)\), same residue modulo 24,
free of primes through \(Z=65535\). Summing bit lengths of all
prime-power levels visited gives \(S<2^{79674}\), so
\(2^{332110000}<X<2^e\). Put
\(\rho=\prod_{5\le p\le Z}(1-1/p)\). Inclusion-exclusion gives
the number of choices as \(X(\rho/24\pm2^{-100})\) since there
are fewer than \(2^{65536}\) terms. On these ranges use
\(|\theta_a(x)-x/8|\le x/(160\log x)\) for a unit class modulo 24.
[Bennett, Martin, O'Bryant and Rechnitzer, Theorem 1.2](https://arxiv.org/abs/1802.00085)

Subtracting the endpoint bounds and dividing by the endpoint
logarithms bounds prime probability between
\(l=85\cdot10^{-9}\) and \(u=86\cdot10^{-9}\).
The two untouched groups modulo four have sizes \(A=11842922\)
and \(C=11841783\). At least one prime count is odd with probability
at least

\[
               1-\frac{(1+(1-2l)^A)(1+(1-2l)^C)}4
                       =0.6787601\ldots .
\]

Independently, the \(D=1656664\) nontrivial square-part labels
avoid prime cofactors with probability at least \((1-u)^D\).
For a remaining composite hit on a square-part label, a rough
cofactor \(p s^2\) has \(s>Z\). Through \(s\le X^{1/4}\)
the same progression bound at \(X/s^2\) gives probability
at most \(3u/s^2\). Beyond that, fewer than \(4X^{3/4}\)
integers have such a square divisor. On a nonsquare-part label
a hit requires a square cofactor. These last two negligible tails
sum to less than \(2^{-100}\) over all labels. Multiplying the two
independent lower bounds and subtracting
\((A+C+D)3u/Z+2^{-100}\) gives **0.58852837**.
Independence is a model assumption on these special values.

## Checks

The [replay](grid_translate_family.py) compared the Lucas criterion
with 1,443 exact primality decisions, including 166 primes. There
were 177 parity hits. Direct enumeration of \(x^2+3y^2\) agreed on
100 inputs and Euler expansion of \(U^7\) agreed on 30. Supplying
the parity answers from factorization on 24 small grids led to
19 selections, all prime. The full sieve independently checked
64 labels with direct modular valuations. One low-priority thread
took about 1.25 CPU seconds.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_translate_family.py
~~~
