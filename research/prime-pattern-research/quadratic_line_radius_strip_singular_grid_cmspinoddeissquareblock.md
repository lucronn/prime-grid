# A square graph for a whole block of dyadic children

## Protocol · 2026-12-19

Extend the [four-child identity](quadratic_line_radius_strip_singular_grid_cmspinoddeisbranch.md)
to an arbitrary block of \(b\) additional target bits
after precision \(2l\), \(1\le b\le l\). Normalize by a
single lifted solution. Try to write the entire high
carry as one real quadratic square over a finite ring,
including the ramified bit. Determine the minimum exact
number of affine pieces for a partition, and test whether
overlapping pieces cancelling in parity could save an
exponential factor. Use arbitrary affine **additive**
cosets on the finite parent, including adaptive parity
queries required to work for every input weight.
Distinguish this from a method that uses special identities
of the actual real shell.

Check the chart directly in integer coordinates on
multiple low targets with both signs and a second range
of block sizes. Compare the entire low graph to direct
affine partitions, test failure of removing the last
ramified bit, and exhaust linear and translated graph
intersections at small precisions. Include arbitrary
subgroups with vertical fibers and smaller domains.
Check the projected intersection estimate by an
independent collision count. Test a jump from
\(K/3-128\) to \(K/3+64\) against the annual operation
allowance. Reject any identity at the first discrepancy.
Only small integer arithmetic is needed.

### Refinement before finite tests

Project the vertical coordinate down one binary bit,
killing every nontrivial vertical subgroup in parity.
In addition to the second-moment bound on intersections
of an affine graph with the requested graph, try a
minimum-valuation difference followed by one-dimensional
slices along that difference. Predict the upper fraction
\(2^{1-t}\) for precision \(2^t\). Exhaust all linear
parts through modulus eight and all translations by
histograms. Check arbitrary subgroup domains and all
vertical kernel types on the two-bit quotient.
Include an attained example for the projection and
compare the exact \(b=2\) price. Verify the formula
on independent full signed norm lifts with the correct
low signs and carries.

### Real-shell strengthening before the replay

Use the [covering estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiscover.md)
to realize an accepted/rejected pair for every square
input on the physical annulus. Try arbitrary dyadic
periods including finer bits. A separating subgroup
must have a primitive linear condition through precision
\(b\). Bound the overlap of each such condition on the
square graph via the complete two-variable quadratic
sum. Include conditions where the linear term in the
input is primitive but the vertical part is even.
Compare the maximum scalar incidence directly for all
primitive rows through modulus eight. Allow a common
odd period and explicit selection at three. A hard
relaxed step alone cannot exclude jumping to the full
high equations.

## A single graph for the simultaneous lift

Put \(R=\mathbb Z[\pi],\ \pi=\sqrt2,\ E=R[\omega]\),
\(\omega^2+\omega+1=0,\ \delta=1+2\omega,\ \epsilon=1+\pi\).
Use \(m=2^l,\ n=2^b,\ 1\le b\le l\).
Fix a relative target \(\alpha=\epsilon(x+y\sqrt2)\)
with \(x=1\bmod4\) and even \(y\). Choose a parent
\(r\bmod m\) with \(r\bar r=\alpha\bmod m\). Choose
one \(\gamma_*=r\bmod m\) with
\(\gamma_*\bar\gamma_*=\alpha\bmod m^2n\).
This modular lift always exists by the two independent
gradients in the [affine construction](quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate.md).
It need not meet the height bound. Since \(\gamma_*\)
is a unit at two and \((\delta,\omega)\) is an integral
basis over \(R\), every lift through \(m^2\), written
modulo \(m^2n\), has the unique form
\[
         \gamma=\gamma_*(1+m\delta z+m^2\omega w),\qquad
             z\in R/(mn),\quad w\in R/n.                     \tag{1}
\]
In fact the relative trace of \(\delta z+\omega v\)
is \(-v\). The parent condition on the norm of
\(1+m(\delta z+\omega v)\) is precisely \(m\mid v\).
Also
\[
 (\delta z+m\omega w)\overline{(\delta z+m\omega w)}
                       =3z^2+3mzw+m^2w^2 .
\]
Since \(n\mid m\), passing the **entire block** is just
\[
                         w=3z^2\bmod n .                     \tag{2}
\]
Both real coefficients matter. The first bit is
additive. The next bit gives the [two different
periods](quadratic_line_radius_strip_singular_grid_cmspinoddeisbranch.md).

Let \(\Gamma=m\Lambda_r\) be the integral period
lattice of the affine parent. The quotient
\(\Gamma/n\Gamma\) in (1) is exactly
\((z\bmod n,w\bmod n)\): the group of differences
in (1) is \(R/(mn)\times R/n\), its multiples of
\(n\) kill the second factor, and
\(m^2n\mathbb Z^4\subset n\Gamma\). Thus the same
square graph describes the smaller quotient where
both axes have modulus \(n\).

## Exact affine partition

Any affine subgroup contained in (2) projects
injectively onto its \(z\)-domain. For two directions
\(u,v\) of that domain, taking the second difference
gives \(6uv=0\bmod n\). In particular each direction
must have \(\pi\)-valuation at least \(b-1\), by
taking \(u=v\) and using \(\nu_\pi(2)=2\).
Conversely these valuations suffice for all mixed
differences to vanish, so the graph over each translate
of \(\pi^{b-1}R\) is affine. Exactly **\(2^{b-1}\)**
pieces are necessary and sufficient to cover the graph
by cosets contained in it. This is true on either
quotient. At \(b=2j\), direct subdivision gives
\(4^j\) low children. The simultaneous affine
partition saves a factor two.

## Allowing cancellation in parity

Even if arbitrary affine cosets can overlap and cancel,
at least **\(2^{b-2}\)** terms are required at \(b\ge2\).
This bound is for equality as functions on the finite
parent. Equivalently, suppose the entries on the parent
are arbitrary bits. An adaptive method for their sum
on (2) asks for sums on affine cosets. Follow its all-zero
path. The desired functional must vanish on the common
kernel of all replies along this path, hence must be in
their binary span. This reduces even an adaptive exact
algorithm in this model to the same XOR lower bound.

Project \(w\) to \(R/2^t,\ t=b-1\), summing the
four lifts modulo two. A coset with nonzero vertical
subgroup vanishes, since the subgroup contains an
element of order two. Every other coset gives, on
some coset of an additive subgroup of \(z\), one
affine value of the projected \(w\). The required
output is still the square graph at this lower precision.

Here is a first bound on how much of that graph one
term can cover. Let \(S\) be the agreements in the
whole \(z\)-domain \(G\). For fixed difference \(d\),
a pair \(z,z+d\) in \(S\) requires a prescribed
\(6dz\bmod 2^t\) by subtraction. The kernel on
\(R/2^t\) has size
\(2^{\min(2+\nu_\pi(d),2t)}\). Its average over
\(d\) is \(4t\), by summing the geometric valuation
shells and the last two bits. Counting ordered pairs
therefore gives \(|S|/|G|\le2\sqrt t/2^t\).

### A sharper bound by one-dimensional slices

An independent prime-researcher found the following
improvement. For at least two agreements, take
\(z_0,z_1\) minimizing \(e=\nu_\pi(z_1-z_0)\), and
put \(d=z_1-z_0\). All agreements lie in the cluster
\(z_0+dR\), of fraction \(2^{-e}\). If \(e\ge t-1\)
this suffices. Otherwise write
\(z=z_0+d(u+\pi v)\) with ordinary integer coordinates
on the quotient by the annihilator of \(d\).
One can use the two coordinate intervals modulo
\(2^{\lceil(k-e)/2\rceil},2^{\lfloor(k-e)/2\rfloor}\)
for a domain \(G=R/\pi^k\).

For two agreements at fixed \(v\), the difference
of their affine outputs must be \(u-u'\) times the
output difference between \(z_1\) and \(z_0\). This
uses integer additivity alone. Hence
\[
             3d^2(u-u')(u+u'-1+2\pi v)=0\bmod 2^t .
\]
For \(u,u'\) of the same parity the last factor is a
unit. Thus each parity gives at most one residue modulo
\(2^{t-e}\). The cluster fraction times the slice
fraction is at most \(2^{-e}2^{1-t+e}=2^{1-t}\).
Singletons satisfy the same bound. This proves the
claimed \(2^{b-2}\) lower. A single maximal affine
piece at the projected precision attains the overlap
bound, irrespective of whether all such pieces can
be lifted to an optimal XOR decomposition.

In particular a jump from \(l=K/3-128\) to
\(K/3+64\) uses \(b=384\) extra target bits.
It requires at least \(2^{382}\) coset terms as a
universal finite-parent XOR. Its affine partition
uses \(2^{383}\).

## A lower bound confined to the physical annulus

One need not insist on testing points far outside the
annulus to rule out a broad class of intermediate
queries. Suppose every \((z,w)\bmod n\) of (1) is
realized inside the annulus, even with one chosen
residue vector modulo an odd \(a\) including the
selector at three. The [cover proof](quadratic_line_radius_strip_singular_grid_cmspinoddeiscover.md)
gives this when \(n\Delta<1/4\), by taking the
nearest point in a coset of \(an\Gamma\) to a point
of radius \(3\sqrt T/4\). Fix those odd residues.
Allow any query which, on this parent and odd class,
is the intersection of the annulus with an affine
sublattice of dyadic period, even finer than the
finite chart. One may also impose exact linear
equalities. An odd part of the period dividing \(a\)
is absorbed into the chosen class.

For every \(z\bmod n\) choose one realized point over
\(w=3z^2\) and one over \(w=3z^2+n/2\), shifting the
constant coordinate. They differ by a member of
\((n/2)a\Gamma\), since their coarse coordinates
agree modulo \(n/2\), and \(a\) is odd. Some term in
an exact XOR must separate them. In parent lattice
coordinates, a separating term has a subgroup that
does not contain \((n/2)\mathbb Z^4\). Smith normal
form gives a primitive linear row annihilating that
subgroup modulo \(n\): some dyadic invariant is at
least \(n\), or the subgroup has smaller rank.
The chart is an affine isomorphism on the coarse
quotient, so the row remains primitive there.
Whichever point belongs to the term, reduction by
one bit forces the **same** row condition
\[
 A X+B Y+3C(X^2+2Y^2)+6DXY=c\bmod 2^t,\qquad
             z=X+\pi Y,\quad t=b-1.                         \tag{3}
\]
This argument uses only the two representatives
per \(z\), allowing every other detail of their
higher digits to vary.

If \(C,D\) are even, at least one linear coefficient
is odd, giving exactly the fraction \(2^{-t}\) by
successive lifts. Otherwise the Hessian has determinant
\(36(2C^2-D^2)\) of valuation at most three. At
frequency with denominator \(2^j\) the normalized
quadratic sum has absolute value at most
\(\sqrt8\,2^{-j}\). Indeed squaring its magnitude
and differencing leaves only shifts in the Hessian
kernel modulo \(2^j\), of size at most eight by the
determinant. Summing over \(2^{j-1}\) frequencies
at each denominator, the fraction passing (3) is
at most \((1+\sqrt2\,t)/2^t\). Consequently at least
\[
                     2^t/(1+\sqrt2\,t)
\]
affine terms are needed for exact sums on arbitrary
weights on this physical subset. The same all-zero
path argument applies.

At the two [good-prefix precisions](quadratic_line_radius_strip_singular_grid_cmspinoddeiscover.md)
the following estimates hold for over \(1-2^{-116}\)
of the low classes on **each** admissible target.

| Gap below \(K/3\) | Added bits \(b\) | Odd restriction | Upper \(n\Delta\) | Required terms, lower |
|---:|---:|---|---:|---:|
| 128 | 128 | odd \(a<65536\) | \(2^{-14}\) | \(2^{119}\) |
| 131,072 | 65,000 | odd primorial through 65,536 | \(2^{-502}\) | \(2^{64982}\) |

Even the smaller count exceeds the annual \(2^{75}\)
operation allowance. This rules out entering these
intermediate stages by generic sums over affine
subsets of independently weighted points. The actual
coefficient has structured weights and a fixed final
target. A jump directly to the high equations, an
identity specific to the theta series, or non-affine
queries are outside the lower bound.

## Replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_singular_grid_cmspinoddeissquareblock.py
~~~

The [replay](quadratic_line_radius_strip_singular_grid_cmspinoddeissquareblock.py)
compared the graph with 25,600 direct norm cases of
both signs at five precisions. There were 928 accepted.
The first two charts exhausted the full finite parent.
The others used all coarse cells with seeded high
inputs. For \(b=1\) through 7 the maximal direction
counts were \(4,8,16,32,64,128,256\), agreeing with
the partition. At \(t=1,2,3\) all linear parts and
all translations gave maximum vector incidences
4, 8 and 16 and maximum scalar incidences 4, 12 and
32. The independent sums of kernel sizes were 16,
128 and 768. The subgroup control at modulus four
included 15 subgroups and 3,600 domain and translation
cases. Another 32 and 128 accepted/rejected pairs were
embedded in actual annuli at widths 32 and 44, with
odd moduli 15 and 105, preserving the required parent
difference in each case. Two runs used **.36 M4 CPU
seconds**, .38 summed wall, peak RSS 21,151,744 bytes.
Only small integers and scalar bounds were used.
