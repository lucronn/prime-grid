# Small-prime Hecke identities on the Euler marker

## Protocol · 2026-12-19

Keep the [TF24 population](quadratic_line_radius_strip_square_budget.md)
and \(f(N)=[q^N]q^{13}E(q^{24})^{13}\) modulo two.
Test the individual square decimations and the full
half-integral Hecke formula at odd primes away from six.
Seek actual dependencies of marker values before requiring
any equality of translated masks. Allow complete translated
totals above the top of the search interval, so that small
square multiples of a target really can occur. Charge all
distinct totals even if each costs just one square test.

* At \(p=5,7,13,37\) check every \(N=13\bmod24\) through
  6,144 against direct positive-square enumeration.
  Include prime divisibility and higher valuations. Check
  all translated totals \(24j+16,\ 0\le j<128\), and their
  multiples by \(p^2\), by Euler coefficients. Require
  a witness to failure of unrestricted square invariance.
* On \(a=5,P=7\) and \(a=7,P=35\) use cores free of
  5, 7 and 13. Plant their multiples by the squares of
  1, 5, 7, 13, 25 and 35 with odd parameters
  1, 3, 5, 7, 9, 13, 25 and 35. Compare full and reduced
  rational-center incidence on all these cores. Plant
  two common points on distinct rational masks and test
  the shift, root count and factorization with shared
  primes in the denominators. Reject any discrepancy.
  One low-priority local thread and miniature powers only.

## Actual value relations

For \(n=13\bmod24\) the [two norm counts](quadratic_line_radius_strip_other_forms.md)
give \(f(n)=\tau(n)/2\bmod2\). Put \(f(n)=0\) off that
class or for \(n\le0\). At a prime \(p\ge5\) define
\[
 \theta_p(n)=[n=pz^2,\ z>0,\ (z,6)=1]\,[p=13\bmod24].
\]
Then
\[
 f(p^2n)=f(n)+\theta_p(n),\qquad
 f(p^2n)+[p\nmid n]f(n)+[p^2\mid n]f(n/p^2)=0 .
\]
The second expression is the usual half-integral weight
\(T_{p^2}\) coefficient modulo two. On the lift
\(\eta(24z)^{13}\), the unit character signs and powers of
\(p\) reduce to one, while the middle quadratic symbol
vanishes exactly at multiples of \(p\). The identities can
also be proved entirely from divisor counts.

Indeed \(p^2=1\bmod24\). Write \(n=p^e l\), \(p\nmid l\).
In the first difference the change in \(\tau/2\) is
\(\tau(l)\), odd exactly when \(l\) is square. The index
class then forces \(e\) odd and \(p=13\bmod24\). In the
second expression the unit case follows immediately,
\(e=1\) gives a factor four in \(\tau(p^2n)\), and for
\(e\ge2\) the extreme divisor counts differ by \(4\tau(l)\).
For example, \(f(13)=1\) but \(f(13^3)=0\).

Every \(\theta_p\) is unchanged on multiplying the argument
by a square prime to six. For any such \(d\), square
decimation therefore gives just
\[
                 f(d^2n)=f(n)+\sum_{p\mid d}v_p(d)\theta_p(n).
\]
All products of two differences of square decimations kill
\(f\). All linear combinations of the decimations at smooth
indices act on the rough progression either as identity
or zero. None of their exception terms can encode a
prime from that progression.

For an integer total \(A=24r+16\) put
\[
             Q(A)=\bigoplus_{u>0,\ u\ {\rm odd}} f(A-3u^2).
\]
The [triangular collapse](quadratic_line_radius_strip_triangles.md)
gives \(Q(A)=[A=16z^2,\ (z,6)=1]\), hence \(Q(p^2 A)=Q(A)\).
Removing the terms divisible by \(p\) in the odd parameter
gives the value identity
\[
  \bigoplus_{\substack{u>0\ {\rm odd}\\p\nmid u}}
          f(p^2A-3u^2)
       =\bigoplus_{v>0,\ v\ {\rm odd}}\theta_p(A-3v^2).
\]
Thus an entire primitive sum vanishes for \(p\ne13\bmod24\).
The other case requires a binary norm parity, already
nonzero at \(A=16,\ p=13\). Grant even these corrections
for free below.

## What survives after applying the identities

Put \(Z=K=2^{80000}\). Allow all small primes from 5
through \(Z\). For each index in the marker class, strip
all those primes to obtain its rough part \(L\).

* If all removed exponents are even, \(n=d^2 L\) and
  \(f(n)=f(L)\). The rough part is a nonsquare in the
  original class.
* With two or more odd removed exponents the marker is
  zero. With exactly one, the marker is one precisely
  when that exponent is one modulo four and \(L\) is a
  square. These cases use no unknown rough marker.

Use these **value** substitutions first. The remaining
symbols are \(f(L)\) for distinct \(Z\)-rough members of
the [TF24 population](quadratic_line_radius_strip_square_budget.md).
Grant all other rough values for free. An outside index
\(d^2L\) encoding the same unknown is accounted for as
that unknown, including when it is above \(X\).

One probe starts at a total \(0<A\le X+16,\ A=16\bmod24\).
Grant all integral translated totals
\[
          B=A(a/b)^2,\qquad (a,b)=1,\quad a\le K
\]
with \(a,b\) supported on the small primes. There is no
separate bound on the denominator. Within each total
grant arbitrary binary weights per smooth square multiplier
\(d^2\) in \(B-3u^2=d^2L\). This permits arbitrary finite
linear combinations of local square decimations, insertions
of zeroes away from multiples of squares and tests of local
valuations on the marker. Such operations preserve the
rough part. On \(d^2L\) their divisibility tests depend
only on \(d\), because \(L\) has none of the small primes.
The exterior rational factors allow the analogous operations
on translated totals, charged together even when given by
a short product of many operators. A point probe under the
same operations supplies at most one rough marker.

The claim concerns consequences obtained from these local
value relations and the chosen translated equations. After
the substitutions an exact linear derivation must agree
on the remaining symbols. It does not require equality of
the original index masks. An additional identity between
different rough values could go beyond this model.

## Canonical centers, including aliases above the interval

For fixed \(B,d\), an occurrence \(B=d^2L+3u^2\) forces
\[
        (B,d^2)=(u,d)^2=z^2.
\]
The positive integer \(z\) is fixed before choosing \(L\),
since \(3\nmid d\). A nonsquare gcd gives no occurrences.
In the other cases divide by \(z^2\) to get the single mask
\[
         R=h^2L+3v^2,\quad R=B/z^2,\quad h=d/z,\quad
         v=u/z>0\ {\rm odd},\qquad (R,h)=1 .
\]
The reduction is reversible, and \(R/h^2\) is in lowest
terms. Equal rational centers therefore have identical
incidence and can be XORed before charging overlaps. Since
\(L>X/2,\ A<2X\), any contributing pair has \(bd<2a\).
The center is \(A(a/(bd))^2\), so **one probe has at most
\(2K^2\) distinct masks**. They obey \(R<2K^2X,\ h<2K\).
This count includes all denominators and square aliases.

## Cost of isolating a target with those masks

Take up to \(2^{23}\) distinct target symbols, all at
\(L>X/2+X/2^{128}\). The [edge debit](quadratic_line_radius_strip_triangles.md)
is below \(2^{-102}\) over either schedule. Even allowing
\(2^{3000000}\) probes or point repairs, **every target
requires its own point repair** in this model.

To prove this, cancel identical rational centers. Suppose
a remaining mask \(R=h^2L+3v^2\) touches a target. Write
\(g=(v,W)\). Use the shifts
\[
 v'=v+2h^2W^2 k/g,\qquad
 0\le 2h^2W^2 k/g\le h^2\sqrt X/(K\,2^{132}).
\]
The labels decrease by
\[
 L-L'=12W^2\big[(v/g)k+(hW/g)^2 k^2\big].
\]
The bracket is even, so the shift is a multiple of
\(24W^2\). Also \((v',W)=g\). Since \(v<K\sqrt X\)
and \(h<2K\), the shift is below \(X/2^{128}\). All labels
stay on the progression in the allowed interval. The
number of consecutive \(k\)'s exceeds
\(2^{6008806}g/K=2^{5928806}g\) by the same endpoint
estimates as the undilated masks.

For \(2^{24}<p\le Z\) this polynomial excludes at most
two residues. If \(p\mid h\) the leading coefficient
vanishes, but \(p\nmid v\) by \((R,h)=1\), so the linear
coefficient is a unit. The
[degree-69 Bonferroni argument](quadratic_line_radius_strip_triangles.md)
still applies. Its endpoint loss \(70(2Z)^{69}\) is less
than \(2^{-120}\) of this shorter range. More than
\(2^{5928780}g\) rough labels remain.

For a different mask \(S=r^2L'+3u^2\), put
\(x=rv'\) and \(y=hu\). Then
\[
   |x-y|(x+y)=|Rr^2-Sh^2|/3<2^{332192813} K^4 .
\]
The right side is nonzero. The sign of \(x-y\) is fixed.
The residue of \(x\bmod W\) is fixed, and \(y^2\bmod W^2\)
is fixed since the constructed \(L'\)'s differ by
multiples of \(24W^2\). Thus \(y\) has at most \(2^{1077870}\)
residues modulo \(W\), even at singular roots.

For clarity, the change in the
[weighted divisor argument](quadratic_line_radius_strip_triangles.md)
is the larger size and a possible extra gcd. Put
\(g_*=\min(W,2K g)\), so \((x,W)\le g_*\).
Within one residue and dyadic bin of \(|x-y|\), a pair
of divisors \(tD_1,tD_2\) with \((D_1,D_2)=1,\ D_1>D_2\)
has complementary divisors \(lD_2,lD_1\). Their fixed
residues imply \(W\mid t(D_1-D_2),l(D_1-D_2)\) and
\((W,t,l)\mid (W,x)\). Thus \(D_1-D_2\ge W/g_*\).
Being in one bin gives \(D_2>W/g_*\) and \(D_1>2W/g_*\).
The weighted distance exceeds
\(\delta=2\log_2(W/g_*)+1\).

Fix all prime exponents through \(2^{14}\) using at most
\(29\cdot2^{14}\) bits. At larger primes fix occurrence
bits until the weight left is at most \(2\delta-1\).
The additional number of bits is at most
\[
 \left\lceil\frac{332192813+4\log_2K-(2\delta-1)}{14}
 \right\rceil
 \le 1212100+(2/7)\log_2 g,
\]
using \(\log_2 W>78965863\). The remaining group size
is at most \(2\delta<2^{29}\) by summing pair distances.
Including fewer than \(2^{29}\) bins and all \(y\) classes
gives overlap below \(2^{2766000}g^{2/7}\) per other
mask. Every mask pair determines \(v'\) from the two
factors, so this bounds actual incidences.

There are at most \(2^{3160001}\) masks from all probes.
The resulting overlap bound \(2^{5926001}g^{2/7}\), plus
all point repairs and all target positions, is smaller
than the \(2^{5928780}g\) rough labels on the chosen
mask. Some untargeted occurrence would remain. Consequently
no uncancelled mask can meet a target, proving the claim.

## Replay and price

The [replay](quadratic_line_radius_strip_hecke_local.py)
matched all 1,024 coefficient comparisons with 11
decimation exceptions, 16 square-divisible inputs and
12 nonzero lower terms. Of 512 primitive translated sums,
82 were odd, all in the exceptional prime class.
On 31 toy rough labels all 8,928 projected masks agreed.
There were 403 nonempty gcd reductions and 992 nonempty
nonintegral centers. The 555 synthetic crossed pairs
included 360 point occurrences with the additional gcd
and 393 linear sieve cases. The M4 used .85 user and
.16 system CPU seconds, 1.26 wall seconds and 60,719,104
bytes peak RSS.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_hecke_local.py
~~~

For an exact derivation using these operations the optimum
is one individual value per remaining rough target. The
extra sieve through \(Z\) was granted for free. Even a
streamed bit per probe beyond the demonstrated range at
320 GB/s would require over \(2^{2999933}\) years.
The [square-step calculation](quadratic_line_radius_strip_square_budget.md)
therefore receives no improvement on its 664,219–747,038
modeled direct T4-years, with independent terminal proof.
There is no learned classifier or inference stage. A
further localization identity would need to relate distinct
rough parts or use additional information about their values.
