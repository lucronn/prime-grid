# An odd sum with every small prime already excluded

## Protocol · 2026-12-19

The [anchored construction](quadratic_line_radius_strip_anchored.md)
sometimes leaves a primitive odd bit at a split prime.
Force one such contribution by taking the smaller total
\(B=p+3v^2<2p\) and lifting to \(A=p^{2j}B\).
Require a known removed mark and prove that all labels
at production size automatically pass the sieve through
\(Y=2^{24}\). Also require actual labels on the
[TF24 step](quadratic_line_radius_strip_square_budget.md)
and count the whole sum outside this step. Assess the
auxiliary-prime cost, both size endpoints, the number
of answers needed to locate one term, and false marks.

* For \(p=13,37,61,109\), test all odd positive \(v\)
  with \(3v^2<p\), at \(j=1,2\). Compare direct divisor
  parity with the full collapse, the primitive correction
  and exact valuations of the removed parameter. Use trial
  primality for small control labels and exact prime tests
  on any remaining marked labels. Count mistakes from
  clipping to \(N>A/2\) or discarding known composites.
  Include both values of the full square test.
* On the local wheel use every prime from 5 to 251.
  Test nonresidue choices, the special root at seven,
  Hensel lifts of all selected roots and the count of
  parameters simultaneously avoiding the wheel. On small
  CRT products, impose the actual conditions on \(p,v\),
  testing divisibility of all odd-parameter labels by each
  wheel prime over a whole period. Charge obtaining \(p\).
  Use miniature integers and one low-priority M4 thread.
  Reject direct use of the complete odd answer if the
  needed restricted answers have no priced procedure.

## Every layer except the last is odd

Let \(p=13\bmod24\) be prime and choose a positive odd \(v\)
with \(3v^2<p\). Put
\[
 B=p+3v^2,\quad A_j=p^{2j}B,\quad
 Q_j=\bigoplus_{u>0\ {\rm odd}} f(A_j-3u^2)
\]
where \(f(N)=\tau(N)/2\bmod2\) on positive \(N=13\bmod24\)
and zero on nonpositive inputs. All these totals are
\(16\bmod24\). The [complete square test](quadratic_line_radius_strip_triangles.md)
gives \(Q_j=Q_0\). For every \(j\ge1\),
\[
 \boxed{\quad
 \bigoplus_{\substack{u>0\ {\rm odd}\\ p\nmid u}}
          f(A_j-3u^2)=1 .\quad}
\]
Indeed removing \(p\mid u\) adds \(Q_{j-1}\) and one
[square correction](quadratic_line_radius_strip_hecke_local.md)
per positive odd pair in
\(3w^2+p y^2=p^{2(j-1)}B\). While the right side is
divisible by \(p^2\), reduction successively forces
\(p\mid w\) and \(p\mid y\). This reduces the equation
to \(3w_0^2+p y_0^2=B<2p\). The unique solution is
\((v,1)\). The two full answers cancel. The correction at
\(u=p^jv\) corresponds to the label \(p^{2j+1}\) and
is a change of parity under scaling.

In fact for **every** \(0\le k<j\), the slice
\(v_p(u)=k\) is odd. Divide out \(p^{2k}\). The remaining
label is prime to \(p\), so the marker is unchanged.
All slices with \(k>0\) contain only composites. The last
slice \(p^j\mid u\) has parity \(Q_0+j\bmod2\).
There are no positive labels with \(p^{j+1}\mid u\)
since \(B<2p\). Thus the primitive bit survives removal of
every such composite slice. It still counts composites
of other forms \(q f_0^2\).

## Simultaneous TF24 and actual step conditions

Use \(X=3^{209590328},\ P=P_{24},\ T=X^{1/5}\).
Assume Dirichlet GRH. Take a prime
\[
 .96T<p<.98T,\qquad p=1\bmod9P,\quad p=5\bmod16 .
\]
The [cyclotomic error bound](quadratic_line_radius_strip_grh.md)
applies with \(m_0=144P<2^{24678271}\). The two endpoint
errors are at most \(2\sqrt T\log T\). Relative to
\(.02T/(\varphi(m_0)\log T)\) this costs less than
\(100m_0\log^2T/\sqrt T<2^{-8500000}\).
This class has \(p=13\bmod24\).

Take \(v=1\bmod24,\ v=0\bmod7\). At every other
\(q\mid P\) take \(v\ne0\bmod q\) with
\((3+9v^2\,/\,q)=-1\), where the numerator of the
Legendre symbol is \(3+9v^2\). The same elementary
character sum as in the [anchor calculation](quadratic_line_radius_strip_anchored.md)
gives at least \((q-3)/2\) choices. Combine by CRT
with \(0<v<24P\). Then
\(3v^2/p<2^{-17000000}\). At \(j=2\) this gives
\[
    3X/4<A=p^4(p+3v^2)<X,\quad
    A=8\bmod16,\quad A=4\bmod9 .
\]
The size bounds follow from \(.96^5>.75\) and
\(1.01\cdot.98^5<1\). The complete answer vanishes,
and the primitive answer is one.

At every \(q\mid P\) the number \(3A\) is nonsquare,
including seven where \(3A=3\bmod7\). Consequently
**every** label is free of all prime factors through
\(2^{24}\). To attain the target residue \(C\) also
require \(3u^2=A-C\). Away from seven the right side
equals \(3v^2\bmod q\) and gives two unit roots. At
seven \(u^2=2\bmod7\) gives two more. Each lifts to
the second digit. At three, \((A-C)/3=1\bmod3\) gives
two lifts at the required power. At two the norm class
is automatic. These conditions were independently audited
by a prime-researcher.

With \(W=3^{34931722}P,\ d=W^2/3\), exactly
\(2^{1077870}\) classes of odd \(u\bmod 2d\) give the
required residue. In \(0<u<\sqrt{X/12}\) each has more
than \(2^{6008935}\) points even after removing \(p\mid u\),
since \(d<2^{160087465}\) and \(p\nmid 2d\). Every
such point has \(X/2<N<X\), giving **over
\(2^{7086800}\)** distinct actual labels. Conversely
these represent only a tiny fraction of the answer.
For \(U\) consecutive odd parameters in the full range,
there are at most \(2^{1077870}(U/d+1)\) hits before
the size cut. More than \(U/2\) parameters pass \(p\nmid u\).
Since \(d>2^{157931724}\) and \(U>d\), the fraction
on the desired step is less than \(2^{-156853852}\).
The one bit does not imply an odd count there.

## Auxiliary search and localization cost

At this scale \(p\) has about 20 million digits.
Use \(\mu=2^{23}/(V\log X)\) from the [same wheel](quadratic_line_radius_strip_square_budget.md).
Here \(V=\varphi(m_0)/m_0\) since \(m_0\) contains
exactly the primes through \(2^{24}\). The probability
of a prime on a uniform draw in the auxiliary class is
between
\[
 \frac{5(1-2^{-120})1.0774}{2^{23}}
 \quad\text{and}\quad
 \frac{5(1+10^{-7})1.0820}{2^{23}},
\]
using \(\log T/\log(.96T)<1+10^{-7}\), the tiny
endpoint errors and integer rounding. This gives
**1,074,776–1,079,365 tests** at half odds for
independent uniform sampling with replacement, just
to obtain \(p\). Other methods of supplying \(p\) would
need their own prices.

Even using all 365.25 days for this preliminary step
allows less than 29.37 seconds per test. In a conventional
fixed-length base-two Euler test, model 66,438,500 rounds
with one dense read and write of 66,438,560 bits each,
at 320 GB/s. The traffic alone costs 3,448 seconds per
test and over 117 T4-years at half odds. This is a
bandwidth model for that implementation. It grants free
arithmetic, initial rounds, auxiliary proof and replay.
No target proof cost is included in those 117 years.

Even if \(p\) and the CRT choices are supplied, the
complete primitive sum has more than \(2^{166096401}\)
positions. Reading one bit per position exceeds
\(2^{166096330}\) years at the same bandwidth.
In a black-box search allowing any one marked position
and no other information, locating a mark still needs
over 166 million additional binary answers in the worst
case by counting leaves. The earlier 23-answer schedule
uses a different population and distribution guarantee.
Its 90.23–101.97 modeled T4-days for deterministic proof
and independent replay require the smaller certified
progression. No such reserve is established for an
arbitrary member of this much larger sum.

## Results

The [integer replay](quadratic_line_radius_strip_odd_sieve.py)
checked every valuation block on 16 queries, including
two odd full answers. All 16 primitive answers were odd.
Of 148,944 labels, 1,621 belonged to removed composite
slices. The remaining 147,323 included 22,593 primes
and 2,061 composite marks. For instance at \(p=13,v=1\),
\(j=2,u=155\), the label \(384901=3181\cdot11^2\)
is marked. Clipping to the upper half changed 12 answers.
Counting only primes changed nine. These miniature tests
cover general \(p,v\) with \(3v^2<p\) and have no imposed
production wheel. The 36 small primality controls matched
trial division. The independent local test checked 3,011
choices at 52 primes, 12,152 simple lifts, and 5,430
odd parameters in complete miniature periods, with 30
joint roots.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_odd_sieve.py
~~~

The first and final M4 runs used .35 and .56 CPU seconds,
.40 and .64 wall seconds with peak 29,556,736 bytes RSS.
The rational budget check used .06 additional CPU seconds
and .09 wall seconds. No production powers or accelerators.
The next tests are whether a ternary symmetry identifies
a usable term and whether a Hecke relation can restrict
the bit to the correct classes at three.

