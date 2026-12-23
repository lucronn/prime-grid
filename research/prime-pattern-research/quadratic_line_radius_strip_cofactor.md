# A unique in-band correction in the full proof class

## Protocol · 2026-12-19

The [power obstruction](quadratic_line_radius_strip_hecke_nine.md)
applies to a correction with no extra square. Introduce an
odd cofactor \(y\) at a small certified prime \(p\) and take
\[
 X=3^{209590328},\quad D=3^{69863443},\quad
 N_0=p^{2e+1}y^2,\quad A=N_0+3(p^ev)^2.
\]
Require \(X/2<N_0<A<X\), the [full trace class](quadratic_line_radius_strip_third.md),
a complete sieve through \(2^{24}\), a center with valuation
nine at 43, and more than \(2^{6000000}\) retained labels.
Allow unit classes at wheel primes other than seven to
depend on \(N_0\). Test whether the projected square
correction is unique, whether the two raw rows are known
and whether repeated comparison supplies more equations.

* Choose the first prime \(p>2^{24}\) of the form
  \(1+4\cdot81\cdot5\cdot49\cdot43h\) for odd positive
  \(h\), stopping below \(2^{32}\). Check local conditions
  through 4,096 and the exact lift at 43. Compute rational
  enclosures for all scale choices. Avoid production powers.
* Use smaller exact powers \(D=3^a,\ X=D^3/3\) with
  \(a\) odd starting at 51, \(e=2\), and a small prime
  \(p=13\bmod24\) above 250 satisfying the local square
  conditions at 7 and 43. Use a reduced wheel of 43 and
  primes at which the offset is zero, including seven.
  Choose a product large enough to leave few projected
  terms. Keep exact valuation nine at 43. Use both
  signs at three and 43, all projected terms at every
  scale and both size choices, with and without the cut.
  Test congruence enumeration by an independent division
  into small progressions where affordable.
* Seek two offsets with identical \(p,e,y,D\) and wheel
  but opposite in-band screened answers and at least one
  retained label each. A prime certificate or a divisor
  of exact valuation one with nonsquare complement suffices
  for classifying a retained term in this falsification
  test. Leave unresolved terms unlabeled and skip incomplete
  comparisons. Report costs of failed attempts. Verify the
  recurrence including the known term at every scale.
  Reject an identity on one counterexample. This test has
  no prime-rate estimate or model selection.

## A supplied center at the original scale

Let \(P\) be the product of primes from 5 through \(Y=2^{24}\)
and \(m=24DP^2\). Trial division gives \(h=15,\ p=51200101\),
also checked by FLINT. In particular \(p=13\bmod24\),
\(p=5\bmod16\) and \(p=1\bmod81\cdot49\cdot5\cdot43\).
Define
\[
 J=\prod_{\substack{5\le q\le4096,\ q\ {\rm prime},\ q\ne43\\
                        (3p/q)=-1}}q .
\]
The 273 factors include seven. The product has 2,838 bits.
Put
\[
 e=\left\lfloor\log_p(3^{34931721}/2^{1100})\right\rfloor
      =2161856,\quad T=\sqrt X/p^e .
\]
The [rational calculation](quadratic_line_radius_strip_cofactor.py)
gives \(1106.800640<\log_2(T/D)<1106.800641\)
using \(\sqrt X/D=3^{34931721}\).

### Choosing the cofactor

Take an odd \(y\) with
\[
 .77T/\sqrt p<y<.80T/\sqrt p,\qquad
 p^{2e+1}y^2=1\bmod3D,\quad y=10\bmod49,\quad
 (y,pP)=1 .
\]
One ternary root exists by lifting 1 with unit derivative.
The odd progression with that root and the seven condition
has stride \(294D\) and over \(2^{1070}\) positions.
Each remaining prime in \(pP/7\) forbids one class.
The product \(V'\) of the surviving fractions exceeds
\(1/31\) by the [wheel estimate](quadratic_line_radius_strip_square_budget.md),
including \(1-1/p\). The sum of the reciprocals is at most
\(\log(1/V')<3.44\). Inclusion-exclusion through degree
15 gives a lower bound. Its difference from the complete
product is at most \(3.44^{16}/16!<.000019\) by the
adjacent even truncation. Rounding all the progression
counts costs less than
\(16(2^{21})^{15}/2^{1070}\) as a fraction. Over 3%
survive, so independent uniform retries take fewer
than 34 draws on average. Each draw needs a gcd check.

Now \(N_0=p^{2e+1}y^2\) satisfies
\[
 .5929X<N_0<.64X,\qquad
 N_0=1\bmod3D,\quad N_0=2\bmod49,\quad N_0=5\bmod8 .
\]
Use \(C'=N_0\bmod m\), a unit class at every wheel
prime. This choice is allowed in the cubic certificate.

### Choosing the offset

Choose \(.22T<v<.26T\), \(v=1\bmod3p\) and \(v=1\)
or \(3\bmod8\) so that \(p y^2+3v^2=8\bmod16\).
At \(q\mid J\) require \(v=0\bmod q\). At the other
\(q\mid P,\ q\ne43\), use \(v=r_q y\bmod q\) for a
nonzero \(r_q\) such that \(3p+9r_q^2\) is nonsquare.
The character sum over all \(r_q\) is \(-1\) by counting
solutions to a difference of two squares. With at most
two zero values there are at least \((q-1)/2\) nonsquares,
so a nonzero choice exists. For \(q=43\) instead start
at 10 and lift \(p+3r_q^2=0\bmod43^9\), then choose
a nonlifting next digit. Use \(v=r_q y\bmod43^{10}\).
This explains the exception at 43 in the definition of \(J\).

The full period \(24pP43^9\) has fewer than 24,286,730
bits by the [product bound](quadratic_line_radius_strip_wide_center.md).
It fits many times in the offset interval. At \(k=p^ev\)
we have \(A=N_0+3k^2\) with
\[
 .7381X<A<.8428X,\quad A=8\bmod16,\quad A=4\bmod9,
 \qquad 43^9\parallel A .
\]
For odd \(u\) the number \(N=A-3u^2\) is \(13\bmod24\).
It has no divisor through \(Y\) if \(43\nmid u\), by the
character conditions and the exact valuation. In the
projection \(N=C'\bmod m\) both \(3\nmid u\) and
\(43\nmid u\) are automatic. Equivalently
\[
                u^2=k^2\bmod DP^2.
\]
At \(q\mid J\) this just requires \(q\mid u\). Everywhere
else the two roots are \(\pm k\) at the full local power.
The effective period on odd parameters is \(d=DP^2/J\)
in steps of two. Even a single class \(u=k\bmod 2DP^2\)
in \((.1,.2)\sqrt X\), after dropping \(p\mid u\), gives
more than \(2^{6792174}\) distinct in-band labels. The
same lower bound holds with \(u/p\) as parameter on
the next row, using the matching class modulo \(2DP^2\)
and the interval divided by \(p\). The replay uses the
smaller bound \(\sqrt X/(64pDP^2)\) for both.

## Exactly one correction, including the size cut

For \(j=0,\ldots,e\) take the raw sum \(R_j\) of
\(f(M)=\tau(M)/2\bmod2\) at \(M=A/p^{2j}-3t^2>0\)
over odd positive \(t\). Apply the projection and band
to \(p^{2j}M\), equivalently to the original parameter
\(u=p^jt\). Write \(S_j\) for the same sum restricted
to \(p\nmid t\). The [decimation identity](quadratic_line_radius_strip_hecke_local.md)
at this prime is \(f(p^2M)=f(M)\oplus[M=p z^2]\).

If \(p^e\mid u\), put \(w=u/p^e\). The projection forces
\(w=\pm v\bmod D\) and \(J\mid w,v\). Since \(JD>2T\)
and \(0<w,v<T\), this means \(w=v\). More generally
at depth \(e-i\) the same proof compares \(u/p^{e-i}\)
to \(p^i v\). Their sum is below
\((\sqrt{.8428/3}+.26)p^i T<p^i T\). Thus \(p^iT<JD\)
suffices. This holds for \(0\le i\le67\). Each of these
**68 raw rows has the single label copied from \(N_0\)**.

For \(j<e\), the correction in passing from \(R_j\)
to \(R_{j+1}\) requires \(A=3u^2+p^{2j+3}z^2\) and
\(p^{j+1}\mid u\). If \(s=v_p(u)<e\), then
\(v_p(A-3u^2)=2s\), an even number, which is impossible
for that equation. Hence \(u=k\) by uniqueness, giving
\(z=p^{e-j-1}y\). The known composite is in band. Thus
\[
 \boxed{S_j=R_j\oplus R_{j+1}\oplus1,\quad
         R_{e-i}=(i+1)\bmod2\quad(0\le i\le67).}
\]
These conclusions also hold with just the positivity
cut. The last formula uses \(p\nmid y\) and odd
\(\tau(y^2)\). At every comparison the copied term's
two raw bits differ by one. Removing that composite
cancels the explicit correction exactly. In particular
the terminal 67 comparisons give zero screened bits.
The desired \(S_0\) still requires the two unknown
upper sums. The [43 identity](quadratic_line_radius_strip_hecke_nine.md)
annihilates complete raw three-unit rows by sign modulo
27 after removing multiples of 43. The projection here
retains only a subset of one such row.

The obstruction to using the recursion by itself is
linear. With \(M\) prime to \(p\), changing the formal
mark of every \(p^{2i}M\) together preserves every
square comparison at \(p\), including arbitrary weights
pushed to the lower rows. Distinct \(p\)-unit labels
at the top are in distinct chains. The independent
[projection bound](quadratic_line_radius_strip_projection_bound.md)
also considers the information from shorter periods.

## Paired falsification at 73 digits

Use \(p=541,e=2,a=51,D=3^a,X=D^3/3\),
\(J=5\cdot7\cdot11\cdot13\cdot19\cdot31\cdot37=109073965\),
\(P=43J\). Take the first \(y\) in the indicated interval
using the lifted root 1 at three, least positive root
at 49 and required coprimality. It is
\(207289000921959670523118877783\).
Both offsets below have \(43^9\parallel A\), the same
\(N_0,C',m\) and two in-band retained positions each.
The reduced construction omits the optional choice
\(v=1\bmod p\) and requires \(p\nmid v\).

| \(v\) | \((R_0,R_1,R_2)\) | \((S_0,S_1)\) | In-band witnesses |
| ---: | ---: | ---: | --- |
| 1371710863482631897976012897635 | (1,0,1) | (0,0) | 127, 1217 |
| 1374200119551733671158276910595 | (0,0,1) | (1,0) | 263, prime |

The bits are the same with and without the lower cut.
Each small divisor has valuation one and nonsquare
complement, forcing a zero bit. The outside witnesses
are 53 and 113 respectively. The prime at
\(u=466502088741674924616217652722204595\) is

~~~text
1823737241222996674100695518808587169447713806707829782830736732601141389
~~~

FLINT and two trace paths verify it. An independent
Python replay scanned \(|p^{2-j}v+2DJt|\) at each
scale and checked the scaled label directly. At the
three levels it inspected 3,866, 7, 1 and 3,867, 7, 1
positions, finding 4, 1, 1 full and 3, 1, 1 cut positions
in each case. The companion matrix of trace \(-13/7\)
raised to \((N-1)/3\) gave trace \(-1\bmod N\).
The centered quotient and remainder were
\(c=98295648866866329078111,\ t=173986243208410302532884\).
The witness \(t-1\) leaves strict gaps
249676837549954275987656 and 98295648866866329078111.
The examples disprove inference of the answer from the
known term and lower rows alone. Neither has another
depth-one position.

The bounded search visited 46 offsets and stopped
28 comparisons early at an unresolved label. It used
73 exact divisor witnesses and two prime certifications
across attempts, and verified 72 complete comparisons
including both cuts. The offsets were selected for
opposite outcomes. There is no yield estimate. At
production size the separate local check tested
1,070,086 residues through 4,096.

## Cost and replay

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_cofactor.py
~~~

Small-prime selection, the two main runs and independent
replay used .13, .25, .28 and .03 M4 CPU seconds, .16,
.28, .41 and .05 elapsed seconds. Peak RSS was 31,997,952
bytes. No target powers, GPU, cloud or training.

A production implementation would need modular powering,
27 or fewer Newton doublings at three, cofactor trials,
the wheel product and CRT trees, local character tests,
the large center, the two unknown sums and localization.
Random nonzero local trials take at most three attempts
in expectation by the character count. At the terminal
label the [trace projection](quadratic_line_radius_strip_third.md)
costs 90.23–101.97 modeled T4-days including independent
replay, before 75 reserve days. The raw evaluation cost
and prime fraction along this curve are unresolved.
The [23-query estimate](quadratic_line_radius_strip_square_budget.md)
uses different sampling over the entire progression.
Its conditional odds cannot be assigned to this curve.

