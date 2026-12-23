# Lifting the explicit crossing at a wide center

## Protocol · 2026-12-19

At the [tenth-power center](quadratic_line_radius_strip_wide_center.md)
use \(A=p^{10}(p+3v^2)\), \(k=p^5v\) and the primitive
pair \(x^2+12z^2=p^{11}\), signed by \(x=1\bmod4\).
Test whether the [crossing involution](quadratic_line_radius_strip_crossing.md)
still gives one unmatched triple when \(0<v<p/2\) replaces
the old small-offset condition. Require its image to be
in the size band, prime to the wheel, and \(1\bmod3^{880001}\).
Determine separately whether the two digits at seven and
odd parity of the image follow.

* Enumerate the full excluded side at
  \((p,v,e)=(37,17,1),(37,17,2),(109,11,1),(757,49,1)\),
  where \(A=p^{2e}(p+3v^2)\). Check every primitive
  crossing and its image by positive representation.
  At \((13,5,5)\) count every representation of the
  exceptional label. Test the two choices at seven for
  every admissible local tuple modulo 49.
* Test a fresh miniature simultaneous construction at
  \(X=3^{356}\), \(P=35\) with \(2^{48}<p<1.4\cdot2^{48}\),
  \(p=1+4\cdot3^{17}\cdot35c\). Require a rigorous
  order certificate. Seek the stronger image conditions
  \(N_*=1\bmod3^5\cdot5^2,\ N_*=2\bmod7^2\), including
  the interval and exact sixth valuation of the center
  at seven. Reject automatic odd parity on any pair of
  coprime nonsquare factors certified by a prime through
  65,536. Use tiny powers, one low-priority local thread.

## A unique crossing for wide offsets

Let \(p=13\bmod24\) be prime, \(0<v<p/2\) odd,
\(B=p+3v^2=8\bmod16\) and \(A_e=p^{2e}B\) for \(e\ge1\).
Start with **all** positive odd \(u\) with \(3u^2<A_e\).
On the positive triples \(x^2+3u^2+12z^2=A_e\), use
the [fixed-point-free involution](quadratic_line_radius_strip_crossing.md)
\[
 (x,u)\longmapsto ((x-3u)/2,-(x+u)/2),\qquad x=u\bmod4 ,
\]
choosing signs and then restoring the common orientation.
The congruences \(A_e=1\bmod3,\ A_e=8\bmod16\) still
exclude all fixed points. After removing \(p\mid u\),
only pairs crossing this boundary contribute to parity.

Write \(|u|=py\) on the removed side and
\(M=p^{2(e-1)}B-3y^2=p^j l>0,\ p\nmid l\).
A crossing is exactly a primitive-at-\(p\) representation
of \(p^2M\). Its count equals the number of Eisenstein
ideals of norm \(l\), by subtracting the imprimitive
representations. Conjugating only the remaining ideal of
norm \(l\) leaves one unpaired crossing when \(l\) is
square and none otherwise. Since \(M=13\bmod24\), an
odd count requires
\[
                 3y^2+p f^2=p^{2(e-1)}B .
\]
At each pair of powers of \(p\) on the right we first
obtain \(p\mid y\), then \(p\mid f\). Divide out the
common square each time. At the bottom
\[
      3w^2+p t^2=p+3v^2,\qquad
      w\le v,\quad w^2=v^2\bmod p .
\]
As \(0<w\le v<p/2\), the only solution is \(w=v,\ t=1\).
Thus the unique odd fiber is \(|u|=p^e v\).
It has exactly one crossing, the primitive representation
of \(p^{2e+1}\). For \(e=5\) the full marker at this
removed row is actually zero, since \(\tau(p^{11})/2=6\).

## Placement of the image

Now set \(X=3^{209590328}\),
\(2^{28000000}<p<2^{28000001}\), \(p=1\bmod27P_{23}\)
and \(p=5\bmod16\). Use \(v=1\bmod8\),
\(k=p^5v\) and \(.51\sqrt X<k<.54\sqrt X\).
This implies \(v<2^{26096406}<p/2\).
For the primitive representation
\(x^2+12z^2=p^{11}\) choose \(x=1\bmod4\).
Since \(k=1\bmod4\), the image has
\[
       U=(x+k)/2,\quad x'=|x-3k|/2,\quad
       N_*=p^{11}+3k^2-3U^2=(x')^2+12z^2 .
\]
Here \(p\nmid U\) and \(U\) is positive odd. Indeed
\(p^{11}/X<2^{-24192799}\) and
\(|x|/\sqrt X<10^{-4}\). Expanding
\[
       N_*=p^{11}+\tfrac94k^2-\tfrac32kx-\tfrac34 x^2
\]
gives \(.585X<N_*<.657X\). At every wheel prime except
seven the imposed nonsquare \(3A_e\bmod q\) rules out
\(q\mid N_*\) as for every other row. The second wheel
condition, that \(3(A_e-C)\) be square, gives *some*
parameter for the target class. It need not give \(U\).

### The digits at three

The exact identity
\[
 F(k)=4(N_*-1)/3
   =4(p^{11}-1)/3+(3k+x)(k-x)
\]
has derivative \(6k-2x=x\bmod3\), a unit because
\(x^2=p^{11}\bmod3\). Its single root modulo three is
\(k=x\bmod3\). In fact \(k=x\bmod9\), since
\(p=1\bmod27\) and \(3k+x\) is a unit. Lift to
\(k\bmod3^{880000}\), then multiply by the inverse of
\(p^5\) for \(v\). This forces
\[
   N_*=1\bmod3^{880001},\qquad
   U=x\bmod3,\qquad U=k\bmod9 .
\]
In particular the image is in the distinguished class
of the [three-child calculation](quadratic_line_radius_strip_hecke_children.md).
The primitive input pair depends on \(p\), so it must be
computed before fixing this residue.

### The two digits at seven

At \(v_7(B)=6\), \(k^2=-p^{11}/3\bmod7^6\), and
\(k=\pm3\bmod7\). The two signs preserve that valuation.
At least one makes \(7\nmid U\). This suffices for the
sieve. For the true step there is a stricter criterion,
\[
       N_*=2\bmod49
       \quad\Longleftrightarrow\quad
       p=22\bmod49,\quad 7\mid z,\quad k=3x\bmod7 .
\]
Indeed \(x^2+12z^2=1\bmod7\) gives \(x=\pm1,\pm3\bmod7\).
Since \(N_*=-3U^2\bmod49\), the first digit requires
\(U=\pm2\bmod7\). Checking \(k=\pm3\bmod7\) shows this
is equivalent to \(x=\pm1,\ k=3x\bmod7\), hence \(7\mid z\).
Then \(x^2=p^{11}\bmod49\), and the root \(k/x=3\bmod7\)
of \(3(k/x)^2+1=0\bmod49\) lifts to \(-4\bmod49\).
Consequently \(N_*=-27p^{11}/4\bmod49\). For
\(p=1+7h\) this is two exactly when \(h=3\bmod7\).
These are additional requirements on the auxiliary prime
and its representation if one wants both digits.

### CRT supply and work

Take the local choices of the [center construction](quadratic_line_radius_strip_wide_center.md),
choosing the sign at seven as above. The period for \(v\)
including the exact nonlifting digit at seven is
\[
           8\cdot3^{880000}\cdot7^6 P_{24}<2^{26073050}.
\]
The [wheel census](quadratic_line_radius_strip_dense.md)
gives \(\log_2P_{24}<24678263\). The permitted interval
has length \(.03\sqrt X/p^5>2^{26096394}\), leaving more
than \(2^{23343}\) choices even in one complete CRT class
after both edges. The ternary modulus is still far below
the square-step requirement of \(3^{69863444}\).

Given a certified \(p\), a nontrivial cube root \(r\)
modulo \(p\) gives \((2r+1)^2=-3\bmod p\). An auxiliary
order witness at three already supplies it. Otherwise
raising a uniform unit to \((p-1)/3\) takes \(3/2\) trials
in expectation. A Euclidean computation supplies
\(p=a^2+12b^2\), for example by the gcd of \(p\) and
\(\omega-r\) in the Eisenstein integers with
\(\omega^2+\omega+1=0\). The generated ideal has index
\(p\) by evaluation at \(r\). Normalize by a unit to be
one modulo two, then the norm modulo eight forces the
coefficient of \(\sqrt{-3}\) to be twice an odd number.
Raising \(a+2b\sqrt{-3}\) to the eleventh power gives
the primitive pair. The ternary lift requires at most
20 Newton doublings, with modular inversions and products
through 1,394,768 bits. This setup also needs the full
wheel CRT, multiplications for \(k\) and final norm, and
the auxiliary search and proof. No production setup time
is inferred from small arithmetic.

## Which parity is known

The involution proves an odd count for the complete
\(p\nmid u\) sum. The [Hecke identities](quadratic_line_radius_strip_hecke_children.md)
at exact valuation six independently give the parity
after excluding multiples of three and seven and
retaining \(u=\pm k\bmod9\). The identified representation
is inside that restricted sum and inside the size band.
Pairings of other triples can cross any new cut. Its
presence alone proves no parity statement at the higher
ternary power, on the size band, on the whole square step,
or at the individual label.

## Fresh controls

The [integer replay](quadratic_line_radius_strip_crossing_lift.py)
found 968 triples and 634 crossings over 362 excluded rows.
Every odd crossing fiber was the specified singleton.
Exactly one of the six representations at \(13^{11}\)
was primitive at 13. The two-digit condition at seven
matched all 588 tuples with 14 hits.

For the simultaneous control, the 223 auxiliary trials
in the chosen class gave 22 order certificates, three
with the required \(7\mid z\). In each certificate
\(r=b^{(p-1)/3}\) has \(r^3=1\bmod p,\ (r-1,p)=1\).
Every prime divisor is one modulo \(3^{17}>\sqrt p\),
proving primality. At five, one of \(k=1,4\bmod5\)
solves \(F(k)=0\bmod5\), since \(x\ne0\bmod5\) and
the possible roots are \(x,-x/3\). Lift it to 25.
The actual small CRT used periods \(8,81,25,7^7\).

Seventeen images were in the band on the full reduced
step. Fourteen had certified even parity. A reproducible
example has
\[
 p=297247078783621=13259093^2+12\cdot3181241^2,\qquad
 v=1863314682449 .
\]
The order witness base is two. The image satisfies
\(X/2<N_*<X,\ N_*=1\bmod 3^5\cdot5^2,\ N_*=2\bmod49\)
and \(N_*=5\bmod8\). Yet \(67\parallel N_*\) and
\(N_*/67\) is nonsquare. The two coprime nonsquare factors
force \(4\mid\tau(N_*)\), so the marker is zero.
The example tests the implication on the miniature wheel.
Its small divisor would be excluded by the production
wheel. These counts supply no production density estimate.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B quadratic_line_radius_strip_crossing_lift.py
~~~

One M4 run took .28 user and .02 system CPU seconds, .32
wall seconds and 19,464,192 bytes peak RSS. The image
construction does not supply the missing restricted
coefficient or a qualifying prime proof.
