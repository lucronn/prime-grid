# An odd trace class with a second power-of-two stride

One class modulo \(2^{41524106}+1\), combined with a power-of-two
stride, gives **126,541,688 distinct candidates** of 100,000,004 to
100,000,013 digits. Trial division through 65,535 left **23,685,587**
possible primes. Each has a deterministic Lucas test with one chain
of 332,192,850 squarings and six checkpoints. All full-size primality
decisions remain open.

Under the [independent rough-cofactor model](grid_translate_family.md),
the expected prime count lies between 2.0132 and 2.0370. A hypothetical
reader of the group parities below could find a prime with probability
at least 58.852% in this model. Computing those high-resolution parities
remains open. [Replay](grid_record_mixed.py)

## The mixed class

Take
\[
 u=41524106,\quad b=26,\quad q=2^{8u+1},\quad M=2^u+1,\quad
 h=3u-b=124572292,\quad H=2^{h+1}.
\]
Here \(q=2\bmod M\). Within the Hasse interval \(|z|<2\sqrt q\) use
the signed traces
\[
 z=3\bmod M,\qquad z=1+2^h\bmod H,\qquad 3\nmid z .
\]
The odd stride gives \(M\mid q+1-z\) and \(4q-z^2=-1\bmod M\).
Because \(2^{3u}=-1\bmod M\), all the traces are given uniquely by
\[
 v=kM-2^{b+1},\qquad z=1+2^h v
   =1+k2^{4u-b}+(k-2^{b+1})2^{3u-b},\qquad n=4q-z^2.
\]
Here \(k\) is odd and \(z=2(k+1)\bmod3\), so \(k=1,3,7,9\bmod12\).
Every \(n\) is \(7\bmod24\). Each \(z=1\bmod4\), so two distinct
traces cannot have equal squares.

Put \(J=\lfloor\sqrt{8\cdot2^{2b}}\rfloor=189812531\).
For \(|k|\le J+1\),
\[
 \frac{n}{2^{8u-2b}}=8\cdot2^{2b}-(k+\epsilon)^2,\qquad
 \epsilon=\frac{k-2^{b+1}}{2^u}+2^{-(4u-b)} .
\]
The correction to \(k^2\) has magnitude below one.
The gap \(8\cdot2^{2b}-J^2\) is 94,338,007, and
\((J+1)^2-8\cdot2^{2b}>1\). Since \(z\) increases linearly,
the exact range is \(-J\le k\le J\). Each allowed residue has
31,635,422 positions. The central subset \(|k|<2^{27}\) alone
contains 89,478,485. The size bounds are
\[
      2^{332192822}<n<2^{332192851}.
\]
The lower bound uses the gap above, which exceeds \(2^{26}+1\).

## A fixed seed

Write \(K=(n+1)/H\). Then
\[
 K=\frac{4q}{H}-\frac H4v^2-v=-H/4-v\bmod H .
\]
Here \(4q/H\) is divisible by \(H\) and \(v\) is odd, so \(K\) is odd.
Also \(|v|<2^{u+29}<H/8\) and \(n+1\le4q\le H^3/16\).

Use Lucas traces \(V_j=t^j+t^{-j}\), where \(t+t^{-1}=10\).
For prime \(n\), the symbols \((6\mid n)=(12\mid n)=-1\) follow
from \(n=7\bmod24\). Thus \(t=5+2\sqrt6\) satisfies \(t^n=t^{-1}\).
The identities \((t+1)^2=12t\) and \((t+1)^{n+1}=12\) give
\(t^{(n+1)/2}=-1\), equivalently \(V_{(n+1)/4}=0\bmod n\).

Conversely, suppose at every prime \(p\mid n\) there is some odd
integer \(m_p\) with \(t^{H m_p/2}=-1\) over the residue field or
its quadratic extension. Then the two-part of the order of \(t\)
is exactly \(H\). Frobenius fixes \(t\) or sends it to its inverse,
so \(p=\pm1\bmod H\). If \(n\) is composite, its residue \(-1\bmod H\)
allows grouping the factors as \(n=(AH-1)(CH+1)\), \(A,C\ge1\).
This gives
\[
 K=HAC+A-C,\qquad |A-C|\le AC\le K/(H-1)<H/8 .
\]
The residue \(-H/4-v\) has distance greater than \(H/8\) from
zero, a contradiction. In particular the direct Lucas test is exact.

## One sparse doubling chain

Let \(w=k-2^{b+1}\). The signed terms of \((n+1)/2\), in increasing
order of their power of two, are
\[
 -w2^h,\quad -k2^{h+u},\quad -w^2 2^{2h-1},\quad
 -wk2^{2h+u},\quad -k^2 2^{2h+2u-1},\quad 2^{8u+2}.
\]
Starting at 10, iterate \(x\mapsto x^2-2\bmod n\) through step
\(8u+2\), saving the six indicated traces. At each checkpoint a
short trace ladder for the absolute coefficient gives the trace
of the full term, using \(V_{a b}(t+t^{-1})=V_b(V_a(t+t^{-1}))\).
Every coefficient fits 57 bits.

For the three traces \(x,y,z'\) of one triple, put
\[
 A=xy,\quad C=x^2+y^2-4,\quad
 F=X^2+z'^2-4-C,\quad G=A-z'X,\quad
 P(X)=F^2+AFG+CG^2 .
\]
The two traces for the first pair with either sign are the roots
of \(T^2-AT+C\). For each such \(T\), adding or subtracting the
last index gives the roots of \(X^2-z'TX+T^2+z'^2-4=F+GT\).
Taking the product gives the displayed monic quartic. With \(P,Q\)
the two triple polynomials, accept if
\(\operatorname{Res}_X(P(X),Q(-X))=0\bmod n\).

At a prime the actual signed sum has power \(-1\), giving opposite
traces for its two groups. Conversely, at every prime divisor a
zero resultant supplies two signed triple indices \(a,c\) with
\(V_a=-V_c\). Thus \(t^a=-t^{\pm c}\). In every possible combined
signed index the first term is an odd multiple of \(2^h\) and all
others are divisible by \(2^{h+1}\). This is exactly the order
condition in the preceding proof. The replay uses an integer
resultant on the scaled cases. The monic quartics also permit
a fixed-size determinant modulo \(n\).

## Trial mass and the two initial parity groups

For an odd prime \(p\mid M\), the residue of \(n\) is \(-1\).
Otherwise hits require \(p=1,7\bmod8\). At each power \(p^j\) of
such a prime the two hit classes are
\[
 k=\frac{2^{3u+1}-1\ \pm\ 2^{4u+1}\sqrt2}{2^h M}\pmod{p^j}.
\]
Lift both roots until neither has a representative in \([-J,J]\).
The [existing progression sieve](grid_translate_family.py) tracks
the parity of each small-prime valuation. Write \(S\) for the part
of \(n\) supported on primes through \(Z=65535\).

| \(k\bmod12\) | \(S=1\) | Nontrivial square \(S\) | Nonsquare \(S\) |
|---:|---:|---:|---:|
| 1 | 5,920,455 | 414,652 | 25,300,315 |
| 3 | 5,923,241 | 414,005 | 25,298,176 |
| 7 | 5,921,134 | 414,053 | 25,300,235 |
| 9 | 5,920,757 | 414,137 | 25,300,528 |
| Total | 23,685,587 | 1,656,847 | 101,199,254 |

At \(n=7\bmod24\) the ordinary class-number sum has parity
\(\tau(n)/2\bmod2\), where \(\tau\) counts positive divisors.
Every prime contributes one. Any composite with a one has form
\(p d^2\) for a prime \(p\) and \(d>1\).
[Parity identity](grid_igusa_witt.md)

A query at \(k=c\bmod 2^j\) uses the single signed trace class
\[
 z=1+2^h(cM-2^{b+1})\bmod 2^{h+j}M,\qquad 3\nmid z.
\]
If either of the initial groups \(k=1,3\bmod4\) has odd parity,
query one child of the odd group to select its odd child. Continue
through modulus \(2^{29}>2J\) to isolate a single hit. This uses
at most 29 exact queries including the two initial queries.
The odd stride and binary refinement both enter these queries.

For the model, independently replace each cofactor \(n/S\) by
a uniform integer in its dyadic interval \([X,2X)\), of the same
residue modulo 24, free of primes through \(Z\).
The 5,472 active prime powers have total prime bit lengths 79,100,
so \(S<2^{79100}\) and \(X>2^{332110000}\).
The [same explicit progression estimates](grid_translate_family.md#trial-counts-and-model)
therefore bound the prime probability of a replacement by
\(l=85\cdot10^{-9}\) and \(u_0=86\cdot10^{-9}\) on either side.
The replay checks both inequalities with ball arithmetic.
Among the \(S=1\) positions the model gives probability at least
\(1-(1-l)^{23685587}>0.86644\) of at least one prime.
Even at the upper rate the 50% threshold using individual tests
is 8,059,851.

For \(S=1\) the two groups have sizes \(A=11841212,\ C=11844375\).
The probability that at least one prime count is odd is at least
\[
 1-\frac{(1+(1-2l)^A)(1+(1-2l)^C)}4>0.67876 .
\]
With \(D=1656847\) nontrivial square parts, the chance that all
these avoid prime cofactors is at least \((1-u_0)^D\), independently.
On any square-part label, a remaining composite hit requires a
rough cofactor \(p d^2\) with \(d>Z\). For \(d\le X^{1/4}\), the
same prime bound on the reduced interval gives at most
\(3u_0/d^2\) for each \(d\). For larger \(d\), counting all
multiples of \(d^2\) gives \(O(X^{3/4})\) integers. For nonsquare
\(S\), a hit requires a square cofactor. The latter two events
together cost less than \(2^{-100}\) over the entire list at
these sizes. Multiply the odd-count probability by
\((1-u_0)^D\) and subtract \((A+C+D)3u_0/Z+2^{-100}\).
This gives the **58.852%** lower bound conditional on the model
and the availability of exact answers.

The [replay](grid_record_mixed.py) checked the chain, direct trace
and FLINT primality on 3,209 scaled labels including 74 primes.
It checked 16 trial statuses independently by using the original
trace formula at each prime power. Total cost was about 3.1 CPU
seconds on one low-priority thread.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_mixed.py
~~~
