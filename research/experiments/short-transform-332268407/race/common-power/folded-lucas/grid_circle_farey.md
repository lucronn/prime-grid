# One circle sweep for a whole prime window

The [weighted circle test](grid_circle_tracks.md) gives a way to
search and verify all positions at once. I tested **33,554,432 distinct
numbers** from 4,026,531,857 through 8,053,063,577 at spacing 120.
It identified **5,591,473 primes**. Every answer matched a separate
sieve. The direct square rows took **0.919 CPU seconds** including the
comparison. The sieve took **0.135 seconds**.

For much thinner windows, a different implementation groups points by
neighboring rational slopes. Its sweep still visits more than
\(2^{110730934}\) directions per prize-size window. The method gives
an exact search and proof procedure with prohibitive runtime.
[Replay](grid_circle_farey.py)

The [angular covering bounds](grid_circle_cover.md) extend the
runtime obstruction to adaptive projections and convex regions
with varying lattice filters. The [cyclic experiment](grid_circle_cyclic.md)
instead evaluates periodic contributions on one progression.

## Three states per position

Take \(n_i=N+120i,\ 0\le i<L\), with \(N\equiv17\bmod120\).
Count all positive pairs \(u>t\) with \(u^2+t^2=n_i\). Exactly one
coordinate x is odd. A prime has just one pair and \(\gcd(x,n_i)=1\).
Conversely this condition proves primality by unique factorization
in the Gaussian integers. Each position starts empty. A first
primitive pair makes it a possible prime. Any imprimitive pair or
second pair rejects the position permanently. Read off the positions
with one primitive pair after completing the sweep.

The three states would need 8 MiB if packed in two bits per position
at \(L=2^{25}\). The angular replay uses one byte per state plus the
output. In the wide, small-number test the replay instead processes
chunks of \(2^{21}\) positions, accumulating counts and sums of x.
The sums give x directly for singleton counts. All 28,110,448 points
gave 5,986,098 odd counts and 5,869,825 singletons. Testing the gcd
removed 278,352 imprimitive singletons. This control uses the full
width and smaller numbers.

## Neighboring slopes for thin windows

Write \(U=N+120(L-1),\ h=\lfloor U^{1/6}\rfloor\). Enumerate the
Farey fractions \(v/d\) from zero to one of order h. Give each
fraction the slopes \(t/u\) between its mediants with its immediate
neighbors. Include the left boundary and exclude the right one,
clipping at zero and one. For neighbors \(a/b,v/d\), the determinant
has magnitude one and \(b+d>h\). At their mediant,
\(\left|d(t/u)-v\right|=1/(b+d)\). Therefore throughout the cell
\[
 |J|=|dt-vu|\le u/(h+1)\le\sqrt{n_i}/(h+1).
\]
Put \(M=du+vt,\ D=d^2+v^2\). Rotation gives
\[
 M^2+J^2=Dn_i,\qquad
 DN-\lfloor N/(h+1)^2\rfloor\le M^2\le DU .
\]
Skip a direction when this range contains no positive square.
For each feasible M use only the signed J satisfying
\[
 DN-M^2\le J^2\le DU-M^2,\quad |J|\le\sqrt U/(h+1),
 \quad J\equiv-vMd^{-1}\pmod D.
\]
For \(D=1\) the congruence is vacuous. Otherwise d is invertible
because the direction is primitive. This single congruence makes
both \(u=(dM-vJ)/D\) and \(t=(vM+dJ)/D\) integral. Keep positive
\(t<u\), the allowed norm residue and the original angular cell.
Visit zero cross product only once. These conditions give each
point exactly once, including mediant ties.

For \(W=U-N\le h^2\), a difference of square roots bounds the number
of projections per direction by \(O(1+h/d+Wd/h^3)\).
On each sign the cross-product interval has length at most
\(\sqrt{WD}\). Its residue leaves \(O(1+\sqrt W/d)\) candidates.
Summing over at most \(2d\) fractions at each denominator gives
\(O(h^2+h\sqrt W\log h)\) steps, ignoring the bit cost of arithmetic.

There are more than \(h^2/6\) directions. Among the ordered pairs
in \([1,h]^2\) at least \((2-\zeta(2))h^2>h^2/3\) are coprime by
a union bound over common divisors. Use symmetry to keep half.
At prize size \(U>120\cdot2^{332192803}
=3.75\cdot2^{6\cdot55365468}\), so \(h>(31/25)2^{55365468}\).
This gives the stated lower bound for this explicit traversal.

## Seven independent windows

Use \(q=120,\ \varphi(q)=32,\ X=2^{332192803}, L=2^{25}\).
For each window draw A uniformly in \([X,2X)\) and take
\(N=17+qA\). Each number has 100,000,001 digits. The windows use
step 120, whereas the [108-bit decoder](grid_circle_tracks.md)
uses a random common stride and different widths.

Let P be the number of primes in one window. Use the [marginal
bounds](grid_circle_single.md) \(a=1.62860429\cdot10^{-8}\) and
\(b=1.62860529\cdot10^{-8}\). For each i the index ranges over X
consecutive positions inside \([X,3X)\), hence \(E[P]\ge La\).
For pairs apply the [Selberg calculation](grid_circle_windows.md)
with sample length X, \(z=X^{0.499}\) and this q. Averaging over
distinct ordered positions gives
\[
 \frac{E[P(P-1)]}{L^2}\le
 2C\left(\frac{q}{\varphi(q)\log z}\right)^2
 +\frac{z^2(1+\log z)^2}{X}<8.55b^2 ,
\]
where \(C\le\exp(\sum_{2\le k\le200,\ (k,q)=1}1/(k(k-1))+1/200)
<1.063758\). The replay checks the inequality by ball arithmetic.

For integer P the quadratic \(P(11-P)/30\) is at most the
indicator of at least one prime, with equality at 0, 5 and 6.
The probability of a prime in one window is therefore at least
\(s=(10La-8.55(Lb)^2)/30>0.09704714\). Seven independent starts
give \(1-(1-s)^7>0.51060949\). Every prime in a completed sweep is
recognized exactly. These probabilities concern which numbers the
draws contain. The experiment used small numbers.

## Timing and checks

The replay checked complete point lists against direct integer
enumeration on 944 labels at nine angular orders, for 72 comparisons
covering 813 distinct points. It checked primality with FLINT,
including endpoints and ties, and compared the visible windows with
the HTML sieve. The larger test used independent progression sieving.

Each timing below is the median CPU time in microseconds for eight
consecutive positions. The first column of times uses the [previous
three-norm implementation](grid_circle_arcs.md) separately per
position. The next two use the new single-circle implementation.
The last uses FLINT primality directly.

| First label | Three norms | Eight sweeps | One shared sweep | FLINT |
|---:|---:|---:|---:|---:|
| 1,048,577 | 40,209 | 120.2 | 76.6 | 0.930 |
| 16,777,217 | 84,101 | 300.4 | 121.2 | 0.842 |
| 268,435,457 | 226,135 | 839.0 | 233.6 | 1.042 |
| 4,294,967,297 | 582,128 | 2,103.0 | 470.4 | 1.148 |

Sharing reduced the time for the last eight positions by about
4.47 times over separate single-circle sweeps. Direct primality
testing was about 410 times faster than the shared sweep there.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_farey.py
~~~
