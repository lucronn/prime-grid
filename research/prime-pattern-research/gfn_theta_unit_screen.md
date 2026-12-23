# Truncated products for the shift-four terminal join

## Protocol fixed before the offline run

The existing shift-four search has two lists of 2,400 products.
Compare a replacement for the last multiplication and bucket tag
with the same cached operands, sieve information and direct powers.
This is a screen implementation experiment, with identical removal
rules and no training, ranking, label selection or primality forecast.
The fixed exponent is \(L=2^{23}\). Transfer is tested across
modulus widths, since the search does not vary L.

* Greedily choose the cache operand covering most unassigned outputs,
  breaking ties by original slot number. Measure the count V of chosen
  operands and separately the subset whose original values remain live.
  Charge 18 limb multiplications per chosen operand and 9 per output,
  against the existing 21 plus 3 per output. Require at least a 30%
  reduction in this terminal count, and flag any excess over 32 KiB
  with the existing two-block layout. Measure the cost of keeping
  live originals, including the left seeds needed for inverse expansion.
* Use the first prime \(q=1+2^{24}k\) at or above
  \(k=5\cdot 2^{b-27}\) for b = 41, 46, 73, 79 and 84.
  Also use the first composite at or above the analogous 7 start
  at b = 84 coprime to all axes. Use Python Random(202612212924)
  for a uniform common multiplier and rotation per q. Compare every
  terminal product with direct modular powering and every reported
  pair with the complete exact join on these six positions. Check
  the independently computed signed reductions against the truncated
  products. Any mismatch rejects this implementation.
* Force both ambiguity cases with complementary products, checking
  a bucket wrap and a false coincidence. Count walked links and exact
  confirmations. No elapsed-time credit without a measured, complete
  paired screen, including setup, conversion, carries and storage.

## Rule and proof

The underlying divisor screen already rejects every verified strike,
including even multiplicity. A condition on squarefree parts alone
does not increase that yield. Instead exploit the fact that the
[device join](gfn_wave.cuh) needs terminal residues only to schedule
confirmations. It can check all proposed hits by ordinary powering.

Write \(R=2^{87}, T=2^{96}, D=2^{31}, W=2^{128}\), with
\(q=1+2^{24}k < 2^{84}\). Take the *positive* right key. Each
axis output consists of two or three earlier cache entries. Choose
one as X and use the other as Y, first combining the other two by
ordinary Montgomery multiplication for a triple. Thus \(0<X,Y<q\),
and the two raw terminal products modulo q are \(R^2 x^L\) and
\(R^2 (16y)^{-L}\). The seed mask ensures these are units.

For one common \(0\le S<q\), form \(P=S q^{-1}\bmod TW\) once.
For each designated X and then each output compute

\[
 v=\left(1+\left\lfloor{XP\bmod TW\over T}\right\rfloor\right)\bmod W,
 \qquad t=\left\lfloor{vY\bmod W\over T}\right\rfloor\bmod D .
\]

To see why it works set
\(m=SXq^{-1}\bmod T,\ u=(SX-mq)/T+q\).
Then \(0<u<(1+1/4096)q\) and \(vq\equiv u\pmod W\).
Indeed \(XP\bmod TW\) has low part m and division of the
remaining congruence by T gives the claimed identity. Similarly
\[
 z=(uY-(uYq^{-1}\bmod T)q)/T
 \quad\Longrightarrow\quad
 -q<z<q/2048,\quad t=zq^{-1}\bmod D.
\]
Here \(z\equiv SXY/T^2\bmod q\). For a true strike
\(q\mid (16xy)^L+1\), the sum of the two z values is therefore
a multiple of q in \((-2q,q/1024)\). The only possibilities
are \(-q,0\). Hence **probe both \(-t_r-1\) and \(-t_r\) modulo D**.
Adding the one in v keeps u positive and avoids a third case.
The proof also covers composite moduli and nonunit scales.

Store \(t_\ell+c\bmod D\) and add the same c to each probe.
Use the high 11 bits for the head, the low 20 along with a 12-bit
link for the record. Visit a common bucket just once. Uniform c
independent of S gives \(2400/2^{20}\) expected extra probes per
join. Compare the full tags before exact confirmation using the
original unscaled bases. Coincident tags can increase work but
cannot by themselves remove a candidate.

## Randomization and accidental matches

For a fixed nonhit, let \(g=\gcd(q,(16xy)^L+1)\), \(h=q/g>1\).
Every prime dividing g sees order \(2^{24}\) for the base, so
\(g\equiv h\equiv1\bmod 2^{24}\) and \(h\ge 2^{24}+1\).
For uniform S modulo q the integer
\(n=(z_\ell+z_r)/g\) is uniform **modulo h**. The modular multiplier
after dividing by g is a unit modulo h. The actual integer lies in
\((-2h,h/1024)\). A false tag match requires n or \(n+h\) to
be a multiple of D. Both possible integers lie in
\((-2h,(1+1/1024)h)\), and each multiple specifies only one
residue modulo h. Thus the false match probability is at most
\[
 1/h+(3+1/1024)/D.
\]
Summing over 5,760,000 pairs gives fewer than .352 expected false
confirmations per q, or .00805 for a prime above \(2^{72}\).
This is an expectation over the common scale. No independence among
different pairs is needed, and the bound does not give a tail law.

There is also a uniform bound on walked links for nonhits.
Set \(A=2^{20}\). A visited pair satisfies
\(t_\ell+t_r\bmod D\in[-A,A-1]\bmod D\), so
\(n\equiv hs\bmod D\) for some integer s in that interval.
Write \(h=1+2^{24}j,\ d=\gcd(j,128),\ p=128/d\).
In each group of p consecutive s beginning at a, the numbers
\(hs-(s-a)\) visit a translated grid modulo D of spacing
\(d2^{24}\), exactly once each. For allowable n the translated
integers \(n-(s-a)\) lie in an interval of length at most
\((2+1/1024)h+p-1\). Each such grid point fixes s in the group
and hence n. Dividing the grid count by h, and summing over
\(2A/p\) groups, bounds the walk probability by
\[
 {2A\over D}\left(2+1/1024+{p-1+d2^{24}\over h}\right)
 \le {3+1/1024+127/(2^{24}+1)\over1024}.
\]
The expected count is below 16,881 plus true hits. For any fixed
scale, including zero, correctness follows separately from the
two-residue proof. Efficient scale generation still needs timing.

## Offline checks and cost

The [reference](gfn_theta_unit_screen.py) reconstructed all
28,800 raw product residues from the cached graph against direct
powers, and checked the two truncated reductions by explicit signed
division. Each complete join agreed with a separate lookup of the
exact residues. The final column counts visited links.

| Bits | q | True hits | Confirmations | Walked |
| ---: | ---: | ---: | ---: | ---: |
| 41 | 1375362613249 | 42 | 42 | 2,830 |
| 46 | 43980666437633 | 1 | 1 | 2,875 |
| 73 | 5902958103587190734849 | 0 | 0 | 2,773 |
| 79 | 377789318629571751313409 | 0 | 0 | 2,826 |
| 84 | 12089258196146291830947841 | 0 | 0 | 2,867 |
| 84 composite | 16924961474604808512995329 | 0 | 0 | 2,907 |

No natural probe crossed a bucket boundary. At both 84-bit moduli
take \(S=T\bmod q\), operands \(X_\ell=x,X_r=q-x,Y_\ell=Y_r=x\).
The cases \(x=1,2^{48}\) realize sums \(-1,0\bmod D\) respectively.
Omitting either probe loses a constructed hit. The forced wrap
exercised both buckets and an injected duplicate tag with one
failed confirmation. These are arithmetic controls on fixed axes.
Several widths reuse earlier project fixtures. The controls do
not test statistical transfer of an exponent predictor.

With 32-bit limbs the low seven words of a three-by-seven product
need \(7+6+5=18\) limb products. The low four words of a four-by-three
product need \(4+3+2=9\). The [current last product and tag](gfn_progression.cuh)
use 18 full and three low limb products, then three full products.
The greedy cover selects 242 and 262 inputs, 158 and 71 of which
remain live also in ordinary form. The terminal count falls from
115,200 to **52,272**, down **54.625%** before per-q setup.

Retaining 907 and 778 ordinary triples, including all left seeds
and inverse starts while inserting, requires a packed live footprint
of 32,548 and 31,320 bytes including heads, links and four words per
preweight. The existing assembly cache also fits these maxima.
This is a liveness count. Realizing it needs an offline slot map,
all designated inputs read before overwrites, and synchronization.
Each side has fewer designated slots than the existing 416 lanes.
Only 220 bytes of slack remain at the left peak under 32 KiB.

The [wave schedule](gfn_group_seeds.md) has 15,364 products,
of which \(254\cdot20+2\cdot17+135\cdot23+2=8,221\)
are diagonal squares saving three limb products each. Including
4,800 affine tags gives 312,381 counted limb products per passing
join. The difference of 62,928 is 20.145% of this subset. It
excludes the change in setup for P and randomness, 29-to-32-bit
repacking, carry propagation, cache remapping, register pressure,
barriers, index generation, walking and confirmations. The mask
and Euler gate still run on the same positions. No training or
additional primality information enters either arm.

Let f be the measured fractional saving on the **complete variable
high screen**, and C any extra campaign setup in T4-years. At
fixed odds the price change is \(C-1429.158890 f\), from the
[screen tariff](gfn_wave.md) including the existing 29.701008
years of setup. Holding proof, replay, retries and all other
charges fixed, the [reference totals](gfn_wave_prefix_law.md)
are **112,729.032848 and 113,852.375993 T4-years**. A sensitivity
setting f equal to the bare limb fraction and C to zero saves
287.90 years, or .2554% and 1.00256× nominally. This is not a
timing estimate. Even a free variable screen saves at most
1,429.16 years. Current cost credit is zero.

Next test an independently implemented packed limb join with
all per-position setup and a matched complete timing. At C = 0
the conservative density requires a saving above 7.9664% in the
variable charge to save .1% overall. The present six positions do
not support a timing interval or independent device validation.

Offline on the M4 the run took .82 user plus .09 system CPU
seconds, 1.00 elapsed and 76,021,760 bytes peak RSS. No GPU or
cloud. Reproduce with assertions enabled from the project root.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_theta_unit_screen.py
~~~
