# What simultaneous axis messages can reveal about discoveries

## A missing pair in the support · December 21, 2026

Use the [fixed public history and independent column law](gfn_discovery_channels.md#model-and-disclosures).
Each of the 4,800 axis keys may send any one of at most
\(2^b\) messages about the entire sequences of **all** odd
seeds dividing that key. Fix the functions before disclosure.
Random coins are independent of the hidden table and the
prime flags' terminal coins. Shared encoder coins are allowed.
Count every observable channel in the message alphabet.

Join two odd seeds by an edge when some sending key contains
both. Call a row ordinary if its support contains a missing
pair, and exceptional if its support is a clique. A single
key covering a row's support could transmit its complete
survival bit, before independent terminal thinning. Pairwise
coverage alone need not provide that capability.

Let \(K=13\cdot2^{56}\), and write \(d=10\) for an upper
bound on any coefficient \(v_{ij}\). The [inventory check](gfn_discovery_channels.py)
bounds each axis multiplicity by five. If p,q are a missing
pair in a row, they must occur on opposite axes, each on just
one axis. Both coefficients in that pair are therefore at
most five. Work with finite columns, at most r conditioned
ordinary rows and \(K>dr+1\).

### Removing a batch of conditions

For a fixed ordinary set S of size at most r let \(H_S\)
mean that all its rows win. Choose a missing pair p,q from
one of those rows. Remove **all** rows T of S containing
both pivots. Write \(O=S\setminus T\). Compare the law Q
given \(H_S\) with P given \(H_O\). The terminal draws of
ordinary rows drop out of both laws on the table. Put
\[
 a=\sum_{i\in T}v_{iq},\qquad c=\sum_{i\in T}v_{ip},
 \qquad V_r=\sum_{k\ge K}(k-dr)^{-2}\le (K-dr-1)^{-1}.
\]

Reveal Z, the full sequences of all seeds except p and q.
Under P given Z the two remaining sequences X and Y are
independent, with independent columns. At each k their
coordinates are uniform on restricted sets of size at least
\(k-d|O|\). Indeed each retained row sees at most one pivot,
and its congruence excludes at most d values for that pivot.
Both laws before revealing Z still factor across columns.

Given X and Z, crossing rows exclude at most a more Y values
at k, since a congruence with coefficient v excludes at most
\(\gcd(v,k)\le v\) values. The reverse bound is c. Write
\(L=k-d|O|\). The Q-channel from X to Y given Z has total
variation diameter at most \(a/(L-a)\le a/(k-dr)\). Its rows
are uniform on subsets of the P-alphabet of Y, each missing at
most a entries. The surviving fraction as a function of X has
oscillation at most \(a/L\) and mean at least \(1-a/L\).
The [variance bound](gfn_discovery_channels_audit.md#one-column)
then gives
\[
 D(Q_{X_k\mid Z}\Vert P_{X_k\mid Z})\le
 \frac{a^2}{4(k-dr)^2}.
\]
The reverse drift uses c. Also the probability under P of
passing the crossings at this column given Z lies between
\(1-\min(a,c)/L\) and 1. Applying the same variance bound
to this conditional probability gives the Z-marginal drift
with \(\min(a,c)\) replacing a. Sum over columns in all
three bounds. Revealing Z requires paying this third drift.

Given Z and the encoder coins, all messages are functions
of X alone, Y alone or already fixed. Let \(L_p,L_q\)
bound the respective conditional entropies in **bits** under
Q, averaged over Z and coins. With \(f_p\) sending keys using
p, \(L_p=f_p b\) suffices and likewise for q. Under P given
Z and coins the two groups are independent. Under Q their
conditional mutual information is at most
\(\min(aL_p,cL_q)\log 2/(K-dr)\) nats by the
[product-channel contraction](gfn_discovery_channels_audit.md#relative-entropy-and-joint-messages)
applied in either direction. Its hypotheses hold given Z
because the conditioned pairs are independent across columns.
Conditional KL against the product reference is this mutual
information plus the two message marginal drifts, each bounded
by its input drift. Add the Z drift and discard Z and coins
by data processing. For the full transcript M this proves
\[
 D(Q_M\Vert P_M)\le
 \frac{\min(aL_p,cL_q)\log 2}{K-dr}
 +\frac{a^2+c^2+\min(a,c)^2}{4}V_r. \tag{1}
\]

### From batches to arbitrary selections

Use \(h(P,Q)=\|\sqrt P-\sqrt Q\|_2\). It satisfies the
triangle inequality, \(h^2\le D(Q\Vert P)\) by Jensen's
inequality and \(\mathrm{TV}\le h\) by Cauchy–Schwarz.
Fix a single order of oriented missing pairs before choosing S.
Assign each ordinary row i to its first such pair \(p_i,q_i\)
in this order. Process batches in that order on S. Each row
belongs to exactly its assigned batch. Define
\[
 w_i=\frac{L_{p_i}v_{i q_i}\log 2}{K-dr}
       +\frac{3(v_{i p_i}^2+v_{i q_i}^2)}{8}V_r .
\]
Here \(L_p\) must hold for all batches of size at most r
and all their conditioning sets of total size at most r.
The square root of (1) is at most
\(\sum_{i\in T}\sqrt{w_i}\). Use
\(\min(a,c)^2\le(a^2+c^2)/2\), then the Euclidean triangle
inequality on vectors with coordinates proportional to
\(\sqrt{L_pv_{iq}},v_{ip},v_{iq}\). The sum of the first
coordinates dominates the square root of their summed squares.
Summing over batches and applying Cauchy–Schwarz yields
\[
 h(P_{M\mid H_S},P_M)\le h_S=\sum_{i\in S}\sqrt{w_i},
 \qquad
 \operatorname{mean}_{|S|=r} h_S^2\le h_r^2=r^2\bar w,
\]
where \(\bar w\) is the mean over n ordinary rows. One
simplification orders by increasing \(L_p\) and bounds
\(w_i\) by \(5L_{p_i}\log 2/(K-dr)+75V_r/4\).
This needs only the mean least endpoint capacity.

Allow the decoder arbitrary joint processing of the messages,
policy randomness and binary test feedback. Include fixed
policy coins in the transcript. Use its slate with all answers
set to misses, capped at \(t\le n\) distinct ordinary rows.
The real policy agrees until the first hit. For any transcript
event G take \(A_S=\{S\subseteq\text{slate}\}\cap G\).
Write \(p_S=P(A_S)\), \(a_S=P(A_S\mid H_S)\), now using P
for the original law. By data processing
\[
 |a_S-p_S|\le \min\{h_S,\,2h_S\sqrt{p_S(1-p_S)}+h_S^2\}.
\]
For the second bound expand the probability difference
against \(1_{A_S}-p_S\) using
\(Q-P=2\sqrt P(\sqrt Q-\sqrt P)+(\sqrt Q-\sqrt P)^2\).
Each slate includes at most \(\binom tr\) r-sets. Thus
\[
 v_r=P(G)\binom tr/\binom nr,\quad z_r=\min(v_r,1/2),\qquad
 \operatorname{mean}|a_S-p_S|\le
 d_r=\min\{h_r,\,2h_r\sqrt{z_r(1-z_r)}+h_r^2\}.
\]
This uses Cauchy–Schwarz and concavity of \(p(1-p)\).
Replacing \(P(G)\) by 1 is conservative.

In the control, draw a fresh independent copy of the whole
ordinary label vector, preserving its joint distribution.
The change in the probability of G and at least one ordinary
hit is bounded by the [same moment argument](gfn_discovery_channels.md#from-fixed-rows-to-a-selected-list).
For odd R the absolute error is at most
\[
 \Delta_R=\sum_{r=1}^{\min(t,R)}\binom nr u^r I_r d_r
             +\binom tR u^R I_R,\qquad
 I_r=\exp\!\left(\frac{256\binom r2}{K-r-1}\right).
\]
Indeed the r-th moment difference restricted to G is
\(\sum_S P(H_S)(a_S-p_S)\), with \(P(H_S)\le u^r I_r\).
Use R and R−1 Bonferroni terms in opposite directions, paying
the control's R-th moment once. If \(t<R\) the last term is
zero. For ordinary jobs alone take G certain.

### Granting every exceptional outcome for free

Give the decoder all exceptional flags before selection.
Put their independent terminal coins among the revealed coins
in the proof of (1). Every exceptional row sees at most one
pivot of every batch. Its flag is thus a further individual
message after revealing Z and coins. With \(g_p\) exceptional
rows containing p, use \(L_p=f_pb+g_p\), or the sharper
\[
 L_p=f_pb+g_p\,h_2\!\left(\min\left\{\tfrac12,
             u\exp\left(\frac{256r}{K-1}\right)\right\}\right)
\]
where \(h_2\) denotes binary entropy in bits and \(u\)
bounds the marginal win probability. To see this, let e be
exceptional and consider a column where e is active. If m
conditioned ordinary rows are active, the chance e strikes
while they survive is at least \(1/k-256m/k^2\) by the
[pair bound](gfn_discovery_neighbors.md#cross-pair-bounds).
Dividing by their survival probability, at most one, preserves
that lower bound. The conditional to marginal survival ratio
for e is therefore at most \(1+256r/(k(k-1))\).
Multiplying over k gives the exponent \(256r/(K-1)\).
Conditional entropy averaged over Z and the coins cannot
exceed the entropy given just the ordinary wins.

Take G to be no exceptional win. Grant every exceptional
discovery regardless of selection and still allow t ordinary
tests. By [one-column replacement](gfn_prime_dependence.md#replacing-one-progression-prime-at-a-time)
the control given any slate and G misses all ordinary jobs
with probability at least \((1-u)^t-\epsilon\), where
\(\epsilon=256/(K-1)\). If there are m exceptional rows,
\(P(G)\ge(1-u)^m-\epsilon\) by the same argument. Thus
\[
 P(\text{any discovery})
 \le 1-P(G)((1-u)^t-\epsilon)+\Delta_R
 \le 1-(1-u)^{m+t}+2\epsilon+\Delta_R
\]
in the physical range. This grant is an upper bound on
the original policy. The exceptional terms charge the
possibility of revealing their outcomes. The argument
provides no small-gain theorem for selecting within a
general clique. All bounds are conditional on the observation
law and the inherited calibration assumptions.

### Exact finite check

Use sending supports \(\{x,z\},\{y,z\}\). Keep
\(x+z\ne0,\ 2y+z\ne1\) as reference conditions and add
\(x+2y+z\ne0,\ 2x+y\ne1\) as a single crossing batch.
Here \(a=c=3,\ d=2,\ r=4\). The check enumerates every
feasible z, both pivot directions and all pairs of fibres.
The third drift was positive at both moduli.

| k | Reference | With crossings | Z chi-square | Largest conditional pivot chi-square |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 3,600 | 3,180 | 6/98315 | 163/17672 |
| 21 | 8,400 | 7,619 | 614/58049161 | 1/1274 |

One offline M4 thread took .18 CPU seconds, .20 elapsed and
19,529,728 bytes peak RSS. Reproduce with Python 3 and the
standard library.

~~~python
from itertools import product
from fractions import Fraction as F
from collections import Counter
for k in (16,21):
    base = [(x,y,z) for x,y,z in product(range(k), repeat=3)
            if (x+z)%k and (2*y+z-1)%k]
    hit = [(x,y,z) for x,y,z in base if (x+2*y+z)%k and (2*x+y-1)%k]
    def drift(a,b):
        p,q = Counter(a),Counter(b)
        return sum(F(v*v,p[i]) for i,v in q.items())*len(a)/len(b)**2-1
    h = F(3,k-8)
    dz = drift([v[2] for v in base], [v[2] for v in hit])
    assert dz <= h*h/4
    md = []
    for z in range(k):
        for i in (0,1):
            A,B = [[v[i] for v in rows if v[2]==z] for rows in (base,hit)]
            md.append(drift(A,B))
            assert md[-1] <= h*h/4
            fibres = [{v[1-i] for v in hit if v[2]==z and v[i]==x} for x in set(A)]
            assert all(1-F(len(a&b),max(len(a),len(b)))<=h
                       for a,b in product(fibres, repeat=2))
    print(k,len(base),len(hit),dz,max(md))
~~~

### Open route for cliques spread over several keys

Here is a separate reduction for the original simultaneous
messages. Allow a fixed set S of r rows, each with no single
key covering its whole support. This includes cliques with that
property. Drop the grant of exceptional flags for this argument.

Define \(\eta_h(c,m)\) using h binary strings of length m.
Player j sees every string except j's own. Simultaneous
messages of total length at most c bits and shared randomness
are allowed. Take the supremum, over all protocols, of the
minimum acceptance probability on inputs with exactly one
all-ones position minus the maximum acceptance probability
on inputs with none. This is the public-coin number-on-forehead
unique set disjointness problem, with acceptance denoting an
intersection.

Suppose for row i with \(h_i\) seeds one has
\(\eta_{h_i}(4800b,m)\le A_i m^{-\gamma}\) for all m,
with \(0<\gamma<1\). Write \(\rho_k\) for the probability
some active row in S strikes at k. Set
\[
 w_k=\frac1{k(1-\rho_k)},\quad \omega=\frac1{K-r},
 \quad \lambda_i=\sum_{k:\ i\ {\rm active}}w_k,\qquad
 G_i=\operatorname{lcm}_{j\in\operatorname{supp}(i)}v_{ij}.
\]
Then the total variation of the messages given \(H_S\)
from their original law is at most
\[
 \frac{256\binom r2}{K-r-1}
 +\sum_{i\in S}\left(
 \sqrt{G_i\omega\lambda_i}
 +\frac{A_i(2G_i\omega)^\gamma\lambda_i^{1-\gamma}}
 {1-\gamma}\right). \tag{2}
\]
The parameters satisfy \(w_k\le\omega\) and
\(\lambda_i\le\log(1/l)/(1-r/K)\) if the individual win
probabilities are at least l. The latter follows by bounding
the log of the no-strike product. A useful numerical envelope
for \(\eta\) remains to be established here.

**Interpolating the no-strike law.** Let \(\mu_k\) denote
the original column, \(Q_k\) its law given no strike in S,
and \(\mu_{ik}\) its law given a strike on i. For any test
of the transcript taking values in [0,1], interpolate the
product distribution using
\((1-\theta)\mu_k+\theta Q_k\) at each column. In its
derivative one column at a time contributes \(Q_k-\mu_k\).
Replace this by
\[
 \sum_{i\ {\rm active}}w_k(\mu_k-\mu_{ik}).
\]
The absolute error on that test is at most
\(256\binom r2/[k(k-r)]\). Indeed the excess count of
strikes beyond the first has expectation at most the sum
of pair probabilities. The signed error is this excess
measure minus its mass times \(\mu_k\), up to sign and
the factor \(1/(1-\rho_k)\). Summing gives the first term
of (2).

Write \(\beta=1-\theta>0\). Independently include each
column in B with probability \(\beta\). Use the original
law on B and the no-strike law elsewhere. The derivative
after replacement equals the expectation over B of the
weighted differences with a single planted strike in B,
summed by i and divided by \(\beta\). Indeed conditioning
on \(k\in B\) leaves every other inclusion independent.

**Nonunit coefficients.** Fix B and i. Restrict to its
active k in B and give all other columns as public draws.
For each such k write \(g=\operatorname{lcm}_j\gcd(v_{ij},k)\),
using just the support. The independent terms \(v_{ij}X_{jk}\)
modulo k decompose as a low residue modulo g plus g times
an independent uniform high residue modulo \(k/g\).
An independent uniform choice inside each multiplication
fibre recovers the original seed. This decomposition holds
because each \(\gcd(v_{ij},k)\) divides g and g divides k.
Reveal the low residues and fibre randomness. By primitivity
the low sum matches the target modulo g with probability
\(1/g\). Call this event J at k. Given J a strike amounts to
one specified sum of high residues modulo \(k/g\).

Write \(u_k=w_k g1_J,\ W=\sum u_k\) on these active positions.
The weighted planted law reweights each low law by \(g1_J\)
when its column is chosen. The difference due to the low
residues alone costs at most
\(\tfrac12\sqrt{\operatorname{Var}W}\) on a [0,1] test,
since the centered weight has mean zero. Conditional on B
the variance is at most \(G_i\omega\sum_{k\in B:\ i\ {\rm active}}w_k\)
by independence.

**Planting one high sum.** For fixed lows with \(W>0\),
choose \(m=\lfloor W/\max u_k\rfloor\). A uniform position
among m publicly sampled distinct columns can have distribution
\(u_k/W\). The vector \(mu_k/W\) has entries between zero
and one and sum m, hence is a mixture of m-subset indicators
by successively rounding pairs of fractional entries while
preserving their means. Randomly order the sampled columns.

At each sampled position draw a public uniform high vector
conditioned on the specified sum. For seed j add a fresh
independent uniform public mask to its entry if bit j at
that position is zero. Any zero makes the whole high vector
uniform because the remaining coordinates of a sum-constrained
vector are independent uniform. An all-ones position preserves
the planted sum. Choices across positions are independent.
Each sending key omits at least one seed j of i and can
therefore be simulated by player j. The resulting protocol
has the same null test probability on every disjoint input
and the same planted test probability on every unique input.
Complement the test if needed. The weighted high difference
is thus at most
\[
 W\eta_{h_i}(4800b,m)\le
 A_i(2G_i\omega)^\gamma W^{1-\gamma}.
\]
Zero total weight contributes zero. Averaging over B and
the lows gives \(E W=\beta\lambda_i\). Use Jensen on
both terms, divide by \(\beta\) and integrate from zero
to one to obtain (2).

**Finite check of the planting step.** For coefficients
(2,3,5) and target 1, moduli 12 and 18 give g=6. Exactly
288 of 1,728 and 972 of 5,832 triples pass the low check.
There are 144 and 324 full strikes. All 40 combinations
of a high target and a three-bit input produced the required
uniform law. A separate standard-library pass used .02 CPU
seconds, .04 elapsed and 15,941,632 bytes peak RSS.

~~~python
from collections import Counter
from itertools import product

for k in (12, 18):
    vectors = list(product(range(k),repeat=3))
    strikes = [x for x in vectors if (2*x[0]+3*x[1]+5*x[2]-1)%k==0]
    low = [x for x in vectors if (2*x[0]+3*x[1]+5*x[2]-1)%6==0]
    assert len(low)*6 == k**3 and len(strikes)*k == k**3
    high = list(product(range(k//6), repeat=3))
    for target in range(k//6):
        starts = [x for x in high if sum(x)%(k//6) == target]
        for bits in product(range(2), repeat=3):
            counts = Counter(tuple((u+(1-b)*v)%(k//6) for u,b,v in zip(x,bits,y))
                             for x,y in product(starts,high))
            assert set(counts) == set(starts if all(bits) else high)
            assert len(set(counts.values())) == 1
    print(k,len(low),len(strikes),8*(k//6))
~~~
