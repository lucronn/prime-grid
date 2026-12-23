# Three signed-byte accumulators for a scaled four-point transform

All 21 distinct primes in the [older panel](gfn_warp_floor.md) and
[current panel](gfn_skip_layers.md) admit an exact three-accumulator
four-point DFT after input and output rescaling. The third reconstruction
weight depends on row parity. The ordinary radix-256 triple fails on
every field even with arbitrary diagonal rescaling.

## Construction

Take an entry (q,w,a,b,u,c,d) in the executable table below. Put
r = b/a and i = d/(cr) modulo q. The check establishes i² = −1.
For either fourth root i or −i use the matrix

    diag(a,c,a,c) × DFT4 × diag(1,r,1,r).

Even rows have coefficients from {±a,±b}. Odd rows have coefficients
from {±c,±d}. For every elementary coefficient m and j = 0,…,3 write

    m·256^j = e0 + 256 e1 + W e2   (mod q),    −127 ≤ eh ≤ 127,

with W = w for even rows and W = u for odd rows. The symmetric digit
range allows both signs. Enumerating e2 determines whether the residual
is a signed two-byte quantity. The verifier recovers every digit directly
from the table and checks all input-byte positions.

To use this on a row- and column-scaled DFT such as a four-point
root butterfly, divide the desired input scalings by (1,r,1,r) and
output scalings by (a,c,a,c). Adjacent unrestricted linear maps can
absorb those factors into their constants. If the adjoining maps are
constrained, the extra scaling operations enter the price. The result
specifies field residues. Exact signed branch representatives and
terminal carry compatibility require separate boundary checks.

## Range and price

Read the four little-endian signed bytes of each input after XOR with
0x00808080. Initialize each accumulator with 128 times its coefficient
sum on the twelve low bytes. At any partial step each such byte has
effective value 128 until used and 0 through 255 thereafter. The four
top bytes contribute at most 128 apiece in magnitude. Thus the three
accumulators y each stay within 127·(12·255+4·128) = 453,644. The low
chunk L = y0 + 256 y1 fits within 116,586,508.

Center W modulo q, let R = 2³², t = round(RW/q), and return

    L + W y2 − q floor((t y2 + R/2)/R).

A signed high product with rounding and two low multiply-adds suffice
after forming L. The signed numerator fits 64 bits. The result has
magnitude at most 257·453644 + floor(q/2 + 453644·floor(q/2)/R),
strictly below 3q/4 on each field. The low operations may use unsigned
32-bit wrap before signed reinterpretation.

For an ideal dense primitive, a group of four outputs consumes
16·12 = 192 byte MACs, saving 64 of 256. **An isolated 8×8×16 tile
still rounds twelve output columns to sixteen.** One low chunk replaces
the two chunks of the [four-column construction](gfn_byte_carry.md).
That may remove one assembly instruction per output, subject to data
movement, weight loads, scaling and reductions. A normalized scalar
four-point DFT already needs just one nontrivial field multiplier.
The table establishes an arithmetic representation. The eight-point
case with arbitrary reconstruction bases and an end-to-end cost
improvement remain open.

## Obstruction for three ordinary limbs

For the fixed weights (1,256,65536), every signed triple has magnitude
at most T = 128·65793. Let S be the nonzero residues z whose four
successive byte shifts have centered magnitudes at most T. Starting
with the interval [−T,T], intersect with its preimages under multiplication
by 256 three times. The wrapping integer is in [−2,2] because 257T < 3q.
The symmetric relaxation gives 26, 106 or 124 possible residues per field.

With P the set of all products of two elements of S, every panel field
has P disjoint from iP. A four-point DFT has a two-by-two submatrix
with cross ratio i, as does an eight-point DFT using row indices 0 and
1 and columns 0 and 2. This ratio survives row scaling, column scaling
and permutations. Thus neither matrix admits fixed three-limb weights
on all entries even with unrestricted diagonal scales and the larger
symmetric interval. The construction above varies the third weight.

## Witness search and verification

For reproducibility the finite table suffices. To search for it, draw
candidate W by updating a 32-bit state initialized to q with
state = 1664525·state + 1013904223 modulo R, then use 1 + state mod
(q−1). Skip W if two of the 255 centers W·e2 modulo q have cyclic
distance at most 2·32639. For each remaining W find the positive
centered m for which m·256^j admits the three coefficients at all
four j. This uses intervals of residuals around W·e2. For successive
centers with signed difference g = center(256·old − new) require
|g| ≤ 257·32639 and newResidual = 256·oldResidual + g. After two
steps each allowed interval of original residuals contains at most
one integer. Check the fourth shift and exclude low-byte ties at −128.
Store quotients b/a up to sign. Stop when two stored quotients differ
by a factor ±i. The witnesses below need at most 146 trial W values
per field.

Execute the following block with system Python at nice 19. It tests
every coefficient, both fourth roots, signed extrema and seeded raw
words. The 21,504 checked output rows agree with direct modular dots.
The final replay used .34 M4 CPU seconds and .36 elapsed, peak
18,202,624 bytes. Including the initial degenerate dyadic search,
pilots and temporary host search, 9.81 CPU and 10.31 elapsed,
peak 115,802,112 bytes. No accelerator allocation or elapsed credit.

~~~python
from random import Random

older = [1+(m<<21) for m in (584,581,579,578,575,554,549,543,528,521,483)]
current = [1+(m<<19) for m in (2105,2102,2097,2090,2084,2081,2070,2067,2049,2015,2010)]
rows = [
(1103626241,623376817,111181325,738056771,765522702,223177992,567711349),
(1102053377,101867466,416527088,462903646,917013980,98174305,546965111),
(1099431937,799317637,222800244,603190194,1422422,159285559,988459869),
(1095761921,823687593,175026555,488539630,962845185,489615719,1040522700),
(1092616193,636674570,312143902,443634776,807559114,97060808,145294348),
(1091043329,555896095,12120311,290473605,689913443,128922860,256343477),
(1085276161,1033407856,47926042,391221415,673397446,483824147,267947986),
(1083703297,245023056,159653371,263230559,565216732,258095823,874502456),
(1074266113,109950038,66683921,362301430,700289255,267692885,150309661),
(1056440321,270690891,387368360,428620130,790130017,462192541,383028564),
(1053818881,91973823,391199854,578402335,910859000,85776018,147012522),
(1224736769,389551799,233374125,448648043,582946127,198527365,165541250),
(1218445313,791320623,45629017,139240697,839881403,200726243,58091670),
(1214251009,232800242,169203626,875831314,708613793,438403067,431210830),
(1212153857,374128032,74707632,284856675,1062657427,408424051,1123561838),
(1205862401,244802924,18134383,807002008,3739217,85970334,362715378),
(1161822209,715009890,355031838,624882079,369271084,513718822,710938970),
(1151336449,1131755677,160560704,610959050,589501235,108519614,127697993),
(1138753537,423505762,84627005,602389300,505011595,49433359,1118910446),
(1107296257,987946493,397753188,663025952,729353809,410988830,464031546),
(1012924417,632781065,122751588,658912338,112647571,918807,236119400),
]
assert {r[0] for r in rows} == set(older+current) and len(rows) == 21

def center(x,q):
    return (x+q//2)%q-q//2

def signed_columns(x,w,q):
    for high in range(-127,128):
        low = center(x-high*w,q)
        mid = (low+128)//256
        first = low-256*mid
        if abs(first)<=127 and abs(mid)<=127:
            assert (first+256*mid+w*high-x)%q == 0
            return first,mid,high
    raise ValueError((x,w,q))

def radix_check(q,i):
    T = 128*(1+256+65536)
    assert 257*T < 3*q
    ranges = [(-T,T)]
    for _ in range(3):
        smaller = []
        for lo,hi in ranges:
            for k in range(-2,3):
                a = max(-T,(lo+k*q+255)//256)
                b = min(T,(hi+k*q)//256)
                if a<=b:
                    smaller.append((a,b))
        ranges = smaller
    possible = {a for lo,hi in ranges for a in range(lo,hi+1) if a}
    assert len(possible) in (26,106,124)
    products = {a*b%q for a in possible for b in possible}
    assert not any(i*a%q in products for a in products)
    return len(possible)

def bytes4(x):
    return [center((x>>(8*j)) & 255,256) if j==3
            else ((x>>(8*j)) & 255)-128 for j in range(4)]

rng = Random(2179)
R = 1<<32
bound = 127*(12*255+4*128)
checks = 0
for q,w,a,b,u,c,d in rows:
    r = b*pow(a,-1,q)%q
    i = d*pow(c*r,-1,q)%q
    assert i*i%q == q-1
    count = radix_check(q,i)
    for root in (i,q-i):
        for lane in range(4):
            scale,weight = (a,w) if lane%2==0 else (c,u)
            weight = center(weight,q)
            t = (weight*R+q//2)//q
            assert -(1<<31) <= t < (1<<31)
            assert 4*(257*bound+(q*(R//2)+bound*(q//2))//R)<3*q
            coefficients = [scale*pow(root,lane*j,q)*(r if j%2 else 1)%q for j in range(4)]
            columns = [signed_columns(m*(256**k),weight,q)
                       for m in coefficients for k in range(4)]
            constants = [128*sum(row[h] for n,row in enumerate(columns) if n%4!=3)
                         for h in range(3)]
            for n in range(128):
                inputs = [rng.randrange(-R//2,R//2) for _ in range(4)]
                if n < 4:
                    inputs = [[-R//2,-1,0,R//2-1][(n+j)%4] for j in range(4)]
                acc = constants.copy()
                digits = [v for x in inputs for v in bytes4(x)]
                for word,column in zip(digits,columns):
                    for h in range(3):
                        acc[h] += word*column[h]
                        assert abs(acc[h]) <= bound
                low = acc[0]+256*acc[1]
                est = (t*acc[2]+R//2)//R
                result = low+weight*acc[2]-q*est
                expected = sum(x*m for x,m in zip(inputs,coefficients))
                assert (result-expected)%q == 0 and 4*abs(result)<3*q
                checks += 1
    print(q,count)
print('Verified rows',checks)
~~~
