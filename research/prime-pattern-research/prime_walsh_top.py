"""Exact witnesses for deterministic top-six ranking of reflected Walsh coefficients."""

from fractions import Fraction as F
from math import comb, factorial, isqrt

from flint import fmpz_poly

from probe import LO


SIZE = 2**24
END = 15360
# Integer witness in the even orthonormal Krawtchouk basis, units of 10^(-16).
# Only its verified inequalities enter the proof. See prime_walsh_top.md.
MINORANT = (
    18233264572, 304885179054, 1709325379972, 4662692572934, 6055510666188,
    1491439181111, -4194500990859, -1448035690782, 3154428473485, -634184421412,
    -2074614437845, 2257325467370, -213301567164, -1750657311042, 1960421169194,
    -638592079979, -923115776359, 1662699227943, -1308499270474, 245510233643,
    859834020350, -1425489439472, 1214981732810, -410644069521, -531374688524,
    1150130461559, -1206274175068, 750705289168, -38892675413, -621707145502,
    999700733732, -1000294912313, 663961788018, -128777690891, -422145589500,
    815993916837, -938977181935, 767145937623, -369151859748, -121002589374,
    551362678870, -801429816187, 815686729491, -611596785725, 263699009415,
    126108390048, -459566087371, 664930527098, -708015669229, 592627292720,
    -353963431336, 48398677313, 258242452328, -502846399015, 636599966708,
    -634392891702, 499939740146, -264889873699, -18450693797, 289285641484,
    -492290144708, 589668057217, -568244571639, 440151713537, -237616147446,
    3935289733, 216558047129, -386994758056, 483345056493, -496288649650,
    430190806794, -300296481302, 129229271001, 56495297183, -229691795220,
    365515547087, -444350896736, 454471557018, -394091271553, 272245049613,
    -107990845992, -72275445814, 239127087534, -365289190921, 430628960652,
    -425843879596, 354004502166, -229611350355, 75420725978, 82186513755,
    -218216198526, 313359706390, -356746168144, 346756052942, -289997618337,
    198956928430, -89057903865, -24127379481, 126968992877, -208927893238,
    262840521362, -284652818806, 273007934189, -229024287549, 156410993918,
    -61827638323, -44810383969, 150478748661, -239993166755, 297918519228,
    -311305957092, 272812647486, -183509650946, 54574230704, 92859626499,
    -230148980820, 325920183613, -352704284686, 294463905424, -153662796457,
    -43665200171, 246349519455, -381235378956, 361777179139, -102156377355,
    -463685602278,
)


LONG_LIST = (
    154034086417, 2107207665419, 9286075345645, 18169327447358, 12108396208117,
    -8495146439988, -9745325490962, 7465484256857, 1679948096532, -7622458130171,
    5324010298773, 1473436300918, -5789079274153, 5120395371183, -1350009786369,
    -2638868765809, 4737748450699, -4106317545631, 1358533876507, 1842543755852,
    -3830475471633, 3859637029667, -2265427640252, -19008568425, 2046191687368,
    -3179548107228, 3166437813010, -2110049630632, 410969629542, 1348611011149,
    -2594247648408, 2961503526020, -2412054595778, 1208060557486, 226950134055,
    -1476830617223, 2252835265092, -2434611085679, 2050301091600, -1233064945835,
    180318306634, 879916242430, -1723980219629, 2174138679305, -2139836791669,
    1642854195542, -812608049693, -150282728664, 1030023558830, -1651135462209,
    1915172672406, -1810115560044, 1395592868485, -775030639806, 67188615659,
    614722268155, -1174600145640, 1538887454619, -1660428606369, 1523285664698,
    -1147604808748, 591083782290, 56565529372, -687501022689, 1195865962624,
    -1499109192700, 1554485775866, -1366052960697, 980537964798, -473960089933,
    -66502823280, 560066426173, -944987192845, 1184254162493, -1264819415671,
    1192733464167, -987190134458, 675869945704, -292552103350, -123567569675,
    528422298843, -875175673858, 1118832201751, -1223066837011, 1167759146965,
    -955002812793, 611436617732, -185597723674, -259649617510, 658148148427,
    -952465365132, 1104099701741, -1099547973140, 951002828725, -691838316938,
    368321902600, -29813423389, -280123074196, 529761722493, -701447973962,
    790202194001, -799859200299, 738471206797, -614706846796, 436456276004,
    -211975711808, -47060684472, 322005802430, -584939774730, 799208328143,
    -923704093973, 920769329651, -766466222647, 460993601514, -36463060909,
    -440766683577, 875428011592, -1157519097816, 1185102834273, -894077507424,
    292015421485, 507684921002, -1255403681460, 1542478211586, -789009162492,
    -1755783119103,
)


def signed_moments(n, order):
    """Even moments of an unscaled sum of n fair signs from its generating function."""
    moments = [1]
    for j in range(1, order+1):
        value = n
        for r in range(1, j):
            value += (n*comb(2*j-1, 2*r)-comb(2*j-1, 2*r-1))*moments[r]
        moments.append(value)
    return moments


def expected(poly, moments):
    return sum(int(v)*moments[j] for j, v in enumerate(poly.coeffs()))


def upper_mass(nodes, threshold, moments):
    """Hermite interpolation, simple at threshold and double everywhere else."""
    assert nodes == sorted(set(nodes)) and threshold in nodes
    x = fmpz_poly([0, 1])
    simple = fmpz_poly([1])
    for root in nodes:
        if root != threshold:
            simple *= x-root
    square = simple**2
    mass = F(expected(square, moments), int(square(threshold)))
    for root in nodes:
        if root <= threshold:
            continue
        other = (square//((x-root)**2))*(x-threshold)
        value = int(other(root))
        slope = int(other.derivative()(root))
        term = other*(value-slope*(x-root))
        mass += F(expected(term, moments), value**2)
    return mass


def krawtchouk_expansion(n, numerators, unit):
    """Convert rounded orthonormal coordinates to an exact integer polynomial in S²."""
    degree = 2*(len(numerators)-1)
    denominator = factorial(degree)
    x = fmpz_poly([0, 1])
    previous, current = fmpz_poly([1]), x
    poly = fmpz_poly([numerators[0]*denominator])
    for j in range(1, degree):
        previous, current = current, x*current-j*(n-j+1)*previous
        if j % 2:
            poly += current*(numerators[(j+1)//2]*(denominator//factorial(j+1)))
    assert all(poly[i] == 0 for i in range(1, degree, 2))
    return fmpz_poly(poly.coeffs()[::2]), unit*denominator


def low_count(witness, cutoff, shift, ceiling, attempts):
    n = SIZE
    scale = 2**2400
    weights = []
    for j, value in enumerate(witness):
        # Round toward zero after dividing by the normalization sqrt(binomial(n,2j)).
        magnitude = isqrt((abs(value)*scale)**2//(10**32*comb(n, 2*j)))
        weights.append(-magnitude if value < 0 else magnitude)
    poly, den = krawtchouk_expansion(n, weights, scale)
    below = max(int(poly((2*i)**2)) for i in range(cutoff))
    above = max(int(poly((2*i)**2)) for i in range(cutoff, END+1))
    assert below*shift.denominator <= den*shift.numerator
    assert above*ceiling.denominator <= den*ceiling.numerator
    assert poly.degree() == 125
    mean = n*(F(weights[0], scale)-shift)/ceiling
    # Degree two cancels. Each remaining term uses its exact between-row covariance.
    terms = sum((comb(n, 2*j)+(n-1)*(-1)**j*comb(n//2, j))*w*w
                for j, w in enumerate(weights) if j >= 2)
    variance = F(n*terms, scale**2)/ceiling**2
    assert mean > attempts-1 and variance > 0
    shortfall = (1+F(1, 2**100))*variance/(variance+(mean-attempts+1)**2)
    print("lattice points, max below, max above, mean, variance, shortfall",
          END+1, float(F(below, den)), float(F(above, den)), float(mean),
          float(variance), float(shortfall))
    return shortfall


def bound(witness, cutoff, shift, ceiling, attempts, grid, limit):
    n = SIZE
    inflation = 1+F(1, 2**100)
    moments = signed_moments(n, 32)
    threshold = (2*cutoff)**2
    # Approximate Radau nodes in units of 1/1000 for S²/n. Spacing is verified exactly.
    nodes = sorted([threshold]+[(j*n+500)//1000 for j in grid])
    assert len(nodes) == 17
    mass = n*upper_mass(nodes, threshold, moments)
    raw = min(F(n*moments[j], threshold**j) for j in range(1, 33))
    assert 0 < mass < raw
    overflow = inflation*F(n*moments[28], (2*END)**56)
    assert overflow < F(".00002")
    shortfall = low_count(witness, cutoff, shift, ceiling, attempts)
    # Correlation exponents including reindexing and every carry interval.
    level = 88_000
    for degree, exponent, sieve in ((64, 180_000, level), (500, 83_000, 0)):
        terms = sum(comb(n, j) for j in range(degree+1))
        loss = 27+(degree+1).bit_length()+terms.bit_length()
        assert loss+2*sieve+48+110 < exponent
    assert (1+2*level)**2 < 2**48
    assert 4*level+48+110 < 166_096_853
    grid_risk = F(".0016")+F(".0038")
    prime = inflation*F("12.59690")*mass/(level*LO)
    total = grid_risk+overflow+shortfall+prime
    assert total < limit
    print("raw moment count, Hermite count, overflow, prime term, total",
          float(raw), float(mass), float(overflow), float(prime), float(total))


if __name__ == "__main__":
    bound(MINORANT, 9318, F(4, 10**9), F("1.000001"), 6,
          (65, 589, 1648, 3261, 5453, 8254, 11698, 15830,
           26379, 32953, 40546, 49330, 59568, 71691, 86525, 106180), F(".094605"))
    bound(LONG_LIST, 8397, F(8, 10**8), F("1.008"), 215,
          (72, 646, 1799, 3542, 5888, 8861, 12489, 21877,
           27753, 34530, 42328, 51324, 61780, 74134, 89218, 109168), F(".493032"))
    for linear in (F(0), F(".001")):
        path = 498_291_255*F(".0066899224")+830_488_157*linear
        years = (217*path+75*86400+7200)/(86400*F("365.25"))
        print("minimum projected single-T4 years for 216 attempts and one replay", float(years))
