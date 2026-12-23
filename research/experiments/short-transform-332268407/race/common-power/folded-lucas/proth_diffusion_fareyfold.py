"""Collapse all terminal branches in the z-dominant part of the positive triple tree."""

from time import process_time

from flint import ctx

from proth_diffusion_bridge import L
from proth_diffusion_farey import children, tree_counts


def threshold(total):
    inverse = pow(total, -1, 32)
    return min(inverse, 32-inverse)


def folded(node, depth):
    """L^depth(f4+L f3+L^3 f1) with P >= 2^(depth+2) (x+y)."""
    x, y, z = node
    total = x+y
    assert depth >= 1 and x*y+total*z >= total*total << (2*depth+4)
    modulus = 2*total
    position = y*pow(2, depth-1, modulus) % modulus
    distance = min(position, modulus-position)
    return int(total % 32 == 1) ^ int(16*distance > threshold(total)*total)


def descendants(level):
    return [child for node in level for child in children(*node)]


def literal(node, depth):
    level = [node]
    for _ in range(depth):
        level = descendants(level)
    fourth = tree_counts(level)[2]
    level = descendants(level)
    third = tree_counts(level)[1]
    level = descendants(descendants(level))
    first = tree_counts(level)[0]
    return (fourth+third+first) % 2


def representatives():
    """One triple per (D mod 32, y mod 32, floor(16y/D)) with determinant 0 mod 64."""
    for residue in range(1, 32, 4):
        total = 4096+residue
        for y_low in range(0, 32, 2):
            for cell in range(16):
                y = 256*cell+128+y_low
                x = total-y
                z = (1 << 35) + (-x*y*pow(total, -1, 64)) % 64
                assert 16*y//total == cell
                yield (x, y, z), cell


def check_table():
    tests = post = 0
    masks = {}
    for node, cell in representatives():
        x, y, z = node
        residue = (x+y) % 32
        value = literal(node, 1)
        assert value == folded(node, 1)
        masks[residue] = masks.get(residue, 0) | (value << cell)
        tests += 1
        if cell == 0:
            after_z = z-x, 2*x, 2*x+4*y
            for depth in range(5):
                expected = depth == 0 and residue % 8 == 5 and y % 4 == 2
                assert literal(after_z, depth) == expected
                post += 1
    print("One-step and post-z tests", tests, post)
    print("One-step masks (least bit first bin)", " ".join(f"{m:04x}" for m in masks.values()))


def legal_node(n, depth, bits, numerator, denominator):
    """Locate p by monotone integer comparisons for a test point Y=numerator/denominator."""
    r = n-depth-2
    scale = 1 << r
    count = depth+4
    lower = 1 << (r-bits-1)
    upper = 1 << (r-bits)
    while lower < upper:
        middle = (lower+upper)//2
        p = (middle << bits)+1
        total = scale*scale//4+p*p
        y = 2*(p-scale//2)**2
        if ((4*y-total) << count)*denominator < 4*total*numerator:
            lower = middle+1
        else:
            upper = middle
    p = (lower << bits)+1
    u = scale-p
    assert 0 < u < scale//2 and u % 2
    node = ((scale//2-u)**2, scale*u, scale*(scale-u))
    _, node = children(*node)
    for _ in range(count):
        node = next(children(*node))
    x, y, z = node
    total = x+y
    assert x*y+total*z == 1 << (2*(2*n-depth))
    assert y < x < z
    assert tuple(a % (1 << bits) for a in node) == (1, 0, 0)
    assert abs(y*denominator-numerator*total) << (depth+11) < total*denominator
    return node


def legal_controls(depth):
    n = 4*depth+20
    denominator = 1 << (depth+4)
    visits = 0
    for chamber in range(1 << (depth-2)):
        for offset in (1, 31):
            node = legal_node(n, depth, depth, 32*chamber+offset, denominator)
            expected = (chamber % 2 == 0) == (offset == 1)
            assert literal(node, depth) == folded(node, depth) == expected
            visits += 1
    word = "".join(str(i % 2) for i in range(depth-1))
    word += word[-1]*4
    node = legal_node(n, depth, depth, 2*int(word, 2)+1, denominator)
    response = [literal(node, j) for j in range(1, depth+1)]
    assert response == [0]*(depth-1)+[1]
    print("Depth, legal chamber tests and first hit", depth, visits, response)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    check_table()
    for d in (5, 6, 7):
        legal_controls(d)
    n = ((L+1)//2-1)//2
    d = (n-20)//4
    assert n == 4*d+20 and d == 10_381_020
    print("Target d, log2(chamber crossings), log2(signatures)", d, d-2, (d+3)//5)
    print("CPU seconds", round(process_time()-start, 4))
