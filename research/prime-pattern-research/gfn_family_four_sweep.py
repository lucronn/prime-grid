"""Charge both neighboring carry handoffs when fields run through the middle early."""

from collections import Counter
from functools import cache
from itertools import combinations

from gfn_family_four_handoff import COLUMNS, EDGE, FIELDS, IMAGE, MIB, ROWS, TILES, epochs, half_field


HALVES = 2*FIELDS
HALF_BYTES = ROWS*EDGE
FIELD_BYTES = COLUMNS*HALF_BYTES


def gaps(table):
    """Conservative footprint between each adjacent pair of uses of a half-column."""
    inverse, carry, forward = {}, {}, {}
    footprints = []
    auxiliary = []
    for i,row in enumerate(table):
        half_images = set()
        for word in row:
            if word & 3:
                job = half_field(word)
                phase = inverse if word & 3 == 2 else forward
                assert job not in phase
                phase[job] = i
                half_images.add(job)

        tile, = {word >> 24 for word in row[8:]}
        extra = 0
        if tile != 255:
            for job in range(tile*HALVES,(tile+1)*HALVES):
                assert job not in half_images and job not in carry
                carry[job] = i
                half_images.add(job)
            # One 32-word row consumes two draw sectors, at most two
            # diagonal parity sectors, and one new parity sector.
            extra = 5*32*ROWS
            if tile == 0:
                # Two predecessor lanes per row. Charge an entire half
                # for the one sector read, plus one draw and two parity sectors.
                half_images.update(range((TILES-1)*HALVES+1,TILES*HALVES,2))
                extra += 3*32*ROWS
        footprints.append(half_images)
        auxiliary.append(extra)

    assert inverse.keys() == carry.keys() == forward.keys() == set(range(TILES*HALVES))
    for before,after in ((inverse,carry),(carry,forward)):
        hist = Counter()
        for job,start in before.items():
            end = after[job]
            assert start < end
            # The inclusive union contains the sector itself, so <= suffices.
            count = len(set().union(*footprints[start:end+1]))
            hist[count*HALF_BYTES,sum(auxiliary[start:end+1])] += 1
        yield hist


def frontier(table):
    """Two global cuts plus one local cut per field and direction."""
    sides = list(gaps(table))
    assert IMAGE == FIELDS*FIELD_BYTES == 88*MIB
    for capacity in (3*MIB,7*MIB//2,4*MIB):
        for auxiliary in (False,True):
            floors = [sum(n for (work,aux),n in side.items()
                          if work+aux*auxiliary <= capacity) for side in sides]
            floor = sum(floors)*HALF_BYTES
            # On each side, records crossing the global cut can contribute
            # at most capacity bytes of hits. Late fields additionally lose
            # at least field_size-capacity from the nearer carry handoff.
            full = 2*(FIELDS+1)*capacity
            allowed = 2*IMAGE+2*capacity-floor
            first_loss = allowed//(FIELD_BYTES-capacity)+1
            assert full < floor
            print("MiB, extra traffic, half-columns, retained MiB, sweep cap MiB,"
                  " excess allowance MiB, first losing field-sides",
                  capacity/MIB,auxiliary,*floors,floor/MIB,full/MIB,allowed/MIB,first_loss)


def toy(fields,columns,rows,slots):
    """Optimize retention over every legal order of one side of a small graph.

    A carry cell emits every field, a column block consumes every row and a
    middle block consumes every column. All data edges have unit size. Choose
    lifetime hits at birth, since loading a discarded word later costs a miss.
    """
    area = fields*columns*rows
    carry_count = columns*rows
    middle_start = carry_count+fields*columns
    nodes = middle_start+fields*rows
    parents = [0]*nodes
    inputs = [0]*nodes
    outputs = [[] for _ in range(nodes)]

    def link(source,dest,edge):
        parents[dest] |= 1 << source
        inputs[dest] |= 1 << edge
        outputs[source].append(1 << edge)

    for f in range(fields):
        for c in range(columns):
            for r in range(rows):
                word = (f*columns+c)*rows+r
                col = carry_count+f*columns+c
                link(c*rows+r,col,word)
                link(col,middle_start+f*rows+r,word+area)
    carry_mask = (1 << carry_count)-1
    field_mask = [((1 << columns)-1) << (carry_count+f*columns) for f in range(fields)]
    choices = [[sum(chosen) for k in range(min(len(out),slots)+1)
                for chosen in combinations(out,k)] for out in outputs]

    @cache
    def visit(done,live):
        if done == (1 << nodes)-1:
            assert not live
            return 0
        best = -1
        for index,required in enumerate(parents):
            bit = 1 << index
            if done & bit or required & ~done:
                continue
            remaining = live & ~inputs[index]
            reward = (live & inputs[index]).bit_count()
            # Test the stronger inequality H + sum(max(late - S,0)) <= A + S.
            # The number late is known immediately after the final carry.
            if index < carry_count and done & carry_mask == carry_mask ^ bit:
                for mask in field_mask:
                    late = (mask & ~done).bit_count()*rows
                    reward += max(0,late-slots)
            for keep in choices[index]:
                if (remaining | keep).bit_count() <= slots:
                    best = max(best,reward+visit(done|bit,remaining|keep))
        assert best >= 0
        return best

    maximum = visit(0,0)
    states = visit.cache_info().currsize
    visit.cache_clear()
    assert maximum <= area+slots
    return maximum,states


def check():
    totals = 0
    for f,c,r in ((2,2,1),(1,2,2),(2,1,2),(2,2,2),(2,3,1)):
        area = f*c*r
        results = [toy(f,c,r,s) for s in range(area+1)]
        totals += sum(count for _,count in results)
        maxima = [best for best,_ in results]
        assert maxima[0] == area and maxima[-1] == 2*area
        print("Graph, optimal hits plus excess by capacity",(f,c,r),maxima)
    print("Distinct scheduling and storage states",totals)
    frontier(epochs())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable graph checks")
    check()
