"""Check block scheduling against finite attempt histories and protected scalar replay."""

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

import gfn_stream as stream
from gfn_grid_t4 import CASES, divisor, top_bits
from gfn_rectangular_buffers import prefix
from gfn_wave_dispatch import ATTEMPTS, INTERVALS, SPAN, Start, block


def scripts():
    # A digit is the number of rejected attempts on that interval.
    # Two rejections quarantine the job with no later work.
    yield (2,)
    yield from product(range(2), range(3))


def trace(jobs, winner, limits, counts):
    """Run two-span jobs to the next rejection, using only already dispatched outcomes."""
    size = len(jobs)
    order = block(0, size, intervals=2, attempts=2)
    tickets = [0, 0, 0]
    held = set()
    front = 0
    staged = set()
    previous = None
    starts = cold = 0
    for_current = [Start(rank) for rank in range(size)]
    pair = next(order, None)
    while pair is not None:
        current, standby = pair
        rank = current.rank
        assert 0 <= rank < size and for_current[rank] == current and rank not in held
        if previous is None:
            cold += 1
            assert current not in staged
            staged.add(current)
        else:
            assert previous == current
        if standby is not None:
            assert standby.rank != rank and standby == for_current[standby.rank]
            assert standby not in staged and standby.rank not in held
            staged.add(standby)
        starts += 1
        assert cold <= 3
        assert len(staged) == starts+int(standby is not None) <= size+tickets[0]
        counts["prefixes"] += 1
        previous = standby
        rejected = None
        for span in range(current.span, len(jobs[rank])):
            attempt = current.attempt if span == current.span else 1
            if jobs[rank][span] < attempt:
                continue
            if attempt == 2:
                counts["quarantine"] += 1
                break
            # Second span is terminal. The second job class also starts slow.
            keys = (True, span == 1 or rank % 2 == 1, span == 1)
            if any(used+inc > cap for used, inc, cap in zip(tickets, keys, limits, strict=True)):
                counts["denied"] += 1
                counts["canceled"] += int(standby is not None)
                order.close()
                return
            for index, inc in enumerate(keys):
                tickets[index] += inc
            rejected = span
            for_current[rank] = Start(rank, span, 2)
            break
        if rejected is None:
            held.add(rank)
            while front in held:
                held.remove(front)
                if front == winner:
                    counts["ordered stop"] += 1
                    counts["canceled"] += int(standby is not None)
                    order.close()
                    return
                front += 1
            assert len(held) <= 2
            counts["held"] += bool(held)
        try:
            pair = order.send(rejected)
        except StopIteration:
            pair = None
    assert front == size and winner == size and not held
    assert starts == size+tickets[0]
    counts["complete"] += 1
    counts["tight"] += cold == 3


def adversarial():
    counts = Counter()
    for size in range(1, 5):
        for jobs in product(scripts(), repeat=size):
            for winner in range(size+1):
                for caps in ((9, 9, 9), (0, 9, 9), (1, 9, 9), (9, 0, 9),
                             (9, 9, 0), (4, 2, 1)):
                    trace(jobs, winner, caps, counts)
                    counts["cases"] += 1
    assert all(counts[name] for name in ("held", "denied", "tight", "canceled", "quarantine"))
    print("Small schedules", dict(counts))

    # Attain the cold-start and queued-completion ceilings separately.
    extra = (ATTEMPTS-1)*INTERVALS
    for others in (0, extra):
        dispatcher = block(0, others+1)
        current, waiting = next(dispatcher)
        for span in range(INTERVALS):
            for attempt in range(2, ATTEMPTS+1):
                assert current.rank == 0
                prepared = waiting
                current, waiting = dispatcher.send(span)
                if others:
                    assert current == prepared and current.rank > 0
                    current, waiting = dispatcher.send(None)
                assert current == Start(0, span, attempt)
        assert waiting is None
        try:
            dispatcher.send(None)
        except StopIteration:
            continue
        raise AssertionError("excess job after singleton")
    # The first job in the next block must never consume this block's final ticket.
    good = block(0, 1)
    assert next(good) == (Start(0), None)
    assert good.send(0) == (Start(0, 0, 2), None)
    good.close()
    bad = block(0, 2)
    assert next(bad) == (Start(0), Start(1))
    # If the later job now rejects, its reservation would deny rank zero
    # a second retry under a two-ticket cap.
    assert bad.send(0) == (Start(1), Start(0, 0, 2))
    assert bad.send(0) == (Start(0, 0, 2), Start(1, 0, 2))
    bad.close()
    print("Tight singleton and held limits", extra+1, extra, "cross-block failure reproduced")


def staged_replay(folder, step, inputs, stop):
    """Issue one concurrent restore of the other job. Only the main lane publishes."""
    paths = [folder/point for point in inputs]
    for path in paths:
        path.mkdir()
    size = SPAN//2
    data = [value[:SPAN].to_bytes(SPAN//8, "big") for value in inputs.values()]
    ids = list(inputs)
    parents = [None, None]
    anchors = [stream.commit(path, name, 0, (3, 3), None)
               for path, name in zip(paths, ids, strict=True)]

    def prepare(start):
        i = start.rank
        value = stream.restore(paths[i], ids[i], start.span*size, parents[i], anchors[i])
        return start, value

    # A saved digest alone is insufficient to select the other job's checkpoint.
    stream.reject(lambda: stream.restore(paths[0], ids[1], 0, None, anchors[0]))
    stream.reject(lambda: stream.restore(paths[0], ids[0], 0, anchors[1], anchors[0]))
    stream.reject(lambda: stream.restore(paths[0], ids[0], 0, None, anchors[1]))
    dispatch = block(0, 2, intervals=2)
    pair = next(dispatch)
    ready = None
    completed = {}
    attempts = []
    # Make rank zero retry twice, once from each of its two boundaries.
    faults = {(0, 0, 1), (0, 1, 1), (1, 1, 1)}
    with ThreadPoolExecutor(max_workers=1) as worker:
        while pair:
            current, standby = pair
            binding, state = ready.result() if ready else prepare(current)
            assert current == binding
            ready = worker.submit(prepare, standby) if standby else None
            i = current.rank
            odd = inputs[ids[i]]
            rejected = None
            for index in range(current.span, 2):
                attempt = current.attempt if index == current.span else 1
                span = stream.Interval(index*size, size, 1584, 2)
                inject = (i, index, attempt) in faults
                records = stream.records(step, data[i], 0, state, span, (2,) if inject else ())
                terminal, masks = stream.checked(records, state, span, odd)
                reference = stream.independent(state, odd, span.start, size)
                attempts.append((i, index, attempt))
                if inject:
                    assert all(mask & 3 == 3 for mask in masks) and terminal != reference
                    rejected = index
                    break
                assert not any(masks) and terminal == reference
                state = terminal
                parents[i] = anchors[i]
                anchors[i] = stream.commit(paths[i], ids[i], span.start+size, state, parents[i])
            if stop:
                assert ready.result()[0] == Start(1)
                dispatch.close()
                assert attempts == [(0, 0, 1)] and not completed
                assert prepare(current)[1] == (3, 3)
                return
            if rejected is None:
                assert state == stream.independent((3, 3), odd, 0, SPAN)
                completed[i] = state
            try:
                pair = dispatch.send(rejected)
            except StopIteration:
                pair = None
    assert list(completed) == [1, 0] and len(attempts) == 7 and faults.issubset(attempts)
    print("Protected replay", attempts, "in rank order", sorted(completed.items()))


def disk():
    inputs = {}
    for point, (_, core, _) in CASES.items():
        value = prefix(core, divisor(point), 23)
        assert value.bit_length() == SPAN+1 and value >> (SPAN+1-3197) == top_bits(point)
        inputs[point] = value
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        step = stream.build(folder)
        for stop in (True, False):
            root = folder/str(stop)
            root.mkdir()
            staged_replay(root, step, inputs, stop)
    print("Canceled prepared job and six bad bindings rejected")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable replay checks")
    adversarial()
    disk()
