"""Exact Hamming distance of two-input absolute binary sign measurements."""

from collections import deque
from dataclasses import dataclass

# A channel identifies each summand by an integer index or marks it absent.
Row = tuple[int | None, int | None]
# Sparse signed flow on canonically oriented (u, v), u < v; negative goes v->u.
Flow = tuple[tuple[int, int, int], ...]


@dataclass(frozen=True)
class Distance:
    value: int
    flipped: tuple[int, ...]  # witness against the all-positive assignment


@dataclass(frozen=True)
class Certificate:
    distance: Distance
    flows: tuple[tuple[int, Flow], ...]  # independently routed from pin to each target


def _size(n, pin):
    if type(n) is not int or n < 2 or type(pin) is not int or not 0 <= pin < n:
        raise ValueError("need at least two vertices and a pin in range")


def _row(n, r):
    u, v = r
    if any(i is not None and (type(i) is not int or not 0 <= i < n) for i in (u, v)):
        raise ValueError("row indices must be in range or None")
    return u, v


def readings(signs, rows):
    """Read an iterable of channels; every sign must be -1 or +1."""
    signs = tuple(signs)
    if any(type(s) is not int or s not in (-1, 1) for s in signs):
        raise ValueError("signs must be -1 or +1")
    return tuple(abs((signs[u] if u is not None else 0)
                     + (signs[v] if v is not None else 0))
                 for u, v in (_row(len(signs), r) for r in rows))


def _capacities(n, rows, pin):
    _size(n, pin)
    c = [[0] * n for _ in range(n)]
    for r in rows:
        u, v = _row(n, r)
        if u is not None and v is not None and u != v:
            c[u][v] += 1
            c[v][u] += 1
    return c


def _global_cut(c, pin):
    """Dense Stoer-Wagner, stable deterministic tie choices."""
    n = len(c)
    live = list(range(n))
    bucket = [{u} for u in live]
    weights = [row[:] for row in c]
    best = None
    while len(live) > 1:
        scores = [0] * n
        added = set()
        prev = None
        for _ in range(len(live)):
            v = max((u for u in live if u not in added),
                    key=lambda u: (scores[u], -u))
            if prev is not None and len(added) + 1 == len(live):
                cut = bucket[v] if pin not in bucket[v] else set(range(n)) - bucket[v]
                d = Distance(scores[v], tuple(sorted(cut)))
                if best is None or (d.value, d.flipped) < (best.value, best.flipped):
                    best = d
                for u in live:
                    if u != v and u != prev:
                        weights[prev][u] += weights[v][u]
                        weights[u][prev] = weights[prev][u]
                bucket[prev].update(bucket[v])
                live.remove(v)
                break
            added.add(v)
            for u in live:
                if u not in added:
                    scores[u] += weights[v][u]
            prev = v
    return best


def minimum_distance(n, rows, pin=0):
    """Return exact minimum distance and one nonempty flipped-side witness."""
    return _global_cut(_capacities(n, rows, pin), pin)


def _flow(c, s, t, need):
    n = len(c)
    left = [row[:] for row in c]
    total = 0
    while total < need:
        prev = [-1] * n
        prev[s] = s
        queue = deque([s])
        while queue and prev[t] < 0:
            u = queue.popleft()
            for v in range(n):
                if prev[v] < 0 and left[u][v] > 0:
                    prev[v] = u
                    queue.append(v)
        if prev[t] < 0:
            raise ArithmeticError("cannot route the claimed cut lower bound")
        delta = need - total
        v = t
        while v != s:
            u = prev[v]
            delta = min(delta, left[u][v])
            v = u
        v = t
        while v != s:
            u = prev[v]
            left[u][v] -= delta
            left[v][u] += delta
            v = u
        total += delta
    return tuple((u, v, c[u][v] - left[u][v])
                 for u in range(n) for v in range(u+1, n)
                 if c[u][v] != left[u][v])


def certify(n, rows, pin=0):
    """Return a cut upper witness and one lower-bound flow to each other vertex."""
    c = _capacities(n, rows, pin)
    d = _global_cut(c, pin)
    return Certificate(d, tuple((v, _flow(c, pin, v, d.value))
                                for v in range(n) if v != pin))


def verify(n, rows, certificate, pin=0):
    """Independently verify cut weight and every lower flow; no optimizer used."""
    c = _capacities(n, rows, pin)
    if not isinstance(certificate, Certificate) or not isinstance(certificate.distance, Distance):
        return False
    d = certificate.distance
    if type(d.value) is not int or d.value < 0 or not isinstance(d.flipped, tuple):
        return False
    if not d.flipped or any(type(v) is not int or not 0 <= v < n or v == pin
                            for v in d.flipped):
        return False
    flipped = set(d.flipped)
    if len(flipped) != len(d.flipped):
        return False
    if sum(c[u][v] for u in flipped for v in range(n) if v not in flipped) != d.value:
        return False
    targets = set()
    if not isinstance(certificate.flows, tuple):
        return False
    for entry in certificate.flows:
        if not isinstance(entry, tuple) or len(entry) != 2:
            return False
        v, flow = entry
        if type(v) is not int or not 0 <= v < n or v == pin or v in targets:
            return False
        if not isinstance(flow, tuple):
            return False
        targets.add(v)
        net = [0] * n
        seen = set()
        for edge in flow:
            if not isinstance(edge, tuple) or len(edge) != 3:
                return False
            a, b, f = edge
            if (any(type(z) is not int for z in edge) or not 0 <= a < b < n
                    or not 0 < abs(f) <= c[a][b] or (a, b) in seen):
                return False
            seen.add((a, b))
            net[a] += f
            net[b] -= f
        if any(x != (d.value if u == pin else -d.value if u == v else 0)
               for u, x in enumerate(net)):
            return False
    return len(targets) == n - 1
