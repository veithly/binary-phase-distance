# binary-phase-distance

Find the exact minimum number of channel readings that differ between
two pinned sign assignments. Each channel reports
the absolute value of the sum of up to two signs in `{-1, +1}`. One sign
index is pinned, so the global flip is not a duplicate physical answer.

    >>> from binary_phase_distance import certify, readings, verify
    >>> rows = [(0, 1), (0, 1), (1, 2), (0, 2), (None, 2)]
    >>> readings((1, 1, -1), rows)
    (2, 2, 0, 0, 1)
    >>> cert = certify(3, rows)
    >>> cert.distance
    Distance(value=2, flipped=(2,))
    >>> verify(3, rows, cert)
    True

Here the all-positive signs and signs with index 2 flipped yield readings
that differ in exactly two places. For minimum distance `d > 0`,
at most `(d-1)//2` arbitrary changed channels admit a unique original
measurement string. This library certifies distance; it does not perform
decoding after noise. If `d=0`, different anchored assignments already collide.

## Why it is exact

A two-sign row reports either 0 (opposite) or 2 (equal); it changes
between assignments exactly when one of its endpoints flips. Single-input,
empty and repeated-index rows never change. Each informative row is an
undirected edge, including one edge for **each occurrence** of parallel rows.
A nontrivial change is a nonempty cut away from the pin. The library finds
a minimum cut by dense Stoer–Wagner aggregation. The returned flipped side
makes its capacity directly checkable against the original channels.

`certify` additionally routes `d` units of flow from the pin separately
to each other vertex. These flows are independent, not simultaneous.
Any nonempty flipped side contains a target, and its crossing capacity
bounds that target's flow from above. `verify` checks edge capacities,
flow conservation and the witness cut without rerunning a graph optimizer.

Use integer vertex indices from 0 to n-1 and `None` for an absent summand.
Rows can be any iterable; duplicates are real measurements. By default
the pin is 0. Signs in `readings` are ordinary integers -1 and +1.
`minimum_distance` runs in O(rows + n³) time and O(n²) memory, assuming
constant-cost integer arithmetic. Flow certification is optional and
more costly, using at most n-1 separate dense Edmonds–Karp runs; the
verifier is O(rows + n³) in the worst case.

Python 3.10+, standard library only. Run `python -m unittest` and
`python -m doctest README.md`. MIT license.
