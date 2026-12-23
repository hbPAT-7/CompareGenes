"""Alignment scoring and traceback. This kernel also compiles for the browser."""


def traceback(a, b, local, path, prev, row):
    """Return the aligned strings, offsets and whether the chosen path has ties.

    The caller provides zeroed storage. Use just two rows of scores and
    one byte per cell for the direction and tie flag.
    """
    m, n = len(a), len(b)
    width = n + 1
    high = end_i = end_j = 0
    if not local:
        for j in range(1, width):
            prev[j] = -2 * j
            path[j] = 3
    for i in range(1, m + 1):
        base = i * width
        if not local:
            row[0] = -2 * i
            path[base] = 2
        letter = a[i - 1]
        for j in range(1, width):
            diag = prev[j - 1] + (2 if letter == b[j - 1] else -1)
            up = prev[j] - 2
            left = row[j - 1] - 2
            best = max(diag, up, left)
            if local and best <= 0:
                row[j] = 0
                continue
            row[j] = best
            # Prefer a diagonal, then a gap in the sample, then in the reference.
            direction = 1 if best == diag else (2 if best == up else 3)
            if (best == diag and (best == up or best == left)) or (best == up and best == left):
                direction += 4
            path[base + j] = direction
            if local and best > high:
                high, end_i, end_j = best, i, j
        prev, row = row, prev

    i = end_i if local else m
    j = end_j if local else n
    x, y = [], []
    tied = False
    while path[i * width + j]:
        step = path[i * width + j]
        if step & 4:
            tied = True
        direction = step & 3
        if direction != 3:
            i -= 1
        if direction != 2:
            j -= 1
        x.append("-" if direction == 3 else a[i])
        y.append("-" if direction == 2 else b[j])
    x.reverse()
    y.reverse()
    return ["".join(x), "".join(y), i, j, tied]
