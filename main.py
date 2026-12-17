"""Fastest maze shortest-path solver.

Reads the single ``<id>.in`` file in /input (one or more mazes separated by
a blank line) and writes one answer per maze to /output/<id>.out: the fewest
4-directional moves from S to E, or -1 when E is unreachable.

Algorithm, in order:

1. Shortcuts: adjacent S/E answer 1; a wall-free maze answers its Manhattan
   distance; and for larger low-wall mazes a bit-parallel dynamic program
   checks whether a monotone path (every step reducing the Manhattan
   distance) exists -- if so the Manhattan lower bound is the answer.  Each
   row of the S-to-E rectangle becomes a big-integer bitmask and horizontal
   reachability is propagated with Kogge-Stone doubling shifts, all in C.
2. Otherwise, bidirectional breadth-first search, expanded one level at a
   time from whichever frontier is currently smaller.  Each maze is embedded
   in a padded byte grid -- a row of '#' above and below, and the line-feed
   bytes themselves act as the left/right walls -- so the four neighbours of
   a cell are always ``i-1``, ``i+1``, ``i-stride`` and ``i+stride`` with no
   bounds checks and no row wrap-around.  A signed distance list records
   both searches: the S side stores depth+1, the E side stores -(depth+1),
   and 0 means unvisited.  Stepping onto a cell owned by the other side
   yields a candidate path length; the search stops once the two searched
   radii prove no shorter path can still be undiscovered, when the best
   candidate equals the Manhattan lower bound, or when a frontier runs dry.
   A one-cell frontier is a forced corridor, so it is walked directly
   cell-by-cell instead of paying per-level frontier overhead -- this is
   what makes perfect mazes and long serpentine corridors fast.
"""

import os

# Translation table mapping wall/newline bytes to '0' and open bytes to '1',
# so a maze row becomes a binary string that int(row, 2) turns into a bitmask.
_OPEN_BITS = bytes(48 if i in (35, 10) else 49 for i in range(256))


def _monotone_path(maze, stride, s0, e0):
    """True iff a Manhattan-length (monotone) S->E path exists.

    Bit-parallel DP over the rows between S and E, restricted to the columns
    between them: ``reach`` is the bitmask of cells in the current row that
    a monotone path can reach.  Seeding a row from the row before it and
    closing it horizontally with doubling shifts (Kogge-Stone style, masked
    by the open cells so propagation cannot jump a wall) gives the next
    row's reachable set.  Column c of the segment is bit ``seg_w - 1 - c``.
    """
    sr, sc = divmod(s0, stride)
    er, ec = divmod(e0, stride)
    dr = (er > sr) - (er < sr)
    dc = (ec > sc) - (ec < sc)
    c_lo = sc if sc < ec else ec
    seg_w = abs(ec - sc) + 1
    sc -= c_lo
    ec -= c_lo
    r_lo = sr if sr < er else er
    r_hi = er if sr < er else sr
    data = maze[r_lo * stride:(r_hi + 1) * stride].translate(_OPEN_BITS)
    reach = 0
    r = sr
    while True:
        base = (r - r_lo) * stride + c_lo
        open_mask = int(data[base:base + seg_w], 2)
        x = open_mask & (1 << (seg_w - 1 - sc) if r == sr else reach)
        if dc:
            # Moving right (dc=+1) shifts toward lower bits, and vice versa.
            o = open_mask
            s = -dc
            while -seg_w < s < seg_w:
                if s > 0:
                    x |= o & (x << s)
                    o &= o << s
                else:
                    x |= o & (x >> -s)
                    o &= o >> -s
                s *= 2
        if not x:
            return False
        reach = x
        if r == er:
            break
        r += dr
    return (reach >> (seg_w - 1 - ec)) & 1 == 1


def solve_maze(maze):
    """Return the shortest S->E move count for one maze (bytes), or -1."""
    nl = maze.find(b"\n")
    width = len(maze) if nl < 0 else nl
    stride = width + 1
    s0 = maze.find(b"S")
    e0 = maze.find(b"E")
    manhattan = abs(s0 // stride - e0 // stride) + abs(s0 % stride - e0 % stride)
    if manhattan == 1:
        return 1
    if 35 not in maze:  # no '#': open grid, Manhattan path always exists
        return manhattan
    if len(maze) >= 1024:
        # A monotone path is plausible only at low wall density; estimate it
        # from an odd-strided sample (odd, to avoid lattice aliasing).  The
        # estimate only gates an exact check, so it can cost time, never
        # correctness.
        sample = maze[::(len(maze) // 512) | 1]
        if sample.count(35) * 5 <= len(sample) * 2:  # density <= ~40%
            if _monotone_path(maze, stride, s0, e0):
                return manhattan

    pad = b"#" * stride
    grid = pad + maze + b"\n" + pad
    start = s0 + stride
    goal = e0 + stride

    dist = [0] * len(grid)
    dist[start] = 1
    dist[goal] = -1
    front_s = [start]
    front_e = [goal]
    depth_s = 0
    depth_e = 0
    limit = len(grid) + 1
    best = limit  # sentinel: the two searches have not met yet

    # Neighbour handling is unrolled and dist-first: visited cells (the
    # common case in open areas) never touch the grid bytes, and vertical
    # neighbours can only be '#' walls, never a newline.  A candidate from
    # the S side stepping onto an E cell with dist d<0 is depth_s - d; from
    # the E side onto an S cell with dist d>0 it is depth_e + d.
    while front_s and front_e:
        if depth_s + depth_e + 1 >= best or best == manhattan:
            break
        if len(front_s) <= len(front_e):
            if len(front_s) == 1:
                # Forced corridor: walk it directly until it branches, ends,
                # or the meeting bound proves the best candidate optimal.
                cell = front_s[0]
                front_s = []
                while True:
                    if best < limit and (best == manhattan
                                         or depth_s + depth_e + 1 >= best):
                        front_s = [cell]
                        break
                    u = -1
                    cnt = 0
                    n = cell - 1
                    d = dist[n]
                    if d == 0:
                        g = grid[n]
                        if g != 35 and g != 10:
                            u = n
                            cnt += 1
                    elif d < 0:
                        cand = depth_s - d
                        if cand < best:
                            best = cand
                    n = cell + 1
                    d = dist[n]
                    if d == 0:
                        g = grid[n]
                        if g != 35 and g != 10:
                            u = n
                            cnt += 1
                    elif d < 0:
                        cand = depth_s - d
                        if cand < best:
                            best = cand
                    n = cell - stride
                    d = dist[n]
                    if d == 0:
                        if grid[n] != 35:
                            u = n
                            cnt += 1
                    elif d < 0:
                        cand = depth_s - d
                        if cand < best:
                            best = cand
                    n = cell + stride
                    d = dist[n]
                    if d == 0:
                        if grid[n] != 35:
                            u = n
                            cnt += 1
                    elif d < 0:
                        cand = depth_s - d
                        if cand < best:
                            best = cand
                    if cnt == 1:
                        depth_s += 1
                        dist[u] = depth_s + 1
                        cell = u
                    elif cnt == 0:
                        break
                    else:
                        depth_s += 1
                        mark = depth_s + 1
                        nxt = []
                        for n in (cell - 1, cell + 1,
                                  cell - stride, cell + stride):
                            if dist[n] == 0:
                                g = grid[n]
                                if g != 35 and g != 10:
                                    dist[n] = mark
                                    nxt.append(n)
                        front_s = nxt
                        break
                continue
            mark = depth_s + 2
            nxt = []
            append = nxt.append
            for cell in front_s:
                n = cell - 1
                d = dist[n]
                if d == 0:
                    g = grid[n]
                    if g != 35 and g != 10:
                        dist[n] = mark
                        append(n)
                elif d < 0:
                    cand = depth_s - d
                    if cand < best:
                        best = cand
                n = cell + 1
                d = dist[n]
                if d == 0:
                    g = grid[n]
                    if g != 35 and g != 10:
                        dist[n] = mark
                        append(n)
                elif d < 0:
                    cand = depth_s - d
                    if cand < best:
                        best = cand
                n = cell - stride
                d = dist[n]
                if d == 0:
                    if grid[n] != 35:
                        dist[n] = mark
                        append(n)
                elif d < 0:
                    cand = depth_s - d
                    if cand < best:
                        best = cand
                n = cell + stride
                d = dist[n]
                if d == 0:
                    if grid[n] != 35:
                        dist[n] = mark
                        append(n)
                elif d < 0:
                    cand = depth_s - d
                    if cand < best:
                        best = cand
            front_s = nxt
            depth_s += 1
        else:
            if len(front_e) == 1:
                cell = front_e[0]
                front_e = []
                while True:
                    if best < limit and (best == manhattan
                                         or depth_s + depth_e + 1 >= best):
                        front_e = [cell]
                        break
                    u = -1
                    cnt = 0
                    n = cell - 1
                    d = dist[n]
                    if d == 0:
                        g = grid[n]
                        if g != 35 and g != 10:
                            u = n
                            cnt += 1
                    elif d > 0:
                        cand = depth_e + d
                        if cand < best:
                            best = cand
                    n = cell + 1
                    d = dist[n]
                    if d == 0:
                        g = grid[n]
                        if g != 35 and g != 10:
                            u = n
                            cnt += 1
                    elif d > 0:
                        cand = depth_e + d
                        if cand < best:
                            best = cand
                    n = cell - stride
                    d = dist[n]
                    if d == 0:
                        if grid[n] != 35:
                            u = n
                            cnt += 1
                    elif d > 0:
                        cand = depth_e + d
                        if cand < best:
                            best = cand
                    n = cell + stride
                    d = dist[n]
                    if d == 0:
                        if grid[n] != 35:
                            u = n
                            cnt += 1
                    elif d > 0:
                        cand = depth_e + d
                        if cand < best:
                            best = cand
                    if cnt == 1:
                        depth_e += 1
                        dist[u] = -depth_e - 1
                        cell = u
                    elif cnt == 0:
                        break
                    else:
                        depth_e += 1
                        mark = -depth_e - 1
                        nxt = []
                        for n in (cell - 1, cell + 1,
                                  cell - stride, cell + stride):
                            if dist[n] == 0:
                                g = grid[n]
                                if g != 35 and g != 10:
                                    dist[n] = mark
                                    nxt.append(n)
                        front_e = nxt
                        break
                continue
            mark = -depth_e - 2
            nxt = []
            append = nxt.append
            for cell in front_e:
                n = cell - 1
                d = dist[n]
                if d == 0:
                    g = grid[n]
                    if g != 35 and g != 10:
                        dist[n] = mark
                        append(n)
                elif d > 0:
                    cand = depth_e + d
                    if cand < best:
                        best = cand
                n = cell + 1
                d = dist[n]
                if d == 0:
                    g = grid[n]
                    if g != 35 and g != 10:
                        dist[n] = mark
                        append(n)
                elif d > 0:
                    cand = depth_e + d
                    if cand < best:
                        best = cand
                n = cell - stride
                d = dist[n]
                if d == 0:
                    if grid[n] != 35:
                        dist[n] = mark
                        append(n)
                elif d > 0:
                    cand = depth_e + d
                    if cand < best:
                        best = cand
                n = cell + stride
                d = dist[n]
                if d == 0:
                    if grid[n] != 35:
                        dist[n] = mark
                        append(n)
                elif d > 0:
                    cand = depth_e + d
                    if cand < best:
                        best = cand
            front_e = nxt
            depth_e += 1

    return best if best < limit else -1


def solve(data):
    """Solve every maze in the input bytes; return the output bytes."""
    if data.endswith(b"\n"):
        data = data[:-1]
    answers = [str(solve_maze(maze)) for maze in data.split(b"\n\n")]
    return ("\n".join(answers) + "\n").encode()


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        data = fh.read()
    os.makedirs("/output", exist_ok=True)
    with open("/output/" + name[:-3] + ".out", "wb") as fh:
        fh.write(solve(data))


if __name__ == "__main__":
    main()
