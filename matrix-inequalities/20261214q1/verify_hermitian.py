"""精确抽查 Hermite 版的两条不等式和等号条件。仅需 Python 3.8+。"""

from itertools import combinations, combinations_with_replacement, product
from math import prod
from random import Random


def inner(u, v, b):
    """坐标 (x,y) 表示 x + i sqrt(b) y。返回 u 与 v 的共轭内积的两个整系数。"""
    real = imag = 0
    for (x, y), (s, t) in zip(u, v):
        real += x*s + b*y*t
        imag += y*s - x*t
    return real, imag


def check(rows, q, b):
    """以 A = rows rows* / q 为输入。清除各式的公分母后用整数比较。"""
    n = len(rows)
    d = [inner(v, v, b)[0] for v in rows]
    off = 1
    for u, v in combinations(rows, 2):
        x, y = inner(u, v, b)
        # 把有序对 (i,j) 和 (j,i) 合并，得到模的平方。
        off *= (q-x)**2 + b*y**2
    bound = prod(sum(a**k * q**(n-1-k) for k in range(n)) for a in d)
    lhs = off * prod(abs(q-a) for a in d)
    rhs = prod(abs(q**n - a**n) for a in d)

    # 非零等号族的第一列除以共同对角元后，恰好遍历全部 n 次单位根。
    regular = False
    if d[0] > 0 and len(set(d)) == 1:
        a = d[0]
        phases = {inner(v, rows[0], b) for v in rows}

        def is_root(x, y):
            re, im = 1, 0
            for _ in range(n):
                re, im = re*x - b*im*y, re*y + im*x
            return re == a**n and im == 0

        regular = len(phases) == n and all(is_root(x, y) for x, y in phases)
    equal_off = n == 1 or not any(d) or regular
    if off > bound or (off == bound) != equal_off:
        raise AssertionError(("式 (2)", rows, q, b, off, bound))
    if lhs > rhs or (lhs == rhs) != (q in d or equal_off):
        raise AssertionError(("式 (1)", rows, q, b, lhs, rhs))
    return lhs == rhs


def samples():
    grid = [((x, y),) for x, y in product(range(-1, 2), repeat=2)]
    for n in range(1, 6):
        for rows in combinations_with_replacement(grid, n):
            for q in (1, 2, 3, 4):
                yield rows, q, 1

    # 模长为 2 的正三角形、正方形和正六边形。覆盖对角元小于、等于及大于 1。
    hexagon = [(2, 0), (1, 1), (-1, 1), (-2, 0), (-1, -1), (1, -1)]
    square = [(2, 0), (0, 2), (-2, 0), (0, -2)]
    for vertices, b in ((hexagon[::2], 3), (square, 1), (hexagon, 3)):
        for q in (1, 4, 8):
            yield [(p,) for p in vertices], q, b
        # 同一组相位，第一行向量模长变为其余各行的 2 倍。
        # 对角元 2 与 1/2 在缩放后相等，原式仍为严格不等式。
        yield [((4, 0),)] + [(p,) for p in vertices[1:]], 8, b

    rng = Random(20261214)
    for n in range(1, 13):
        for _ in range(300):
            rank_bound = rng.randint(1, n)
            b = rng.choice((1, 3))
            rows = [
                tuple((rng.randint(-4, 4), rng.randint(-4, 4))
                      for _ in range(rank_bound)) for _ in range(n)
            ]
            yield rows, rng.randint(1, 50 * rank_bound), b


if __name__ == "__main__":
    total = equal = 0
    for args in samples():
        equal += check(*args)
        total += 1
    print(f"通过 {total} 组。原式取等 {equal} 组，严格不等 {total-equal} 组。")
