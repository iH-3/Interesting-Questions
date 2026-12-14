"""用有理 Gram 矩阵抽查原不等式、非对角不等式及其等号条件。"""

from itertools import combinations, combinations_with_replacement, product
from math import prod
from random import Random


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def check(vectors, q):
    """A_ij = <v_i,v_j>/q，q 是正整数。全程使用整数运算。"""
    n = len(vectors)
    diagonal = [dot(v, v) for v in vectors]

    # 式 (1) 两边乘以 q^(n^2)，按全部有序对直接计算。
    lhs = prod(abs(q - dot(u, v)) for u in vectors for v in vectors)
    rhs = prod(abs(q**n - d**n) for d in diagonal)

    # 式 (2) 两边乘以 q^(n(n-1))。每个无序对贡献一个平方。
    off = prod((q - dot(u, v))**2 for u, v in combinations(vectors, 2))
    bound = prod(
        sum(q**(n - 1 - k) * d**k for k in range(n))
        for d in diagonal
    )

    # 二阶额外等号族对应 v_1 = -v_2。
    opposite = n == 2 and all(x == -y for x, y in zip(*vectors))
    equal_off = n == 1 or not any(diagonal) or opposite
    equal_full = q in diagonal or equal_off
    if off > bound or (off == bound) != equal_off:
        raise AssertionError(("式 (2)", vectors, q, off, bound))
    if lhs > rhs or (lhs == rhs) != equal_full:
        raise AssertionError(("式 (1)", vectors, q, lhs, rhs))
    return lhs == rhs


def samples():
    # 小网格按向量多重集枚举，省去同时置换行列产生的重复。
    grid = list(product(range(-1, 2), repeat=2))
    for n in range(1, 6):
        for vectors in combinations_with_replacement(grid, n):
            for q in range(1, 5):
                yield vectors, q

    rng = Random(20261214)
    for n in range(1, 13):
        for _ in range(300):
            dim = rng.randrange(1, n + 1)
            vectors = [
                tuple(rng.randrange(-5, 6) for _ in range(dim))
                for _ in range(n)
            ]
            yield vectors, rng.randrange(1, 30 * dim)


if __name__ == "__main__":
    total = equal = 0
    for rows, denominator in samples():
        equal += check(rows, denominator)
        total += 1
    print(f"通过 {total} 组。原式取等 {equal} 组，严格不等 {total - equal} 组。")
