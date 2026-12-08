"""Norms of C_n(alpha) at the denominators q_k of the convergents of alpha.

Reproduces the table in the last section of the paper and tests Theorem 1.3
on random alpha.  The recursion is run in high precision, because the norm
can become huge between two denominators and then small again.

Usage: python3 norms.py            (needs mpmath; takes about a minute)
"""
import random
import mpmath as mp


def norms(partial_quotients, n_max, prec):
    """List of (q_k, ||C_{q_k}||, max of ||C_n|| for q_{k-1} < n <= q_k)."""
    mp.mp.prec = prec
    p0, p1, q0, q1 = 1, 0, 0, 1
    denominators = {1}
    for a in partial_quotients:
        p0, p1 = p1, a * p1 + p0
        q0, q1 = q1, a * q1 + q0
        denominators.add(q1)
    q = mp.expjpi(2 * mp.mpf(p1) / q1)      # alpha is replaced by p1/q1
    z = mp.mpc(1)
    a, b, c, d = mp.mpc(1), mp.mpc(0), mp.mpc(0), mp.mpc(1)
    rows, peak = [], mp.mpf(0)
    for n in range(1, n_max + 1):
        z *= q
        a, b, c, d = a + b, z * a, c + d, z * c          # C_n = C_{n-1} M(q^n)
        s = abs(a) ** 2 + abs(b) ** 2 + abs(c) ** 2 + abs(d) ** 2
        norm = mp.sqrt((s + mp.sqrt(max(s * s - 4, 0))) / 2)   # |det C_n| = 1
        peak = max(peak, norm)
        if n in denominators:
            rows.append((n, norm, peak))
            peak = mp.mpf(0)
    return rows


if __name__ == "__main__":
    examples = [
        ("(sqrt(5)-1)/2", [1] * 40, 11000),
        ("sqrt(2)-1", [2] * 30, 6000),
        ("e-2", [1, 2, 1, 1, 4, 1, 1, 6, 1, 1, 8, 1, 1, 10, 1, 1, 12], 9000),
        ("pi-3", [7, 15, 1, 292, 1, 1, 1, 2, 1, 3, 1, 14], 33300),
    ]
    for name, pq, n_max in examples:
        print(f"alpha = {name}")
        for n, norm, peak in norms(pq, n_max, 600):
            print(f"  q_k = {n:6d}   norm = {mp.nstr(norm, 5):8s} max = {mp.nstr(peak, 4)}")

    random.seed(1)
    worst = 0
    for _ in range(40):
        # Gauss-Kuzmin distributed partial quotients
        pq = [max(1, int(1 / (2 ** random.uniform(1e-6, 1) - 1))) for _ in range(40)]
        worst = max(worst, max(r[1] for r in norms(pq, 1500, 1500)))
    print("largest norm at any q_k <= 1500, 40 random alpha:", mp.nstr(worst, 5))
