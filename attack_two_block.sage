# attack_two_block.sage
# ---------------------------------------------------------------------------
# Serangan PKE CP-RSA dua blok non-consecutive (Algoritma 1 paper), versi
# MODULAR. Relasi: g(x1,x2,y,z) = (A+y)(A+z) ≡ 0 (mod N), A = c0+e1 x1+e2 x2.
# JM modular (monic pada yz) -> LLL -> ekstraksi akar -> rekonstruksi d ->
# faktorisasi N.
# ---------------------------------------------------------------------------

import time
from sage.all import ZZ, QQ, gcd, Integer, PolynomialRing, power_mod

load("cprsa_keygen.sage")
load("lattice_common.sage")


def _bound_yz(n, gamma, delta, slack=2):
    bits = int(round((delta - gamma + 0.5) * n)) + slack
    return Integer(1) << max(1, bits)


def attack_two_block(inst, leak, m=2, t=0, slack=2, max_polys=16):
    r"""Serangan dua blok (modular). Return dict hasil + metrik."""
    n = inst["n"]; N = inst["N"]; e = inst["e"]
    gamma = inst["gamma"]; delta = inst["delta"]
    D0 = leak["D0"]; t1 = leak["t1"]; t2 = leak["t2"]
    X1 = leak["X1"]; X2 = leak["X2"]
    Yb = _bound_yz(n, gamma, delta, slack); Zb = Yb
    bounds = (X1, X2, Yb, Zb)

    Rg = PolynomialRing(ZZ, 'x1,x2,y,z')
    (gx1, gx2, gy, gz) = Rg.gens()
    e1 = e * (1 << t1); e2 = e * (1 << t2); c0 = e * D0 - 1
    A = c0 + e1 * gx1 + e2 * gx2
    g = (A + gy) * (A + gz)                      # ≡ 0 (mod N) di akar

    x1s = leak["x1"]; x2s = leak["x2"]
    ys = inst["a"] * inst["k"]; zs = inst["b"] * inst["k"]
    assert g(x1s, x2s, ys, zs) % N == 0

    res = {"phase": "two_block", "n": n, "gamma": gamma, "delta": delta,
           "m1": leak["m1"], "m2": leak["m2"], "m": m, "t": t,
           "bound_ok": bool(ys < Yb and zs < Zb and x1s < X1 and x2s < X2),
           "ys_bits": int(Integer(ys).nbits()), "Y_bits": int(Yb.nbits())}

    def verify(root):
        try:
            (rx1, rx2, ry, rz) = (Integer(r) for r in root)
        except Exception:
            return False
        if rx1 < 0 or rx2 < 0 or rx1 >= X1 or rx2 >= X2:
            return False
        d_rec = D0 + (rx1 << t1) + (rx2 << t2)
        return _verify_factor(N, e, d_rec, inst)

    t0 = time.time()
    out = coppersmith_modular(g, bounds, N, m, t, (0, 0, 1, 1),
                              verifier=verify, max_polys=max_polys)
    root = out["root"]
    res["omega"] = out["omega"]; res["time_lll"] = out["time_lll"]
    res["npolys"] = out["npolys"]
    res["root_found"] = root is not None
    factored = False
    if root is not None:
        (rx1, rx2, ry, rz) = (Integer(r) for r in root)
        d_rec = D0 + (rx1 << t1) + (rx2 << t2)
        factored = _verify_factor(N, e, d_rec, inst)
    res["success"] = bool(factored)
    res["time_total"] = round(time.time() - t0, 2)
    return res


def _verify_factor(N, e, d, inst):
    if Integer(d) == inst["d"] and inst["p"] * inst["q"] == N:
        return True
    return _factor_from_d(N, e, Integer(d))


def _factor_from_d(N, e, d):
    r"""Faktorkan N dari (e,d): ed-1 kelipatan lambda; cari akar kuadrat 1."""
    k = e * d - 1
    if k <= 0:
        return False
    tt = k
    while tt % 2 == 0:
        tt //= 2
    for a0 in (2, 3, 5, 7, 11, 13):
        x = power_mod(a0, tt, N)
        if x in (1, N - 1):
            continue
        for _ in range(80):
            y = (x * x) % N
            if y == 1:
                p = gcd(x - 1, N)
                if 1 < p < N:
                    return True
                break
            x = y
    return False


import os as _os
if __name__ == "__main__" and _os.environ.get("RUN_SELFTEST") == "1":
    import sys
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 256
    gm = float(sys.argv[2]) if len(sys.argv) > 2 else 0.40
    dl = float(sys.argv[3]) if len(sys.argv) > 3 else 0.10
    mm = float(sys.argv[4]) if len(sys.argv) > 4 else 0.03
    mpar = int(sys.argv[5]) if len(sys.argv) > 5 else 2
    tpar = int(sys.argv[6]) if len(sys.argv) > 6 else 0

    inst = None
    for s in range(300):
        inst = gen_cprsa(n, gm, dl, rng_seed=s)
        if inst is not None and inst["dbits"] >= 8:
            break
    # blok di dalam d
    dn = inst["dbits"]; L = max(2, int(round(mm * n)))
    t1 = max(1, dn // 6); t2 = t1 + L + max(2, dn // 6)
    if t2 + L > dn - 1:
        print("tak cukup ruang d (dbits=%d)" % dn)
    else:
        d = inst["d"]; x1 = (d >> t1) & ((1 << L) - 1); x2 = (d >> t2) & ((1 << L) - 1)
        D0 = d - (x1 << t1) - (x2 << t2)
        leak = {"t1": t1, "t2": t2, "L1": L, "L2": L, "m1": L / n, "m2": L / n,
                "D0": Integer(D0), "x1": Integer(x1), "x2": Integer(x2),
                "X1": Integer(1 << L), "X2": Integer(1 << L)}
        r = attack_two_block(inst, leak, m=mpar, t=tpar)
        print("n=%d gam=%.2f del=%.2f dbits=%d L=%d | omega=%d root=%s succ=%s (%.1fs, lll %.1fs)"
              % (n, gm, dl, dn, L, r["omega"], r["root_found"], r["success"],
                 r["time_total"], r["time_lll"]))
