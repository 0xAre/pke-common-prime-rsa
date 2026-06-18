# baseline_zheng_nitaj.sage
# ---------------------------------------------------------------------------
# Replikasi serangan PKE satu blok (trivariate) gaya Zheng-Nitaj sebagai
# Gate A + pembanding. Versi MODULAR: g(x1,y,z) = (A+y)(A+z) ≡ 0 (mod N),
# A = c0 + e1 x1. JM modular (monic yz) -> fpylll LLL/BKZ -> ekstraksi akar.
# ---------------------------------------------------------------------------
import time
from sage.all import ZZ, QQ, Integer, PolynomialRing, gcd, power_mod

load("cprsa_keygen.sage")
load("lattice_common.sage")


def _bound_yz(n, gamma, delta, slack=2):
    bits = int(round((delta - gamma + 0.5) * n)) + slack
    return Integer(1) << max(1, bits)


def make_leak_one(inst, m1, t1=0):
    r"""Satu blok unknown berukuran m1*n bit pada posisi t1 (default LSB)."""
    n = inst["n"]; dn = inst["dbits"]
    L1 = int(round(m1 * n))
    if L1 <= 0 or t1 + L1 > dn:
        return None
    d = inst["d"]
    x1 = (d >> t1) & ((1 << L1) - 1)
    D0 = d - (x1 << t1)
    return {"t1": int(t1), "L1": int(L1), "m1": float(m1),
            "D0": Integer(D0), "x1": Integer(x1), "X1": Integer(1 << L1)}


def attack_one_block(inst, leak, m=2, t=0, slack=2, use_bkz=False, block_size=20):
    n = inst["n"]; N = inst["N"]; e = inst["e"]
    gamma = inst["gamma"]; delta = inst["delta"]
    D0 = leak["D0"]; t1 = leak["t1"]; X1 = leak["X1"]
    Yb = _bound_yz(n, gamma, delta, slack)
    bounds = (X1, Yb, Yb)
    Rg = PolynomialRing(ZZ, 'x1,y,z'); (gx1, gy, gz) = Rg.gens()
    e1 = e * (1 << t1); c0 = e * D0 - 1; A = c0 + e1 * gx1
    g = (A + gy) * (A + gz)
    x1s = leak["x1"]; ys = inst["a"] * inst["k"]; zs = inst["b"] * inst["k"]
    assert g(x1s, ys, zs) % N == 0

    def verify(root):
        try:
            (rx1, ry, rz) = (Integer(r) for r in root)
        except Exception:
            return False
        if rx1 < 0 or rx1 >= X1:
            return False
        d_rec = D0 + (rx1 << t1)
        return _verify_factor(N, e, d_rec, inst)

    t0 = time.time()
    out = coppersmith_modular(g, bounds, N, m, t, (0, 1, 1), verifier=verify,
                              use_bkz=use_bkz, block_size=block_size)
    root = out["root"]
    succ = False
    if root is not None:
        (rx1, ry, rz) = (Integer(r) for r in root)
        succ = _verify_factor(N, e, D0 + (rx1 << t1), inst)
    return {"phase": "one_block", "n": n, "gamma": gamma, "delta": delta,
            "m1": leak["m1"], "m": m, "t": t, "omega": out["omega"],
            "root_found": root is not None, "success": bool(succ),
            "time_total": round(time.time() - t0, 2), "time_lll": out["time_lll"],
            "ys_bits": int(Integer(ys).nbits()), "Y_bits": int(Yb.nbits())}


def _verify_factor(N, e, d, inst):
    if Integer(d) == inst["d"] and inst["p"] * inst["q"] == N:
        return True
    return _factor_from_d(N, e, Integer(d))


def _factor_from_d(N, e, d):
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
    n = 256
    print("=== single-block modular (Gate A check) ===")
    for (gm, dl, m1u) in [(0.45, 0.10, 0.03), (0.45, 0.12, 0.03),
                          (0.40, 0.10, 0.03), (0.40, 0.12, 0.04),
                          (0.35, 0.12, 0.04)]:
        inst = None
        for s in range(300):
            inst = gen_cprsa(n, gm, dl, rng_seed=s)
            if inst is not None and inst["dbits"] >= 8:
                break
        # ketahui MSB, blok unknown = LSB (m1u*n bit)
        leak = make_leak_one(inst, m1u, t1=0)
        if leak is None:
            print("gam=%.2f del=%.2f leak gagal" % (gm, dl)); continue
        r = attack_one_block(inst, leak, m=2, t=0)
        print("gam=%.2f del=%.2f dbits=%d L1=%d unknownfrac=%.3f | om=%d root=%s succ=%s ys=%d Y=%d (%.1fs)"
              % (gm, dl, inst["dbits"], leak["L1"], r["m1"], r["omega"],
                 r["root_found"], r["success"], r["ys_bits"], r["Y_bits"], r["time_total"]))
