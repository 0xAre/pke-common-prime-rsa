# cprsa_keygen.sage
# ---------------------------------------------------------------------------
# Pembangkit instans Common Prime RSA (CP-RSA) untuk eksperimen PKE dua blok.
#
# CP-RSA (Hinek 2006):  p = 2*g*a + 1,  q = 2*g*b + 1,  g prima besar bersama,
# gcd(a,b)=1, sehingga lambda(N) = lcm(p-1,q-1) = 2*g*a*b.
# Persamaan kunci:  e*d = 2*g*a*b*k + 1.
#
# Parameter: n (bit N), gamma (g ~ N^gamma), delta (d ~ N^delta).
# ---------------------------------------------------------------------------

import sys
from sage.all import random_prime, gcd, inverse_mod, is_prime, ZZ, Integer


def gen_cprsa(n, gamma, delta, max_tries=20000, rng_seed=None):
    r"""Bangkitkan satu instans CP-RSA berukuran ~n bit.

    Mengembalikan dict berisi N, e, d, p, q, g, a, b, k, lam dan metadata.
    Mengembalikan None jika gagal dalam batas percobaan.
    """
    if rng_seed is not None:
        set_random_seed(rng_seed)

    gbits = max(2, Integer(round(gamma * n)))
    # a, b dipilih agar p, q masing-masing ~ n/2 bit:  2*g*a ~ 2^(n/2).
    abits = max(2, Integer(n // 2 - gbits))

    g = random_prime(2 ** gbits - 1, lbound=2 ** (gbits - 1))

    # --- cari a sehingga p = 2*g*a+1 prima ---
    p = None
    a = None
    for _ in range(max_tries):
        a_try = ZZ.random_element(2 ** (abits - 1), 2 ** abits)
        if a_try <= 0:
            continue
        p_try = 2 * g * a_try + 1
        if is_prime(p_try):
            a, p = a_try, p_try
            break
    if p is None:
        return None

    # --- cari b: gcd(a,b)=1, q=2*g*b+1 prima, q != p ---
    q = None
    b = None
    for _ in range(max_tries):
        b_try = ZZ.random_element(2 ** (abits - 1), 2 ** abits)
        if b_try <= 0 or gcd(a, b_try) != 1:
            continue
        q_try = 2 * g * b_try + 1
        if is_prime(q_try) and q_try != p:
            b, q = b_try, q_try
            break
    if q is None:
        return None

    N = p * q
    lam = 2 * g * a * b  # = lcm(p-1, q-1) sebab gcd(a,b)=1

    # --- pilih d ~ N^delta dengan gcd(d, lam) = 1, lalu e = d^{-1} mod lam ---
    dbits = max(3, Integer(round(delta * n)))
    e = None
    d = None
    for _ in range(max_tries):
        d_try = ZZ.random_element(2 ** (dbits - 1), 2 ** dbits)
        if gcd(d_try, lam) != 1:
            continue
        e_try = Integer(inverse_mod(d_try, lam))
        if e_try <= 1:
            continue
        d, e = d_try, e_try
        break
    if d is None:
        return None

    k = (e * d - 1) // lam
    # sanity
    assert e * d - 1 == lam * k
    assert (e * d) % lam == 1
    assert p == 2 * g * a + 1 and q == 2 * g * b + 1
    assert gcd(a, b) == 1

    return {
        "n": int(n), "gamma": float(gamma), "delta": float(delta),
        "N": Integer(N), "e": Integer(e), "d": Integer(d),
        "p": Integer(p), "q": Integer(q),
        "g": Integer(g), "a": Integer(a), "b": Integer(b),
        "k": Integer(k), "lam": Integer(lam),
        "nbits_actual": int(N.nbits()),
        "gbits": int(g.nbits()), "dbits": int(d.nbits()),
        "abits": int(a.nbits()), "bbits": int(b.nbits()),
    }


def make_leak(inst, m1, m2, t1=None, t2=None):
    r"""Bagi d menjadi D0 + 2^{t1} x1 + 2^{t2} x2 (dua blok tak berurutan).

    L_i = round(m_i * n) bit per blok. Mengembalikan dict leakage atau None
    jika geometri blok tidak valid (overlap / melebihi panjang d).
    """
    n = inst["n"]
    d = inst["d"]
    L1 = int(round(m1 * n))
    L2 = int(round(m2 * n))
    if L1 <= 0 or L2 <= 0:
        return None
    if t1 is None:
        t1 = n // 4
    if t2 is None:
        t2 = n // 2
    # syarat non-overlap: t2 >= t1 + L1 ; dan blok kedua tak melebihi d
    if not (t2 >= t1 + L1):
        return None

    x1 = (d >> t1) & ((1 << L1) - 1)
    x2 = (d >> t2) & ((1 << L2) - 1)
    D0 = d - (x1 << t1) - (x2 << t2)
    assert D0 + (x1 << t1) + (x2 << t2) == d

    return {
        "t1": int(t1), "t2": int(t2), "L1": int(L1), "L2": int(L2),
        "m1": float(m1), "m2": float(m2),
        "D0": Integer(D0), "x1": Integer(x1), "x2": Integer(x2),
        "X1": Integer(1 << L1), "X2": Integer(1 << L2),
    }


import os as _os
if __name__ == "__main__" and _os.environ.get("RUN_KEYGEN_TEST") == "1":
    # smoke test
    for (n, gm, dl) in [(128, 0.30, 0.6), (256, 0.30, 0.6)]:
        inst = None
        for s in range(50):
            inst = gen_cprsa(n, gm, dl, rng_seed=s)
            if inst is not None:
                break
        assert inst is not None, "keygen gagal"
        leak = make_leak(inst, m1=0.10, m2=0.10)
        assert leak is not None
        # verifikasi rekonstruksi
        d_rec = leak["D0"] + (leak["x1"] << leak["t1"]) + (leak["x2"] << leak["t2"])
        ok = (d_rec == inst["d"]) and (inst["p"] * inst["q"] == inst["N"])
        print("n=%d gamma=%.2f delta=%.2f | Nbits=%d gbits=%d dbits=%d | leak L1=%d L2=%d | recon=%s"
              % (n, gm, dl, inst["nbits_actual"], inst["gbits"], inst["dbits"],
                 leak["L1"], leak["L2"], ok))
    print("KEYGEN_OK")
