# run_focus.sage
# ---------------------------------------------------------------------------
# Run fokus: (1) efek parameter m (2 vs 3) pada success rate di titik layak;
# (2) dokumentasi two-block. Timeout per percobaan longgar agar m=3 sempat
# menyelesaikan Groebner. Menulis CSV terpisah.
# ---------------------------------------------------------------------------
import sys, os, csv, time
from sage.all import Integer, alarm, cancel_alarm
try:
    from cysignals.signals import AlarmInterrupt
except Exception:
    class AlarmInterrupt(BaseException):
        pass

load("cprsa_keygen.sage")
load("lattice_common.sage")
load("baseline_zheng_nitaj.sage")
load("attack_two_block.sage")

RES = "results"
os.makedirs(RES, exist_ok=True)
TO = 30


def wt(fn, secs):
    try:
        alarm(float(secs)); out = fn(); cancel_alarm(); return out
    except (AlarmInterrupt, Exception):
        try: cancel_alarm()
        except Exception: pass
        return None


# ---- (1) efek m pada single-block di titik layak ----
def m_effect():
    path = os.path.join(RES, "results_m_effect.csv")
    f = open(path, "w", newline=""); w = csv.writer(f)
    w.writerow(["n", "gamma", "delta", "unknown_frac", "L1", "m", "omega",
                "trials", "successes", "success_rate", "avg_time"])
    f.flush()
    n = 256
    for (gm, dl) in [(0.45, 0.15), (0.35, 0.10)]:
        dn = int(round(dl * n))
        for frac in [0.30, 0.40]:
            L1 = max(2, int(round(frac * dn)))
            for m in [2, 3]:
                succ = 0; tot = 0; ts = 0.0; om = 0
                for s in range(15):
                    inst = gen_cprsa(n, gm, dl, rng_seed=500 + 11 * s + int(gm * 100) + int(dl * 1000))
                    if inst is None or inst["dbits"] < L1 + 2:
                        continue
                    leak = make_leak_one(inst, L1 / n, t1=0)
                    if leak is None:
                        continue
                    tot += 1; t0 = time.time()
                    r = wt(lambda: attack_one_block(inst, leak, m=m, t=0), TO)
                    ts += time.time() - t0
                    if r is not None:
                        om = r["omega"]
                        if r["success"]:
                            succ += 1
                if tot == 0:
                    continue
                w.writerow([n, gm, dl, round(L1 / dn, 3), L1, m, om, tot, succ,
                            round(succ / tot, 3), round(ts / tot, 2)])
                f.flush()
                print("MEFF g=%.2f d=%.2f uf=%.2f L1=%d m=%d | %d/%d sr=%.2f om=%d (%.1fs)"
                      % (gm, dl, L1 / dn, L1, m, succ, tot, succ / tot, om, ts / max(1, tot)))
                sys.stdout.flush()
    f.close()


# ---- (2) dokumentasi two-block ----
def two_doc():
    path = os.path.join(RES, "results_two_block_256_m2.csv")
    f = open(path, "w", newline=""); w = csv.writer(f)
    w.writerow(["phase", "n", "gamma", "delta", "L", "m1", "m2", "trials",
                "successes", "success_rate", "omega", "avg_time", "ys_bits", "Y_bits"])
    f.flush()
    n = 256
    for (gm, dl, L) in [(0.45, 0.15, 5), (0.40, 0.15, 5), (0.45, 0.10, 4),
                        (0.35, 0.12, 4)]:
        dn = inst_dn = int(round(dl * n))
        succ = 0; tot = 0; ts = 0.0; om = 0; ysb = 0; yb = 0
        for s in range(8):
            inst = gen_cprsa(n, gm, dl, rng_seed=700 + 11 * s + int(gm * 100))
            if inst is None or inst["dbits"] < 3 * L + 6:
                continue
            dnn = inst["dbits"]; t1 = max(1, dnn // 8); t2 = t1 + L + max(2, dnn // 8)
            if t2 + L > dnn - 1:
                continue
            d = inst["d"]; x1 = (d >> t1) & ((1 << L) - 1); x2 = (d >> t2) & ((1 << L) - 1)
            D0 = d - (x1 << t1) - (x2 << t2)
            leak = {"t1": t1, "t2": t2, "L1": L, "L2": L, "m1": L / n, "m2": L / n,
                    "D0": Integer(D0), "x1": Integer(x1), "x2": Integer(x2),
                    "X1": Integer(1 << L), "X2": Integer(1 << L)}
            tot += 1; t0 = time.time()
            r = wt(lambda: attack_two_block(inst, leak, m=2, t=0), TO)
            ts += time.time() - t0
            if r is not None:
                om = r["omega"]; ysb = r["ys_bits"]; yb = r["Y_bits"]
                if r["success"]:
                    succ += 1
        if tot == 0:
            continue
        w.writerow(["two", n, gm, dl, L, round(L / n, 4), round(L / n, 4), tot,
                    succ, round(succ / tot, 3), om, round(ts / tot, 2), ysb, yb])
        f.flush()
        print("TWO g=%.2f d=%.2f L=%d | %d/%d sr=%.2f om=%d (%.1fs)"
              % (gm, dl, L, succ, tot, succ / tot, om, ts / max(1, tot)))
        sys.stdout.flush()
    f.close()


if __name__ == "__main__":
    import sys
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("meff", "all"):
        m_effect()
    if what in ("two", "all"):
        two_doc()
    print("FOCUS_DONE")
