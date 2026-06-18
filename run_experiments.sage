# run_experiments.sage
# ---------------------------------------------------------------------------
# Kampanye eksperimen PKE CP-RSA. Menulis CSV inkremental (anti-hilang data),
# timeout per percobaan via signal.alarm. Dua fase:
#   (1) single-block (baseline Zheng-Nitaj, trivariate)  -> Gate A + kurva leakage
#   (2) two-block (four-variate)                         -> karakterisasi
# Pemakaian:  sage run_experiments.sage <phase> <n> <trials>
#   phase = one | two | both     (default both)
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

RESULTS = "results"
os.makedirs(RESULTS, exist_ok=True)


def with_timeout(fn, secs):
    r"""Jalankan fn() dengan batas waktu via alarm() Sage (bisa interupsi C).

    AlarmInterrupt adalah BaseException, jadi ditangkap eksplisit.
    """
    try:
        alarm(float(secs))
        out = fn()
        cancel_alarm()
        return out
    except (AlarmInterrupt, Exception):
        try:
            cancel_alarm()
        except Exception:
            pass
        return None


# --------- konfigurasi grid (region layak m kecil) ----------
GAMMAS = [0.35, 0.40, 0.45]
# delta layak (di bawah frontier feasibility). Catatan: paper menulis
# delta 0.5-0.7, tetapi itu di luar region layak untuk m kecil pada modulus
# 256-512 bit (lihat laporan analisis). Kita sapu delta kecil-menengah.
DELTAS = [0.10, 0.15, 0.20]
PER_TRIAL_TO = 8       # detik


def make_leak_two(inst, L):
    n = inst["n"]; dn = inst["dbits"]
    t1 = max(1, dn // 8); t2 = t1 + L + max(2, dn // 8)
    if t2 + L > dn - 1:
        return None
    d = inst["d"]; x1 = (d >> t1) & ((1 << L) - 1); x2 = (d >> t2) & ((1 << L) - 1)
    D0 = d - (x1 << t1) - (x2 << t2)
    return {"t1": t1, "t2": t2, "L1": L, "L2": L, "m1": L / n, "m2": L / n,
            "D0": Integer(D0), "x1": Integer(x1), "x2": Integer(x2),
            "X1": Integer(1 << L), "X2": Integer(1 << L)}


def run_one_block(n, trials, m=2, t=0):
    path = os.path.join(RESULTS, "results_one_block_%d_m%d.csv" % (n, m))
    fcsv = open(path, "w", newline="")
    w = csv.writer(fcsv)
    w.writerow(["phase", "n", "gamma", "delta", "L1", "m1", "unknown_frac",
                "trials", "successes", "success_rate", "omega",
                "avg_time", "ys_bits", "Y_bits"])
    fcsv.flush()
    for gm in GAMMAS:
        for dl in DELTAS:
            dn_nom = int(round(dl * n))
            # sapu ukuran blok unknown L1 (bit) sebagai fraksi dari d
            for frac in [0.25, 0.35, 0.45]:
                L1 = max(2, int(round(frac * dn_nom)))
                if L1 >= dn_nom:
                    continue
                succ = 0; tot = 0; tsum = 0.0; om = 0; ysb = 0; yb = 0
                for s in range(trials):
                    inst = gen_cprsa(n, gm, dl, rng_seed=1000 * int(dl * 100) + 7 * s + int(gm * 100))
                    if inst is None or inst["dbits"] < L1 + 2:
                        continue
                    leak = make_leak_one(inst, L1 / n, t1=0)
                    if leak is None:
                        continue
                    tot += 1
                    t0 = time.time()
                    r = with_timeout(lambda: attack_one_block(inst, leak, m=m, t=t), PER_TRIAL_TO)
                    tsum += time.time() - t0
                    if r is not None:
                        om = r["omega"]; ysb = r["ys_bits"]; yb = r["Y_bits"]
                        if r["success"]:
                            succ += 1
                if tot == 0:
                    continue
                sr = round(succ / tot, 3)
                w.writerow(["one", n, gm, dl, L1, round(L1 / n, 4),
                            round(L1 / max(1, dn_nom), 3), tot, succ, sr, om,
                            round(tsum / tot, 2), ysb, yb])
                fcsv.flush()
                print("ONE n=%d g=%.2f d=%.2f L1=%d/%d uf=%.2f | %d/%d sr=%.2f om=%d (%.2fs)"
                      % (n, gm, dl, L1, dn_nom, L1 / max(1, dn_nom), succ, tot, sr, om, tsum / max(1, tot)))
                sys.stdout.flush()
    fcsv.close()
    print("-> %s" % path)


def run_two_block(n, trials, m=2, t=0):
    path = os.path.join(RESULTS, "results_two_block_%d_m%d.csv" % (n, m))
    fcsv = open(path, "w", newline="")
    w = csv.writer(fcsv)
    w.writerow(["phase", "n", "gamma", "delta", "L", "m1", "m2",
                "trials", "successes", "success_rate", "omega",
                "avg_time", "ys_bits", "Y_bits"])
    fcsv.flush()
    for gm in GAMMAS:
        for dl in DELTAS:
            dn_nom = int(round(dl * n))
            for L in [3, 5, 7]:
                if 3 * L + 6 > dn_nom:
                    continue
                succ = 0; tot = 0; tsum = 0.0; om = 0; ysb = 0; yb = 0
                for s in range(trials):
                    inst = gen_cprsa(n, gm, dl, rng_seed=2000 * int(dl * 100) + 7 * s + int(gm * 100))
                    if inst is None or inst["dbits"] < 3 * L + 6:
                        continue
                    leak = make_leak_two(inst, L)
                    if leak is None:
                        continue
                    tot += 1
                    t0 = time.time()
                    r = with_timeout(lambda: attack_two_block(inst, leak, m=m, t=t), PER_TRIAL_TO)
                    tsum += time.time() - t0
                    if r is not None:
                        om = r["omega"]; ysb = r["ys_bits"]; yb = r["Y_bits"]
                        if r["success"]:
                            succ += 1
                if tot == 0:
                    continue
                sr = round(succ / tot, 3)
                w.writerow(["two", n, gm, dl, L, round(L / n, 4), round(L / n, 4),
                            tot, succ, sr, om, round(tsum / tot, 2), ysb, yb])
                fcsv.flush()
                print("TWO n=%d g=%.2f d=%.2f L=%d | %d/%d sr=%.2f om=%d (%.2fs)"
                      % (n, gm, dl, L, succ, tot, sr, om, tsum / max(1, tot)))
                sys.stdout.flush()
    fcsv.close()
    print("-> %s" % path)


if __name__ == "__main__":
    phase = sys.argv[1] if len(sys.argv) > 1 else "both"
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 256
    trials = int(sys.argv[3]) if len(sys.argv) > 3 else 20
    mpar = int(sys.argv[4]) if len(sys.argv) > 4 else 2
    if phase in ("one", "both"):
        run_one_block(n, trials, m=mpar)
    if phase in ("two", "both"):
        run_two_block(n, trials, m=mpar)
