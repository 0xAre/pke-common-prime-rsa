#!/usr/bin/env python3
# analyze_results.py
# ---------------------------------------------------------------------------
# Ringkas CSV hasil eksperimen menjadi tabel (markdown) + plot (PNG).
# Jalankan: sage -python analyze_results.py    (atau python3 jika ada matplotlib)
# ---------------------------------------------------------------------------
import csv, os, glob, re

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")


def parse_nm(path):
    """Ambil (n, m) dari nama file results_*_<n>_m<m>.csv (m opsional)."""
    base = os.path.basename(path)
    mt = re.search(r"_(\d+)_m(\d+)\.csv$", base)
    if mt:
        return int(mt.group(1)), int(mt.group(2))
    mt = re.search(r"_(\d+)\.csv$", base)
    return (int(mt.group(1)) if mt else 0), 2

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    HAVE_PLT = True
except Exception:
    HAVE_PLT = False


def load(path):
    rows = []
    with open(path) as f:
        for r in csv.DictReader(f):
            rows.append(r)
    return rows


def summarize_one(rows, n, m=2):
    """Tabel markdown + plot success rate vs fraksi bit unknown (single-block)."""
    out = ["", "## Single-block (baseline) — n=%d, m=%d" % (n, m), ""]
    out.append("| gamma | delta | unknown_frac | L1 (bit) | trials | succ | success_rate | omega | avg_t(s) |")
    out.append("|---|---|---|---|---|---|---|---|---|")
    by_gd = {}
    for r in rows:
        key = (float(r["gamma"]), float(r["delta"]))
        by_gd.setdefault(key, []).append(r)
        out.append("| %.2f | %.2f | %.2f | %s | %s | %s | %.2f | %s | %s |" % (
            float(r["gamma"]), float(r["delta"]), float(r["unknown_frac"]),
            r["L1"], r["trials"], r["successes"], float(r["success_rate"]),
            r["omega"], r["avg_time"]))
    # leakage minimum empiris: unknown_frac maksimum dengan sr>=0.5
    out += ["", "### Ambang leakage empiris (sr>=0.5)", ""]
    out.append("| gamma | delta | max_unknown_frac(sr>=0.5) | delta_K_min = delta*(1-uf) |")
    out.append("|---|---|---|---|")
    for (gm, dl), rs in sorted(by_gd.items()):
        ok = [float(r["unknown_frac"]) for r in rs if float(r["success_rate"]) >= 0.5]
        if ok:
            uf = max(ok)
            dkmin = dl * (1 - uf)
            out.append("| %.2f | %.2f | %.3f | %.4f |" % (gm, dl, uf, dkmin))
        else:
            out.append("| %.2f | %.2f | (tak ada) | - |" % (gm, dl))

    if HAVE_PLT:
        plt.figure(figsize=(7, 5))
        for (gm, dl), rs in sorted(by_gd.items()):
            rs = sorted(rs, key=lambda r: float(r["unknown_frac"]))
            xs = [float(r["unknown_frac"]) for r in rs]
            ys = [float(r["success_rate"]) for r in rs]
            if any(y > 0 for y in ys):
                plt.plot(xs, ys, marker="o", label="g=%.2f d=%.2f" % (gm, dl))
        plt.xlabel("Fraksi bit unknown dari d (L1 / (delta*n))")
        plt.ylabel("Success rate")
        plt.title("Single-block PKE CP-RSA (n=%d): success rate vs leakage" % n)
        plt.ylim(-0.05, 1.05)
        plt.grid(True, alpha=0.3)
        plt.legend(fontsize=8)
        p = os.path.join(RES, "plot_one_block_%d_m%d.png" % (n, m))
        plt.savefig(p, dpi=130, bbox_inches="tight")
        plt.close()
        out.append("")
        out.append("Plot: %s" % p)
    return "\n".join(out)


def summarize_two(rows, n):
    out = ["", "## Two-block — n=%d (karakterisasi)" % n, ""]
    out.append("| gamma | delta | L | omega | trials | succ | success_rate | avg_t(s) |")
    out.append("|---|---|---|---|---|---|---|---|")
    for r in rows:
        out.append("| %.2f | %.2f | %s | %s | %s | %s | %.2f | %s |" % (
            float(r["gamma"]), float(r["delta"]), r["L"], r["omega"],
            r["trials"], r["successes"], float(r["success_rate"]), r["avg_time"]))
    return "\n".join(out)


def main():
    md = ["# Ringkasan Hasil Eksperimen", ""]
    for path in sorted(glob.glob(os.path.join(RES, "results_one_block_*.csv"))):
        n, m = parse_nm(path)
        md.append(summarize_one(load(path), n, m))
    for path in sorted(glob.glob(os.path.join(RES, "results_two_block_*.csv"))):
        n, m = parse_nm(path)
        md.append(summarize_two(load(path), n))
    outp = os.path.join(RES, "summary.md")
    with open(outp, "w") as f:
        f.write("\n".join(md))
    print("Wrote %s" % outp)
    print("\n".join(md))


if __name__ == "__main__":
    main()
