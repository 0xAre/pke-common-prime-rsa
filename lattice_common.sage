# lattice_common.sage
# ---------------------------------------------------------------------------
# Inti serangan: konstruksi polinomial target empat variabel, lattice bergaya
# Jochemsz-May (strategi *integer small roots*), reduksi LLL, dan ekstraksi
# akar. Dipakai oleh attack_two_block.sage dan baseline_zheng_nitaj.sage.
#
# Polinomial target (paper, eq:poly-full):
#   A = c0 + e1*x1 + e2*x2,   e1 = e*2^t1,  e2 = e*2^t2,  c0 = e*D0 - 1
#   f(x1,x2,y,z) = (A+z)(A+y) - N*y*z = 0   (berlaku PERSIS atas bilangan bulat)
# dengan y = a*k, z = b*k.
# ---------------------------------------------------------------------------

from sage.all import (PolynomialRing, ZZ, QQ, matrix, gcd, Integer, prod,
                      Ideal, vector)
import itertools


# ----------------------- pembentukan polinomial ----------------------------

def build_poly_two_block(N, e, D0, t1, t2):
    r"""Bangun f(x1,x2,y,z) sesuai eq:main-poly. Return (f, ring, (e1,e2,c0))."""
    Rg = PolynomialRing(ZZ, 'x1,x2,y,z')
    (x1, x2, y, z) = Rg.gens()
    e1 = e * (1 << t1)
    e2 = e * (1 << t2)
    c0 = e * D0 - 1
    A = c0 + e1 * x1 + e2 * x2
    f = (A + z) * (A + y) - N * y * z
    return f, Rg, (Integer(e1), Integer(e2), Integer(c0))


def build_poly_one_block(N, e, D0, t1):
    r"""Versi satu blok (baseline Zheng-Nitaj): set x2=0 -> f(x1,y,z)."""
    Rg = PolynomialRing(ZZ, 'x1,y,z')
    (x1, y, z) = Rg.gens()
    e1 = e * (1 << t1)
    c0 = e * D0 - 1
    A = c0 + e1 * x1
    f = (A + z) * (A + y) - N * y * z
    return f, Rg, (Integer(e1), Integer(c0))


# ----------------------- util monomial / lattice ---------------------------

def _mon_exps(poly):
    """Himpunan tuple eksponen monomial dari sebuah polinomial Sage."""
    return set(tuple(int(a) for a in mm.degrees()) for mm in poly.monomials())


def _scale(exps, bounds):
    """s(v) = prod X_i^{v_i}."""
    s = Integer(1)
    for a, X in zip(exps, bounds):
        s *= X ** int(a)
    return s


def jm_build_lattice(f, bounds, m, t):
    r"""Konstruksi basis lattice Jochemsz-May (integer strategy).

    bounds: tuple bound per variabel, urut sesuai f.parent().gens().
    m, t  : parameter iterasi & extra-shift (t = floor(tau*m)).

    Mengembalikan (B, cols, info) dengan B matriks ZZ (baris=shift poly,
    kolom=monomial M_down, entri sudah terskala bound), cols daftar tuple
    eksponen, info dict (dim, dll). Basis disusun agar segitiga.
    """
    Rg = f.parent()
    nvar = Rg.ngens()
    # himpunan monomial f^{m-1} dan f^m
    fm1 = _mon_exps(f ** (m - 1)) if m >= 1 else {tuple([0] * nvar)}
    fm = _mon_exps(f ** m)

    # extra shift: geser pada DUA variabel pertama (x1[,x2]) sebanyak 0..t
    nshift = min(2, nvar - 1)  # dua-blok: geser x1,x2 ; satu-blok: geser x1
    shift_ranges = [range(t + 1) if i < nshift else range(1)
                    for i in range(nvar)]

    def expand(base_set):
        out = set()
        for base in base_set:
            for delta in itertools.product(*shift_ranges):
                out.add(tuple(base[i] + delta[i] for i in range(nvar)))
        return out

    Mup = expand(fm1)        # monomial untuk shift "useful"
    Mdown = expand(fm)       # seluruh kolom
    Mup &= Mdown             # jamin subset

    # mu_i = derajat maksimum tiap variabel pada Mup
    mu = [max((u[i] for u in Mup), default=0) for i in range(nvar)]

    # U = ||f(bounds)||_inf  (koefisien terskala maksimum)
    U = max(abs(Integer(c)) * _scale(tuple(int(a) for a in mono.degrees()), bounds)
            for c, mono in zip(f.coefficients(), f.monomials()))
    Rconst = U * prod(bounds[i] ** mu[i] for i in range(nvar))

    cols = sorted(Mdown, key=lambda u: (sum(u), u))  # urutan naik
    col_idx = {u: j for j, u in enumerate(cols)}
    omega = len(cols)

    rows = []
    fdict = {tuple(int(a) for a in mono.degrees()): Integer(c)
             for c, mono in zip(f.coefficients(), f.monomials())}

    for u in cols:
        row = [Integer(0)] * omega
        if u in Mup:
            # useful: g = x^u * f , entri terskala bound
            for we, wc in fdict.items():
                v = tuple(u[i] + we[i] for i in range(nvar))
                if v in col_idx:           # selalu benar (v in Mdown)
                    row[col_idx[v]] += wc * _scale(v, bounds)
        else:
            # extra: g = Rconst * x^u  (baris berat, satu monomial)
            row[col_idx[u]] = Rconst * _scale(u, bounds)
        rows.append(row)

    B = matrix(ZZ, rows)
    info = {"omega": int(omega), "m": int(m), "t": int(t),
            "U_bits": int(U.nbits()), "Rconst_bits": int(Rconst.nbits()),
            "mu": [int(x) for x in mu]}
    return B, cols, info


def jm_build_lattice_modular(g, bounds, modulus, m, t, lead_exp):
    r"""Konstruksi lattice JM strategi MODULAR untuk akar g(.)=0 mod `modulus`.

    g monic pada monomial pemimpin l = lead_exp (koef 1). Untuk k=0..m dan
    monomial x^v pada g^m dengan x^v/l^k masih monomial g^{m-k}, shift:
        g_v = (x^v / l^k) * g^k * modulus^{m-k}
    Extra-shift menggeser variabel-x (dua pertama) 0..t. Semua shift vanish
    mod modulus^m di akar. Return (B, cols, info).
    """
    Rg = g.parent()
    nvar = Rg.ngens()
    gens = Rg.gens()
    l = tuple(int(a) for a in lead_exp)

    # monomial g^k untuk k=0..m
    mon_pow = {}
    gp = Rg(1)
    for k in range(0, m + 1):
        mon_pow[k] = _mon_exps(gp) if k > 0 else {tuple([0] * nvar)}
        gp = gp * g
    mons_gm = mon_pow[m]

    # k(v) = max k sehingga x^v - k*l >=0 dan (x^v - k*l) in mon(g^{m-k})
    def kmax(v):
        best = 0
        for k in range(0, m + 1):
            w = tuple(v[i] - k * l[i] for i in range(nvar))
            if any(c < 0 for c in w):
                break
            if w in mon_pow[m - k]:
                best = k
        return best

    # himpunan kolom: monomial g^m + extra-shift pada dua variabel pertama
    nshift = min(2, nvar - 1)
    shift_ranges = [range(t + 1) if i < nshift else range(1) for i in range(nvar)]
    cols_set = set()
    base_kv = {}
    for v in mons_gm:
        for dl in itertools.product(*shift_ranges):
            w = tuple(v[i] + dl[i] for i in range(nvar))
            cols_set.add(w)
    cols = sorted(cols_set, key=lambda u: (sum(u), u))
    col_idx = {u: j for j, u in enumerate(cols)}
    omega = len(cols)

    gpow = {0: Rg(1)}
    acc = Rg(1)
    for k in range(1, m + 1):
        acc = acc * g
        gpow[k] = acc

    rows = []
    for v in cols:
        k = kmax(v)
        w = tuple(v[i] - k * l[i] for i in range(nvar))
        # poly shift = x^w * g^k * modulus^{m-k}
        monomial = prod(gens[i] ** int(w[i]) for i in range(nvar))
        shift = monomial * gpow[k] * (Integer(modulus) ** (m - k))
        row = [Integer(0)] * omega
        for c, mono in zip(shift.coefficients(), shift.monomials()):
            ev = tuple(int(a) for a in mono.degrees())
            if ev in col_idx:
                row[col_idx[ev]] += Integer(c) * _scale(ev, bounds)
        rows.append(row)

    B = matrix(ZZ, rows)
    info = {"omega": int(omega), "m": int(m), "t": int(t),
            "modulus_bits": int(Integer(modulus).nbits())}
    return B, cols, info


def poly_from_vector(vec, cols, bounds, Rg):
    r"""Konversi vektor (terskala) hasil LLL kembali ke polinomial (un-scale)."""
    (gens) = Rg.gens()
    poly = Rg(0)
    for coeff, u in zip(vec, cols):
        if coeff == 0:
            continue
        s = _scale(u, bounds)
        if s == 0 or (coeff % s) != 0:
            # seharusnya habis dibagi; jika tidak, lewati (numerik)
            q = Integer(coeff) // s
        else:
            q = Integer(coeff) // s
        mono = prod(gens[i] ** int(u[i]) for i in range(len(u)))
        poly += q * mono
    return poly


# ----------------------- reduksi lattice via fpylll ------------------------

def reduce_fpylll(B, use_bkz=False, block_size=20):
    r"""Reduksi basis B (matriks ZZ Sage) memakai pustaka fpylll.

    use_bkz=False -> LLL; use_bkz=True -> BKZ (reduksi lebih kuat, vektor lebih
    pendek). Mengembalikan matriks ZZ Sage hasil reduksi. Fallback ke LLL Sage
    jika fpylll tidak tersedia.
    """
    try:
        from fpylll import IntegerMatrix, LLL, BKZ
    except Exception:
        return B.LLL()
    rows = [[int(B[i, j]) for j in range(B.ncols())] for i in range(B.nrows())]
    A = IntegerMatrix.from_matrix(rows)
    LLL.reduction(A)                       # selalu LLL dulu (stabil)
    if use_bkz:
        bs = min(block_size, A.nrows)
        try:
            par = BKZ.Param(block_size=bs, strategies=BKZ.DEFAULT_STRATEGY,
                            flags=BKZ.AUTO_ABORT)
            BKZ.reduction(A, par)
        except Exception:
            pass                           # jatuh kembali ke hasil LLL
    out = [[Integer(A[i, j]) for j in range(A.ncols)] for i in range(A.nrows)]
    return matrix(ZZ, out)


# ----------------------- pemecah Coppersmith modular -----------------------

def coppersmith_modular(g, bounds, modulus, m, t, lead_exp,
                        verifier=None, max_polys=6,
                        use_bkz=False, block_size=20):
    r"""Cari akar kecil g(.)=0 mod `modulus` via JM modular + (LLL/BKZ) + ekstraksi.

    Reduksi memakai fpylll (LLL atau BKZ). Return dict hasil + metrik.
    """
    import time as _time
    Rg = g.parent()
    t0 = _time.time()
    B, cols, info = jm_build_lattice_modular(g, bounds, modulus, m, t, lead_exp)
    Bred = reduce_fpylll(B, use_bkz=use_bkz, block_size=block_size)
    t_lll = _time.time() - t0
    polys = []
    for i in range(info["omega"]):
        p = poly_from_vector(list(Bred[i]), cols, bounds, Rg)
        if p != 0:
            polys.append(p)
    root = extract_root(polys, Rg, extra=None, verifier=verifier,
                        max_polys=max_polys)
    return {"root": root, "omega": info["omega"], "time_lll": round(t_lll, 2),
            "npolys": len(polys), "reducer": "BKZ-%d" % block_size if use_bkz else "LLL"}


# ----------------------- ekstraksi akar ------------------------------------

def extract_root(polys, Rg, extra=None, max_polys=10, verifier=None,
                 time_budget=60):
    r"""Cari akar bersama bilangan bulat dari kumpulan polinomial.

    Ambil hingga max_polys polinomial non-nol terpendek (derajat lalu jumlah
    monomial). Pada subset berukuran naik, hitung dimensi ideal atas QQ; jika
    0-dimensi, hitung variety dan saring solusi bilangan bulat. ``verifier``
    (opsional) memvalidasi kandidat. Dibatasi ``time_budget`` detik agar tidak
    menggantung. Return tuple akar (urut gens) atau None.
    """
    import time as _t
    t_start = _t.time()
    gens = Rg.gens()
    nv = len(gens)
    cand = [p for p in polys if p != 0]
    cand = sorted(cand, key=lambda p: (p.degree(), len(p.monomials())))
    cand = cand[:max_polys]
    if extra is not None and extra != 0:
        cand = [extra] + cand
    if not cand:
        return None

    # coba sedikit ukuran subset saja (nv .. nv+2) agar Groebner tak dipanggil
    # berulang kali pada ideal berkoefisien besar (lambat).
    for ksz in range(min(nv, len(cand)), min(nv + 3, len(cand) + 1)):
        if _t.time() - t_start > time_budget:
            break
        subset = cand[:ksz]
        try:
            I = Ideal([p.change_ring(QQ) for p in subset])
            dim = I.dimension()
        except Exception:
            continue
        if dim != 0:
            continue
        try:
            V = I.variety(QQ)
        except Exception:
            continue
        for sol in V:
            try:
                root = tuple(Integer(sol[g]) for g in gens)
            except (TypeError, ValueError):
                continue
            if verifier is not None and verifier(root):
                return root
            if verifier is None and all(r in ZZ for r in root):
                return root
    return None
