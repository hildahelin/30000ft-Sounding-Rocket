"""kutle_butcesi_cad.py — SOLIDWORKS ölçümü + çizilmeyen kalemler (MEC-14). Konum: burun ucundan [m]."""
R = 0.0795/2
CAD = dict(m=3.34963, x=1.07224, Ilong=1.42830, Iroll=0.004750)   # SOLIDWORKS: kanatçık 66 mm, yük 0,85 kg (38 mm), motor bastırılmış
EK = [  # ad, kg, x, kaynak (K=katalog, T=tahmin → %10 marj)
    ("GPS izleyici + pil",                     0.07, 0.30, "K"),
    ("2 uçuş bilgisayarı + piller",            0.18, 0.98, "K"),
    ("Aviyonik kızak, rotlar, anahtarlar",     0.15, 0.98, "T"),
    ("Barut şarjları + ateşleyiciler",         0.02, 0.98, "T"),
    ("Ana paraşüt (Iris Ultra Compact 48\")",   0.20, 0.70, "K"),
    ("Ana: Kevlar ip, Nomex, bağlantılar",     0.25, 0.75, "T"),
    ("Drogue (haç, ripstop) + ip + bağl.",     0.29, 1.22, "T"),
    ("Göz cıvataları / U-cıvata (5 bölme)",    0.10, 0.90, "T"),
    ("Epoksi, boya, vidalar, shear pin, uç",   0.15, 1.20, "T"),
]
def toplam(yaz=False):
    rows = [("SOLIDWORKS montajı (ölçülen)", CAD["m"], CAD["m"], CAD["x"], "CAD")]
    for a, m, x, s in EK: rows.append((a, m, m*1.1 if s == "T" else m, x, s))
    M = sum(r[2] for r in rows); cg = sum(r[2]*r[3] for r in rows)/M
    I = CAD["Ilong"] + CAD["m"]*(CAD["x"]-cg)**2 + sum(r[2]*(r[3]-cg)**2 for r in rows[1:])
    Ir = CAD["Iroll"] + sum(r[2] for r in rows[1:])*(R*0.5)**2
    if yaz:
        for a, m, mm, x, s in rows: print(f"{a:40}{m:7.3f}{mm:7.3f}{x:7.3f}  {s}")
        print(f"TOPLAM {M:.3f} kg  CG {cg:.3f} m  I {I:.3f}  Iroll {Ir:.5f}")
    return M, cg, I, Ir
if __name__ == "__main__": toplam(True)
