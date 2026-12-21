"""22_kanatcik_tarama.py — Statik marj aralığını daraltmak için kanatçık geometrisi taraması (AER-15, AER-18)."""
import numpy as np, itertools, json, falcon_model as fm
f0 = fm.ucus(fm.roket(), terminate_on_apogee=True)
tt = np.linspace(f0.out_of_rail_time, 4.3, 40); Mt = np.array([f0.mach_number(x) for x in tt])
def sm_aralik(fin, kutle=None, cg=None):
    r = fm.roket(fin=fin, kutle=kutle, cg=cg)
    s = np.array([r.stability_margin(M, t) for M, t in zip(Mt, tt)])
    return s.min(), s.max()
sonuc = []
for cr, ct, b, sw in itertools.product([0.14, 0.16, 0.18, 0.20, 0.22], [0.03, 0.05, 0.063, 0.08], np.arange(0.054, 0.090, 0.004), [0.06, 0.09, 0.117, 0.15]):
    if ct > cr or sw + ct > cr + 0.06: continue
    lo, hi = sm_aralik(dict(root_chord=cr, tip_chord=ct, span=round(b, 3), sweep_length=sw, position=2.30 - cr))
    sonuc.append((cr, ct, round(b, 3), sw, lo, hi))
s = np.array(sonuc)
w = s[:, 5] - s[:, 4]; pay = np.minimum(s[:, 4] - 1.5, 3.0 - s[:, 5])
i = np.argsort(-pay)[:12]
print("kök  uç   açık  süpürme | SM min  SM max  genişlik  pay")
for k in i: print(f"{s[k,0]:.3f} {s[k,1]:.3f} {s[k,2]:.3f} {s[k,3]:.3f} | {s[k,4]:.2f}  {s[k,5]:.2f}  {w[k]:.2f}  {pay[k]:+.2f}")
k0 = [j for j, r in enumerate(sonuc) if r[:4] == (0.18, 0.063, 0.066, 0.117)]
print("mevcut:", sonuc[k0[0]] if k0 else sm_aralik({}))
print(f"en dar genişlik {w.min():.2f}, en iyi pay {pay.max():+.2f}")
json.dump(sonuc, open("data/kanatcik_tarama.json", "w"))
