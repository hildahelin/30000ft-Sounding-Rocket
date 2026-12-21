"""21_govde_egilme.py — Max-Q anında gövde eğilmesi (MEC-07 / GEN-07 kapsamında ek kontrol).
Serbest-serbest kiriş: aerodinamik normal kuvvetler (burun + kanatçık, α = 5°) ve atalet (öteleme + dönme) yükleri dengeli;
eğilme momenti dağılımı kesit kesit toplanır. Kütle dağılımı: gövde ve burun yayılı, motor ve iç parçalar ayrık.
"""
import numpy as np, falcon_model as fm
f = fm.ucus(fm.roket(), terminate_on_apogee=True); r = f.rocket
tq = f.max_dynamic_pressure_time; q = f.max_dynamic_pressure; M = f.mach_number(tq)
D, d = 0.0795, 0.0762; S = np.pi * D**2 / 4; a = np.radians(5)
# kütle dağılımı (Max-Q anı): motor kalan yakıtla
x = np.linspace(0, 2.31, 2311); dx = x[1] - x[0]; m = np.zeros_like(x)
m_mot = 2.683 + f.rocket.motor.propellant_mass(tq)
blk = (x >= 1.417) & (x <= 2.31); m[blk] += m_mot / blk.sum()
# motorsuz kütle: 0–2,30 m arasında doğrusal yoğunluk p(x) = A + Bx; toplam 4,856 kg, CG 1,031 m
L = 2.30; Mg, cg0 = fm.M_GOVDE, fm.CG
B = (Mg * cg0 - Mg * L / 2) / (L**3 / 3 - L**3 / 4); A = (Mg - B * L**2 / 2) / L
p = np.where(x <= L, A + B * x, 0.0); m += p * dx
mt = m.sum(); xcg = np.sum(m * x) / mt; I = np.sum(m * (x - xcg) ** 2)
cpn, cpf = 0.200, 2.202
cna_n = 2.0; cna_f = (r.total_lift_coeff_der(M) if hasattr(r, "total_lift_coeff_der") else 6.4) - cna_n
cna_f = float(r.evaluate_lift_coefficient_derivative()(M)) - cna_n if False else cna_f
Nn = q * S * cna_n * a; Nf = q * S * cna_f * a
F = Nn + Nf; Mcg = Nn * (cpn - xcg) + Nf * (cpf - xcg)
acc = F / mt; alpha_dd = Mcg / I
# kesit eğilme momenti: x noktasının önündeki tüm kuvvetlerin momenti
Mb = np.zeros_like(x)
for i, xi in enumerate(x):
    on = x < xi
    ext = (Nn * (xi - cpn) if xi > cpn else 0) + (Nf * (xi - cpf) if xi > cpf else 0)
    inert = -np.sum(m[on] * (acc + alpha_dd * (x[on] - xcg)) * (xi - x[on]))
    Mb[i] = ext + inert
Ixx = np.pi / 64 * (D**4 - d**4); c = D / 2
i = np.abs(Mb).argmax(); sig = abs(Mb[i]) * c / Ixx
s_bas = (2649.4 + q * S * 0.6) / (np.pi / 4 * (D**2 - d**2))
print(f"Max-Q: t={tq:.2f} s, q={q/1e3:.0f} kPa, Mach {M:.2f}; CNα burun {cna_n:.2f}, kanatçık {cna_f:.2f}; α=5° -> N_burun {Nn:.0f} N, N_kanat {Nf:.0f} N")
print(f"En büyük eğilme momenti {abs(Mb[i]):.0f} N·m, x={x[i]*1000:.0f} mm -> eğilme gerilmesi {sig/1e6:.1f} MPa; "
      f"basma {s_bas/1e6:.1f} MPa; toplam {(sig+s_bas)/1e6:.1f} MPa; G12 250 MPa -> SF {250e6/(sig+s_bas):.0f}")
E = 17e9; L = 1.9; Pcr = np.pi**2 * E * Ixx / L**2
print(f"  kontrol: kuyruk ucunda moment {Mb[-1]:.1f} N·m (≈0 olmalı); en düşük yoğunluk {p[x<=L].min():.2f} kg/m")
print(f"Euler burkulma (serbest-serbest uç, L=1,9 m, E=17 GPa): P_cr = {Pcr/1e3:.0f} kN >> itki 2,6 kN")
for xj in (0.930, 1.030):
    j = np.argmin(abs(x - xj)); print(f"  bağlantı x={xj*1000:.0f} mm: M = {abs(Mb[j]):.0f} N·m -> σ_eğilme {abs(Mb[j])*c/Ixx/1e6:.1f} MPa (kupler bindirmesiyle taşınır)")
