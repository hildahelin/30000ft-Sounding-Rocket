"""
18_isinma.py — Aerodinamik ısınma (MEC-01, AER-08, PRP-05) ve sıcaklıkta flutter (AER-12)
Yöntem:
  * Yörünge RocketPy'den (nominal uçuş).
  * Adyabatik duvar (geri kazanım) sıcaklığı: T_aw = T∞ [1 + r (γ-1)/2 M²], türbülanslı r = Pr^(1/3) = 0,89.
  * Isı taşınım katsayısı: türbülanslı düz levha, Eckert referans sıcaklık yöntemi
      T* = T∞ + 0,5 (T_w - T∞) + 0,22 (T_aw - T∞);  St = 0,0296 Re*_x^-0,2 Pr^-2/3;  h = St ρ* c_p V
  * Malzemede 1B geçici iletim (sonlu farklar): G10/G12, k = 0,29 W/mK, ρ = 1850 kg/m³, c = 1100 J/kgK.
      Kanatçık: 6,35 mm, iki yüzden ısınır -> yarı kalınlık 3,175 mm, orta düzlem yalıtılmış.
      Gövde: 1,65 mm duvar, iç yüz yalıtılmış (kötümser).
  * Işınım kaybı ε = 0,9 dahil (küçük).
  * Flutter: Martin (NACA TN 4197). G(T): G10 kayma modülü sıcaklıkla düşer; Tg'ye yaklaşırken hızla azalır.
      Kötümser tablo (FR-4/G10 DMA eğilimleri): 20 °C 1,00 · 80 °C 0,90 · 100 °C 0,80 · 120 °C 0,60 · 140 °C 0,35 · 160 °C 0,20
      Flutter için kesit ortalama sıcaklığındaki G kullanılır (rijitliği tüm kesit belirler).
"""
import numpy as np, falcon_model as fm

GAM, PR, CP, R_AIR = 1.4, 0.71, 1005.0, 287.05
K_M, RHO_M, C_M, EPS, SIG = 0.29, 1850.0, 1100.0, 0.9, 5.67e-8
TG_ALT, TG_UST = 120.0, 140.0   # G10 epoksi camsı geçiş başlangıcı (yumuşama) [°C]

def mu_air(T):  # Sutherland
    return 1.716e-5 * (T / 273.15) ** 1.5 * (273.15 + 110.4) / (T + 110.4)

G_TABLO = np.array([[20, 1.0], [80, 0.90], [100, 0.80], [120, 0.60], [140, 0.35], [160, 0.20], [200, 0.10]])
def g_oran(Tc): return np.interp(Tc, G_TABLO[:, 0], G_TABLO[:, 1])

def isil_gecmis(f, x, kalinlik, t_son=60.0, N=40, dt=0.002):
    """x: önden uzaklık [m]; kalinlik: ısınan yarı-kalınlık [m]. Dönüş: t, T_yuzey, T_ortalama, T_aw (°C)"""
    dz = kalinlik / (N - 1); a = K_M / (RHO_M * C_M)
    assert a * dt / dz**2 < 0.5
    T = np.full(N, f.env.temperature(f.env.elevation))
    ts, Ty, To, Taw_l, Ge = [], [], [], [], []
    zmid = kalinlik - np.arange(N) * dz          # orta düzleme uzaklık
    w = zmid**2                                    # burulma/eğilme rijitliğinde katman ağırlığı ~ z²
    t = 0.0; kay = 0
    while t < t_son:
        h_alt = f.z(t); V = f.speed(t)
        Tinf = f.env.temperature(h_alt); P = f.env.pressure(h_alt)
        M = V / np.sqrt(GAM * R_AIR * Tinf)
        Taw = Tinf * (1 + PR ** (1 / 3) * (GAM - 1) / 2 * M**2)
        Tw = T[0]
        Ts = Tinf + 0.5 * (Tw - Tinf) + 0.22 * (Taw - Tinf)
        rho_s = P / (R_AIR * Ts)
        Re = rho_s * V * x / mu_air(Ts)
        hc = 0.0296 * max(Re, 1.0) ** -0.2 * PR ** (-2 / 3) * rho_s * CP * V if V > 1 else 2.0
        q = hc * (Taw - Tw) - EPS * SIG * (Tw**4 - Tinf**4)
        Tn = T.copy()
        Tn[1:-1] = T[1:-1] + a * dt / dz**2 * (T[2:] - 2 * T[1:-1] + T[:-2])
        Tn[0] = T[0] + 2 * a * dt / dz**2 * (T[1] - T[0]) + 2 * dt * q / (RHO_M * C_M * dz)
        Tn[-1] = T[-1] + 2 * a * dt / dz**2 * (T[-2] - T[-1])
        T = Tn; t += dt; kay += 1
        if kay % 25 == 0:
            ts.append(t); Ty.append(T[0] - 273.15); To.append(T.mean() - 273.15); Taw_l.append(Taw - 273.15)
            Ge.append((g_oran(T - 273.15) * w).sum() / w.sum())
    isil_gecmis.Ge = np.array(Ge)
    return np.array(ts), np.array(Ty), np.array(To), np.array(Taw_l)


def flutter_hizi(G, h_alt, f):
    """Martin (NACA TN 4197) — kanatçık: kök 180, uç 63, açıklık 66, t 6,35 mm."""
    cr, ct, b, t = 0.180, 0.063, 0.066, 0.00635
    S = (cr + ct) / 2 * b; AR = b**2 / S; lam = ct / cr
    P = f.env.pressure(h_alt); a = np.sqrt(GAM * R_AIR * f.env.temperature(h_alt))
    # Apogee Components (2011) düzeltilmiş biçimi: 39,3 psi = 270 964 Pa sabiti, P/P0 ile (kötümser)
    X = 270964.0 * (P / 101325.0) * AR**3 * (lam + 1) / (2 * (AR + 2) * (t / cr) ** 3)
    return a * np.sqrt(G / X)

if __name__ == "__main__":
    f = fm.ucus(fm.roket())
    durumlar = {
        "Kanatçık, ön kenardan 20 mm (bevel sonrası)": (0.020, 0.00635 / 2),
        "Kanatçık, kord ortası (90 mm)": (0.090, 0.00635 / 2),
        "Gövde, burun-gövde birleşimi (x = 0,45 m)": (0.45, 0.00165),
        "Gövde, kanatçık bölgesi (x = 2,1 m)": (2.1, 0.00165),
    }
    sonuc = {}; Gef = {}
    for ad, (x, L) in durumlar.items():
        t, Ty, To, Taw = isil_gecmis(f, x, L)
        sonuc[ad] = (t, Ty, To, Taw); Gef[ad] = isil_gecmis.Ge
        i = Ty.argmax(); j = To.argmax()
        ust = t[Ty > TG_ALT]
        print(f"{ad}: yüzey max {Ty[i]:.0f} °C (t={t[i]:.1f} s), kesit ortalaması max {To[j]:.0f} °C (t={t[j]:.1f} s); "
              f"yüzey > {TG_ALT:.0f} °C süresi {len(ust)*0.05:.1f} s")
    t, Ty, To, Taw = sonuc["Kanatçık, ön kenardan 20 mm (bevel sonrası)"]
    print(f"Max adyabatik duvar sıcaklığı {Taw.max():.0f} °C")
    # Sıcaklıkta flutter: oda sıcaklığı G = 3,0 GPa; zaman boyunca oran
    G0 = 3.0e9
    tt = t[t < 12]; oran0 = []; oranT = []
    _, _, To_mid, _ = sonuc["Kanatçık, kord ortası (90 mm)"]
    for k, ti in enumerate(tt):
        V = f.speed(ti); h = f.z(ti)
        Tbulk = max(To[k], To_mid[k])
        oran0.append(flutter_hizi(G0, h, f) / V)
        oranT.append(flutter_hizi(G0 * g_oran(Tbulk), h, f) / V)
    m = tt > 1.0
    Ge = np.minimum(Gef["Kanatçık, ön kenardan 20 mm (bevel sonrası)"], Gef["Kanatçık, kord ortası (90 mm)"])
    oranW = np.array([flutter_hizi(G0 * Ge[k], f.z(ti), f) / f.speed(ti) for k, ti in enumerate(tt)])
    print(f"Isınma dahil, z²-ağırlıklı etkin G ile (dış katmanların yumuşaması): min {oranW[1:][tt[1:]>1].min():.2f}, "
          f"o anda G_etkin/G0 = {Ge[:len(tt)][m][oranW[m].argmin()]:.2f}; en düşük G_etkin/G0 = {Ge[:len(tt)][m].min():.2f}")
    oranS = np.array([flutter_hizi(G0 * g_oran(Ty[k]), f.z(ti), f) / f.speed(ti) for k, ti in enumerate(tt)])
    oran0, oranT = np.array(oran0), np.array(oranT)
    m = tt > 1.0
    print(f"Flutter oranı (oda sıcaklığı G): min {oran0[m].min():.2f}; ısınma dahil: min {oranT[m].min():.2f} "
          f"(t={tt[m][oranT[m].argmin()]:.1f} s, kesit ort. {To[:len(tt)][m][oranT[m].argmin()]:.0f} °C)")
    print(f"Çok kötümser sınır (tüm kesit yüzey sıcaklığında): min {oranS[m].min():.2f} (t={tt[m][oranS[m].argmin()]:.1f} s)")
    np.savez("data/isinma.npz", t=t, Ty=Ty, To=To, Taw=Taw, Ty_g=sonuc["Gövde, burun-gövde birleşimi (x = 0,45 m)"][1],
             tt=tt, oran0=oran0, oranT=oranT, oranW=oranW)
