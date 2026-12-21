"""
14_cd_hesabi.py — Bileşen bazlı sürüklenme (Cd) hesabı ve yüzey pürüzlülüğü duyarlılığı (SIM-04/05/06)

Yöntem: OpenRocket teknik dokümantasyonu (Niskanen, 2009, böl. 3.4) — Barrowman / Hoerner tabanlı
bileşen toplama. Referans alan: gövde kesit alanı A_ref = π·D²/4.
  CD = CD_sürtünme + CD_burun(basınç/dalga) + CD_taban + CD_kanatçık ön kenar + CD_kanatçık arka kenar
       + CD_ray butonları
Pürüzlülük k_s (eşdeğer kum tanesi) değerleri OpenRocket yüzey sınıflarından alınmıştır.
"""
import numpy as np

# --- Geometri (SOLIDWORKS modeli ile aynı) ---
D = 0.0795; R = D / 2; A_REF = np.pi * D**2 / 4
L_NOSE = 0.400; L_BODY = 2.300; L_TUBE = L_BODY - L_NOSE
C_R, C_T, SPAN, T_FIN, N_FIN = 0.180, 0.063, 0.066, 0.00635, 3
SWEEP_LE = np.arctan((C_R - C_T) / SPAN)           # ön kenar ok açısı
R_NOZZLE_EXIT = 0.024                               # motor nozul çıkışı (power-on taban azaltımı)
BUTON_ALAN = 2 * (3*16 + 5*7 + 3*11) * 1e-6           # 2 ray butonu ön alanı (taban+boyun+baş) [m²]

# Islak alanlar
# Von Kármán burun yüzeyi: profil r(x) ile sayısal integral
def vk_r(x):
    th = np.arccos(1 - 2 * x / L_NOSE)
    return R / np.sqrt(np.pi) * np.sqrt(th - np.sin(2 * th) / 2)
_x = np.linspace(0, L_NOSE, 2001); _r = vk_r(_x)
A_WET_NOSE = np.trapezoid(2 * np.pi * _r * np.sqrt(1 + np.gradient(_r, _x)**2), _x)
A_WET_TUBE = np.pi * D * L_TUBE
A_WET_BODY = A_WET_NOSE + A_WET_TUBE
A_FIN_1 = (C_R + C_T) / 2 * SPAN                    # tek yüz
A_WET_FINS = 2 * N_FIN * A_FIN_1
MAC = 2 / 3 * (C_R + C_T - C_R * C_T / (C_R + C_T))  # ortalama aerodinamik kord
FB = L_BODY / D                                     # gövde incelik oranı

# ISA (temsili irtifa: 4000 m MSL ≈ 3000 m AGL, motor sonu–Max-Q bölgesi)
def isa(h):
    T = 288.15 - 0.0065 * h; P = 101325 * (T / 288.15) ** 5.256
    rho = P / (287.05 * T); a = np.sqrt(1.4 * 287.05 * T)
    mu = 1.458e-6 * T**1.5 / (T + 110.4)
    return rho, a, mu / rho
RHO, A_SND, NU = isa(4000.0)

KS = {"Kaba (boyasız cam elyaf, 150 µm)": 150e-6,
      "Standart (zımparalı + boyalı, 20 µm) — tasarım değeri": 20e-6,
      "Parlatılmış (2 µm)": 2e-6}


def cf_skin(M, L, ks):
    """Sürtünme katsayısı: türbülanslı + pürüzlülük sınırı, sıkıştırılabilirlik düzeltmeli."""
    V = max(M, 0.01) * A_SND
    Re = V * L / NU
    cf_turb = 1 / (1.50 * np.log(Re) - 5.6) ** 2
    cf_rough = 0.032 * (ks / L) ** 0.2 if ks > 0 else 0
    cf_turb_c = cf_turb * (1 - 0.1 * M**2) if M < 1 else cf_turb / (1 + 0.15 * M**2) ** 0.58
    cf_rough_c = cf_rough / (1 + 0.18 * M**2)
    return max(cf_turb_c, cf_rough_c)


def cd_taban(M):
    return 0.12 + 0.13 * M**2 if M < 1 else 0.25 / M


def cd_ond_kenar(Mn):
    """Yuvarlatılmış/künt ön kenar basınç sürüklenmesi (kenara dik Mach ile)."""
    if Mn < 0.9:
        return (1 - Mn**2) ** -0.417 - 1
    if Mn < 1:
        return 1 - 1.785 * (Mn - 0.9)
    return 1.214 - 0.502 / Mn**2 + 0.1095 / Mn**4


def cd_burun(M):
    """Von Kármán burun basınç/dalga sürüklenmesi. Süpersonik: ince cisim teorisi
    CD = (D/L)² = 1/f² (Haack-Von Kármán, A_ref'e göre). Transonikte yumuşak geçiş."""
    f = L_NOSE / D
    cd_sup = 1 / f**2
    if M < 0.8:
        return 0.0
    if M < 1.0:
        return cd_sup * ((M - 0.8) / 0.2) ** 2 * 1.0
    if M < 1.2:
        return cd_sup * (1.0 + 0.3 * np.sin(np.pi * (M - 1.0) / 0.2))
    return cd_sup


BEVEL_KATSAYI = 0.3      # 10 mm simetrik bevel: künt kenar sürüklenmesinin ~%30'u kalır (Hoerner 1965, böl. 6)


def cd_toplam(M, ks, motor_calisiyor=False, ayrinti=False, bevel=True):
    # 1) Sürtünme (gövde + kanatçık), OpenRocket form faktörleri
    cf_b = cf_skin(M, L_BODY, ks)
    cf_f = cf_skin(M, MAC, ks)
    cd_f = (cf_b * (1 + 1 / (2 * FB)) * A_WET_BODY + cf_f * (1 + 2 * T_FIN / MAC) * A_WET_FINS) / A_REF
    # 2) Burun
    cd_n = cd_burun(M)
    # 3) Taban (motor çalışırken nozul çıkış alanı kadar azalır)
    a_taban = A_REF - (np.pi * R_NOZZLE_EXIT**2 if motor_calisiyor else 0)
    cd_b = cd_taban(M) * a_taban / A_REF
    # 4) Kanatçık ön kenar (künt, bevel yok) — dik Mach ve cos²Λ
    Mn = M * np.cos(SWEEP_LE)
    a_le = N_FIN * SPAN / np.cos(SWEEP_LE) * T_FIN
    cd_le = cd_ond_kenar(Mn) * np.cos(SWEEP_LE) ** 2 * a_le / A_REF * (BEVEL_KATSAYI if bevel else 1)
    # 5) Kanatçık arka kenar (kare kesit) — taban sürüklenmesi gibi
    a_te = N_FIN * SPAN * T_FIN
    cd_te = cd_taban(M) * a_te / A_REF * (BEVEL_KATSAYI if bevel else 1)
    # 6) Ray butonları
    cd_rb = 0.8 * (1 + 0.2 * min(M, 1.5) ** 2) * BUTON_ALAN / A_REF
    toplam = cd_f + cd_n + cd_b + cd_le + cd_te + cd_rb
    if ayrinti:
        return dict(sürtünme=cd_f, burun=cd_n, taban=cd_b, kanat_ön=cd_le, kanat_arka=cd_te,
                    ray_butonu=cd_rb, toplam=toplam)
    return toplam


MACH = np.r_[np.arange(0.0, 0.8, 0.1), np.arange(0.8, 1.3, 0.025), np.arange(1.3, 3.01, 0.1)]


def csv_yaz(ks, ad):
    for on, son in ((False, "poweroff"), (True, "poweron")):
        with open(f"data/cd_{son}_{ad}.csv", "w") as f:
            for M in MACH:
                f.write(f"{M:.3f},{cd_toplam(M, ks, on):.4f}\n")


if __name__ == "__main__":
    print(f"Islak alanlar: burun {A_WET_NOSE:.4f} m², tüp {A_WET_TUBE:.4f} m², kanatçık {A_WET_FINS:.4f} m², "
          f"A_ref {A_REF*1e4:.2f} cm², MAC {MAC*1000:.0f} mm, ok açısı {np.degrees(SWEEP_LE):.1f}°")
    for ad, ks in KS.items():
        print(f"\n{ad}")
        for M in (0.3, 0.6, 0.9, 1.0, 1.1, 1.5, 2.0):
            d = cd_toplam(M, ks, ayrinti=True)
            print(f"  M={M:3.1f}: " + "  ".join(f"{k} {v:.3f}" for k, v in d.items()))
    for ad, ks in zip(("kaba", "standart", "parlak"), KS.values()):
        csv_yaz(ks, ad)
    csv_yaz(60e-6, "boya60")
    print("\nCSV yazıldı: data/cd_poweroff|poweron_{kaba,standart,parlak,boya60}.csv")
