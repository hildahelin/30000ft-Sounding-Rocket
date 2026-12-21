"""
15_kurtarma_yapisal.py — Kurtarma (PAR-01..05, PAR-11/12, REC-07..10) ve yapısal emniyet (GEN-07)
Final konfigürasyon: M2020, kanatçık açıklığı 66 mm, faydalı yük 0,85 kg.
Rev. 2 (Abdullah geri bildirimi): drogue 500 m AGL'de 20–30 m/s; kara barut R·T birim düzeltmesi; ana bölme 265 mm; M8 göz cıvatası.
"""
import numpy as np, warnings; warnings.filterwarnings("ignore")
from rocketpy import Environment, Flight, Rocket, GenericMotor
import kutle_butcesi_cad as kb

G = 9.81
M_GOVDE, CG, I_L, I_R = kb.toplam()
MOTOR_BOS = 7.032 - 4.349                       # M2020 yanmış kovan [kg]
M_INIS = M_GOVDE + MOTOR_BOS

def isa(h_msl):
    T = 288.15 - 0.0065 * h_msl; P = 101325 * (T / 288.15) ** 5.256
    return P / (287.05 * T), P, T

# ---------------- Paraşüt boyutlandırma (PAR-04) ----------------
# Drogue: haç (cruciform) kanopi, Cd 0,75 (Knacke 1992: 0,60–0,85), yüksek hızda kararlı (PAR-07)
# Ana: Fruity Chutes Iris Ultra Compact 48" (toroidal), Cd 2,2 (üretici verisi)
CD_DROGUE, CX_DROGUE = 0.75, 1.15               # Cx: Knacke 1992 tablo 5-1 (haç 1,1–1,2)
CD_MAIN, CX_MAIN = 2.2, 1.8                      # Cx: toroidal/kapalı kanopi için kötümser değer
D_MAIN = 48 * 0.0254
S_MAIN = np.pi * D_MAIN**2 / 4
V_DROGUE_HEDEF = 21.0                            # 500 m AGL'de, ana açılmadan hemen önce (PAR-01: 20–30 m/s)

if __name__ == "__main__":
    print(f"İniş kütlesi: gövde {M_GOVDE:.3f} + yanmış motor {MOTOR_BOS:.3f} = {M_INIS:.3f} kg  (CG {CG:.3f} m)")
    W = M_INIS * G
    # tepe noktası irtifası simülasyondan sonra güncellenir; önce boyutlandırma
    h_apo = 1000 + 9336; rho_apo = isa(h_apo)[0]
    h_main = 1000 + 500; rho_main = isa(h_main)[0]; rho_yer = isa(1000)[0]
    cds_drogue = 2 * W / (rho_main * V_DROGUE_HEDEF**2)
    S_drogue = cds_drogue / CD_DROGUE
    w_kol = np.sqrt(S_drogue / 5)                # haç: 5 eş kare, kol uzunluğu = kol genişliği
    cds_main = CD_MAIN * S_MAIN
    v = lambda cds, rho: np.sqrt(2 * W / (rho * cds))
    print(f"\nDROGUE (haç): CdS = {cds_drogue:.3f} m², S = {S_drogue:.3f} m², kol genişliği {w_kol*1000:.0f} mm, açıklık {3*w_kol*1000:.0f} mm")
    print(f"  iniş hızı: tepe ({h_apo:.0f} m MSL, ρ={rho_apo:.3f}) {v(cds_drogue, rho_apo):.1f} m/s | "
          f"500 m AGL (ρ={rho_main:.3f}) {v(cds_drogue, rho_main):.1f} m/s")
    print(f"ANA (Iris Ultra 48\"): S = {S_MAIN:.3f} m², CdS = {cds_main:.3f} m²")
    print(f"  yere temas hızı (ρ={rho_yer:.3f}): {v(cds_main, rho_yer):.2f} m/s,  E_k = {0.5*M_INIS*v(cds_main, rho_yer)**2:.0f} J")

    # ---------------- Simülasyondan açılma anı hızları ----------------
    env = Environment(latitude=40.0, longitude=33.0, elevation=1000); env.set_atmospheric_model(type="standard_atmosphere")
    mot = GenericMotor.load_from_eng_file("data/Cesaroni_8429M2020-P.eng", nozzle_radius=0.024, chamber_radius=0.033,
        chamber_height=0.793, chamber_position=0.4465, center_of_dry_mass_position=0.4465, nozzle_position=0)
    r = Rocket(radius=0.0795/2, mass=M_GOVDE, inertia=(I_L, I_L, I_R), power_off_drag="data/cd_poweroff_standart.csv",
               power_on_drag="data/cd_poweron_standart.csv", center_of_mass_without_motor=CG, coordinate_system_orientation="nose_to_tail")
    r.set_rail_buttons(1.30, 2.25, angular_position=60); r.add_motor(mot, position=2.31)
    r.add_nose(length=0.400, kind="von karman", position=0)
    r.add_trapezoidal_fins(n=3, root_chord=0.180, tip_chord=0.063, span=0.066, sweep_length=0.117, position=2.12)
    r.add_parachute("drogue", cd_s=cds_drogue, trigger="apogee", sampling_rate=105, lag=1.5)
    r.add_parachute("main", cd_s=cds_main, trigger=500, sampling_rate=105, lag=1.5)
    f = Flight(rocket=r, environment=env, rail_length=6.0, inclination=85, heading=0)
    t_d = f.parachute_events[0][0] + 1.5; t_m = f.parachute_events[1][0] + 1.5
    for ad, t, cds, cx in (("Drogue", t_d, cds_drogue, CX_DROGUE), ("Ana", t_m, cds_main, CX_MAIN)):
        h = f.z(t); V = f.speed(t); rho = isa(h)[0]; q = 0.5 * rho * V**2
        Fo = cx * 1.0 * q * cds                  # Pflanz, X1 = 1 (kötümser)
        print(f"\n{ad} açılması: t={t:.1f} s, h={h-1000:.0f} m AGL, V={V:.1f} m/s, q={q:.0f} Pa -> F_o = {Fo:.0f} N ({Fo/W:.1f} g)")
        if ad == "Ana": F_ANA = Fo
        else: F_DROGUE = Fo
    print(f"Tepe noktası {f.apogee-1000:.0f} m, iniş hızı {abs(f.impact_velocity):.1f} m/s, toplam süre {f.t_final:.0f} s")

    # Şok kordonu (PAR-11/12): 1/4" Kevlar, kopma 1500 lbf
    F_kopma = 1500 * 4.448
    print(f"\nŞok kordonu 1/4\" Kevlar: kopma {F_kopma:.0f} N -> SF ana {F_kopma/F_ANA:.1f}, drogue {F_kopma/F_DROGUE:.1f} (≥2,0)")
    print(f"  uzunluk ≥ 3 × 2,30 m = 6,9 m -> her bölme için 7 m")

    # ---------------- Kara barut (REC-07..10) ----------------
    D_I = 0.0762; A_BH = np.pi * D_I**2 / 4
    # Kara barut yanma ürünleri: R = 22,16 ft·lbf/(lbm·°R) = 119,2 J/(kg·K), T = 3307 °R = 1837 K
    # (Rev. 1'de 266 in·lbf/(lbm·°R) değeri yanlışlıkla J/(kg·K) diye kullanılmıştı: R·T 2,1 kat büyüktü)
    R_BP, T_BP = 119.2, 1837.0
    ETA = 0.5                                    # ısı kaybı + eksik yanma: %50 verim varsayımı -> ×2
    TAU_NAYLON = 50e6; D_PIM = 1.57e-3           # M2 naylon 6/6 vida, diş dibi çapı
    F_PIM = TAU_NAYLON * np.pi * D_PIM**2 / 4
    a_y = max(-f.ax(t) if False else 0, 0)
    # yanma sonu yavaşlama: sürüklenme / kütle (burnout anında)
    tb = 4.3; D_burn = 0.5 * isa(f.z(tb))[0] * f.speed(tb)**2 * 0.55 * 0.0795**2 * np.pi / 4
    a_y = D_burn / (M_GOVDE + MOTOR_BOS)
    print(f"\nYanma sonu yavaşlama ≈ {a_y:.0f} m/s² ({a_y/G:.1f} g), pim başına kesme {F_PIM:.0f} N")
    VENT_dP = 1000.0                             # 2× Ø3 mm havalandırma deliği ile kalan basınç farkı (kötümser)
    bolmeler = {  # ad: (uzunluk, paraşüt hacmi, kordon hacmi, koruyucu hacmi, ayrılan ön kütle)
        "Ana (565–830 mm)":    (0.265, 0.67e-3, 0.15e-3, 0.08e-3, 0.30 + 0.40 + 0.80 + 0.053 * 2 + 0.07),
        "Drogue (1130–1411 mm)": (0.281, 0.25e-3, 0.15e-3, 0.08e-3, M_GOVDE - 1.2),
    }
    for ad, (L, Vp, Vk, Vc, m_u) in bolmeler.items():
        V_top = A_BH * L; V_s = V_top - Vp - Vk - Vc
        F_erken = m_u * a_y + VENT_dP * A_BH
        n = int(np.ceil(1.5 * F_erken / F_PIM)); n = max(n, 3)
        F_p = n * F_PIM; F_f = 20.0
        P_g = 2.0 * (F_p + F_f) / A_BH            # SF 2,0 (gösterge basıncı)
        m_bp = P_g * V_top / (R_BP * T_BP) / ETA  # toplam bölme hacmi ile (paraşüt sıkışır)
        dolu = (Vp + Vk + Vc) / V_top
        print(f"  doluluk oranı {dolu*100:.0f} %")
        print(f"{ad}: V_toplam {V_top*1e3:.2f} L, V_serbest {V_s*1e3:.2f} L | erken ayrılma kuvveti {F_erken:.0f} N -> "
              f"{n}× M2 naylon pim = {F_p:.0f} N | gerekli basınç {P_g/1000:.0f} kPa (gösterge) | barut {m_bp*1000:.2f} g "
              f"(yedek şarj ×1,25 = {1.25*m_bp*1000:.2f} g)")

    # ---------------- Yapısal emniyet (GEN-07) ----------------
    print("\nYAPISAL EMNİYET KATSAYILARI")
    F_itki = 2649.4; q_max = f.max_dynamic_pressure
    A_tup = np.pi / 4 * (0.0795**2 - 0.0762**2)
    D_maxq = q_max * 0.60 * 0.0795**2 * np.pi / 4
    s_tup = (F_itki + D_maxq) / A_tup
    print(f"  Gövde tüpü basma: σ = {s_tup/1e6:.1f} MPa, G12 basma 250 MPa -> SF {250e6/s_tup:.0f}")
    # kanatçık kökü: süpersonik CNα ≈ 4/√(M²−1), α = 5°
    Mq = f.mach_number(f.max_dynamic_pressure_time); S_f = (0.18 + 0.063) / 2 * 0.066
    N = q_max * S_f * 4 / np.sqrt(Mq**2 - 1) * np.radians(5)
    y_c = 0.066 * (0.18 + 2 * 0.063) / (3 * (0.18 + 0.063))
    Mb = N * y_c; I_s = 0.18 * 0.00635**3 / 12; s_f = Mb * 0.00635 / 2 / I_s
    t_fileto = N / (0.18 * 0.010)                  # 10 mm epoksi fileto, kayma
    print(f"  Kanatçık kökü (Max-Q, α=5°): N = {N:.0f} N, M = {Mb:.1f} N·m, σ = {s_f/1e6:.1f} MPa (G10 eğilme 400 MPa) -> SF {400e6/s_f:.0f};"
          f" fileto kayma {t_fileto/1e6:.2f} MPa (epoksi 15 MPa) -> SF {15e6/t_fileto:.0f}")
    A_bag = np.pi * 0.0762 * 0.00635
    print(f"  Motor itki bölmesi (1411 mm) epoksi bağ: τ = {F_itki/A_bag/1e6:.2f} MPa (10 MPa) -> SF {10e6/(F_itki/A_bag):.1f} (kritik, ≥2,0)")
    a, r0, nu, t = 0.0381, 0.010, 0.3, 0.00635
    s_b = 3 * F_ANA * (1 + nu) / (2 * np.pi * t**2) * np.log(a / r0) + 3 * F_ANA / (2 * np.pi * t**2)
    print(f"  Bölme plakası (ana açılması {F_ANA:.0f} N): σ = {s_b/1e6:.1f} MPa (G10 300 MPa) -> SF {300e6/s_b:.0f};"
          f" epoksi bağ τ = {F_ANA/A_bag/1e6:.2f} MPa -> SF {10e6/(F_ANA/A_bag):.0f}")
    print(f"  M6 (1/4\") dövme göz cıvatası (çalışma yükü ~2,2 kN): SF {2200/F_ANA:.1f}")
    print(f"  M8 (5/16\") dövme göz cıvatası (çalışma yükü ~4,0 kN): SF {4000/F_ANA:.1f}")
