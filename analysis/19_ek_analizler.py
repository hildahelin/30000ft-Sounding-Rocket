"""
19_ek_analizler.py — Rev. 2 ek analizleri
  (a) PRP-03: Tsiolkovsky ön kestirimi, kayıplar ve gerekli toplam impuls
  (b) PRP-05: Aynı toplam impulsla kısa / nominal / uzun yanma karşılaştırması
  (c) Monte Carlo dağılım analizi (500 uçuş)
"""
import numpy as np, sys, json, importlib.util, falcon_model as fm
import kutle_butcesi_cad as kb
s = importlib.util.spec_from_file_location("cd", "14_cd_hesabi.py"); cd = importlib.util.module_from_spec(s); s.loader.exec_module(cd)
G0 = 9.81
ENG = "data/Cesaroni_8429M2020-P.eng"
d = np.loadtxt(ENG, skiprows=2); T_ENG = np.r_[0, d[:, 0]]; F_ENG = np.r_[0, d[:, 1]]
I_TOT = np.trapezoid(F_ENG, T_ENG); M_P = 4.349; M_MOT = 7.032
M_BODY = kb.toplam()[0]; M0 = M_BODY + M_MOT; MF = M0 - M_P
ISP = I_TOT / (M_P * G0)

def tek_boyut(olcek_I=1.0, olcek_t=1.0, egim=5.0):
    """1B (eğik doğrultu) integrasyon; itki eğrisi zaman/genlik ölçeklenebilir. Kayıpları ayrı toplar."""
    tt = T_ENG * olcek_t; FF = F_ENG * olcek_I / olcek_t; mp = M_P * olcek_I; m0 = M_BODY + (M_MOT - M_P) + mp
    Icum = np.r_[0, np.cumsum(np.diff(tt) * (FF[1:] + FF[:-1]) / 2)]
    cdo = np.loadtxt("data/cd_poweroff_standart.csv", delimiter=","); cdn = np.loadtxt("data/cd_poweron_standart.csv", delimiter=",")
    h, v, t, dt = 1000.0, 0.0, 0.0, 0.001; kg = kd = 0.0; c = np.cos(np.radians(egim))
    while True:
        rho, a, _ = cd.isa(h); T = np.interp(t, tt, FF, right=0); yan = t < tt[-1]
        m = m0 - mp * np.interp(t, tt, Icum) / Icum[-1]
        cdv = np.interp(abs(v) / a, *(cdn if yan else cdo).T)
        D = 0.5 * rho * v * abs(v) * cdv * cd.A_REF
        if yan: kg += G0 * c * dt; kd += D / m * dt
        v += (T - D) / m * dt - G0 * c * dt; h += v * c * dt; t += dt
        if yan: vb, hb = v, h
        if t > tt[-1] + 1 and v <= 0: break
    return dict(apo=h - 1000, vb=vb, hb=hb - 1000, kg=kg, kd=kd, I=Icum[-1])

if __name__ == "__main__":
    bolum = sys.argv[1] if len(sys.argv) > 1 else "ab"
    if "a" in bolum:
        dv = ISP * G0 * np.log(M0 / MF)
        r = tek_boyut()
        print(f"(a) Isp = {I_TOT:.0f}/({M_P}·9,81) = {ISP:.0f} s; m0 = {M0:.3f} kg, mf = {MF:.3f} kg, m0/mf = {M0/MF:.3f}")
        print(f"    Δv_ideal = Isp·g0·ln(m0/mf) = {dv:.0f} m/s")
        print(f"    Kayıplar (1B): yerçekimi {r['kg']:.0f} m/s, sürüklenme {r['kd']:.0f} m/s -> v_b = {dv - r['kg'] - r['kd']:.0f} m/s "
              f"(1B integrasyon {r['vb']:.0f} m/s, RocketPy 712 m/s)")
        print(f"    Sürüklenmesiz süzülme: h_b + v_b²/2g = {r['hb'] + r['vb']**2/(2*G0):.0f} m (gerçek ~9431 m: sürüklenme baskın)")
        v_req = np.sqrt(2 * G0 * 9144)
        print(f"    Sürüklenmesiz, anlık yanma: 9144 m için v = √(2gh) = {v_req:.0f} m/s")
        # gerekli impuls (1B, sürüklenmeli): ölçek tara
        lo, hi = 0.6, 1.2
        for _ in range(18):
            mid = (lo + hi) / 2
            (lo, hi) = (mid, hi) if tek_boyut(olcek_I=mid)["apo"] < 9144 else (lo, mid)
        rr = tek_boyut(olcek_I=hi)
        print(f"    Gerekli toplam impuls (1B, sürüklenme + yerçekimi dahil): {rr['I']:.0f} N·s  (M2020: {I_TOT:.0f} N·s, pay %{(I_TOT/rr['I']-1)*100:.0f})")
    if "b" in bolum:
        print("\n(b) Aynı toplam impuls (8429 N·s), farklı yanma süresi — RocketPy")
        import tempfile, os
        sonuc = []
        for ad, k in (("Kısa yanma (2,8 s)", 2.8 / 4.3), ("Nominal M2020 (4,3 s)", 1.0), ("Uzun yanma (6,5 s)", 6.5 / 4.3)):
            yol = tempfile.mktemp(suffix=".eng")
            with open(yol, "w") as fh:
                fh.write("; ölçeklenmiş\nX 75 893 P 4.349 7.032 CTI\n")
                for ti, Fi in zip(d[:, 0] * k, d[:, 1] / k): fh.write(f"{ti:.4f} {Fi:.2f}\n")
            f = fm.ucus(fm.roket(mot=fm.motor(yol)), terminate_on_apogee=True)
            tt = np.linspace(0, f.apogee_time, 3000); acc = max(np.hypot(f.ax(x), f.az(x)) for x in tt[tt < 4.3 * k + 0.1])
            imp = importlib.util.spec_from_file_location("isi", "18_isinma.py"); isi = importlib.util.module_from_spec(imp); imp.loader.exec_module(isi)
            Ty = isi.isil_gecmis(f, 0.020, 0.00635 / 2, t_son=min(f.apogee_time, 40))[1].max()
            F0 = np.interp(0.3 * k, d[:, 0] * k, d[:, 1] / k)
            sonuc.append((ad, f.apogee - 1000, f.out_of_rail_velocity, f.max_mach_number, f.max_dynamic_pressure / 1e3, acc / G0, Ty))
            print(f"  {ad}: tepe {f.apogee-1000:.0f} m | ray çıkışı {f.out_of_rail_velocity:.1f} m/s | max Mach {f.max_mach_number:.2f} | "
                  f"Max-Q {f.max_dynamic_pressure/1e3:.0f} kPa | max ivme {acc/G0:.1f} g | kanatçık yüzeyi max {Ty:.0f} °C")
            os.remove(yol)
        json.dump(sonuc, open("data/yanma_karsilastirma.json", "w"), ensure_ascii=False)
    if "c" in bolum:
        N = int(sys.argv[2]) if len(sys.argv) > 2 else 500
        rng = np.random.default_rng(42)
        kayit = []
        cdo0 = np.loadtxt("data/cd_poweroff_standart.csv", delimiter=","); cdn0 = np.loadtxt("data/cd_poweron_standart.csv", delimiter=",")
        e0 = fm.ortam(); hh = np.linspace(0, 20000, 81)
        Pt = [(x, e0.pressure(x)) for x in hh]; Tt = [(x, e0.temperature(x)) for x in hh]
        from rocketpy import Environment
        for i in range(N):
            p = dict(dm=rng.normal(0, 0.02), dcg=rng.normal(0, 0.010), dcd=rng.normal(0, 0.05), dI=rng.normal(0, 0.03),
                     egim=rng.normal(85, 0.5), w=rng.uniform(0, 9), wdir=rng.uniform(0, 2 * np.pi))
            env = Environment(latitude=40.0, longitude=33.0, elevation=1000)
            env.set_atmospheric_model(type="custom_atmosphere", pressure=Pt, temperature=Tt,
                wind_u=[(0, p["w"] * np.sin(p["wdir"])), (20000, p["w"] * np.sin(p["wdir"]))],
                wind_v=[(0, p["w"] * np.cos(p["wdir"])), (20000, p["w"] * np.cos(p["wdir"]))])
            yol = f"/tmp/mc_{i%2}.eng"
            with open(yol, "w") as fh:
                fh.write("; MC\nX 75 893 P 4.349 7.032 CTI\n")
                for ti, Fi in zip(d[:, 0], d[:, 1] * (1 + p["dI"])): fh.write(f"{ti:.4f} {Fi:.2f}\n")
            r = fm.roket(kutle=fm.M_GOVDE * (1 + p["dm"]), cg=fm.CG + p["dcg"], mot=fm.motor(yol), cd_carpani=1 + p["dcd"])
            try:
                f = fm.ucus(r, env, egim=p["egim"])
                tt = np.linspace(f.out_of_rail_time, 4.3, 60)
                sm = [f.rocket.stability_margin(f.mach_number(x), x) for x in tt]
                kayit.append(dict(p, apo=f.apogee - 1000, xl=f.x(f.t_final), yl=f.y(f.t_final), smmin=min(sm), smmax=max(sm),
                                  vrail=f.out_of_rail_velocity, vimp=abs(f.impact_velocity)))
            except Exception as e:
                print("hata", i, e)
            if i % 50 == 0: print(i, flush=True)
        json.dump(kayit, open("data/monte_carlo.json", "w"))
        a = np.array([k["apo"] for k in kayit]); smn = np.array([k["smmin"] for k in kayit]); smx = np.array([k["smmax"] for k in kayit])
        print(f"\n(c) Monte Carlo N={len(a)}: tepe ort {a.mean():.0f} m, σ {a.std():.0f} m, min {a.min():.0f}, max {a.max():.0f}; "
              f"9144–9600 içinde %{np.mean((a>=9144)&(a<=9600))*100:.1f}; SM min {smn.min():.2f}, SM<1,5 oranı %{np.mean(smn<1.5)*100:.1f}; "
              f"SM max {smx.max():.2f}, >3,0 oranı %{np.mean(smx>3.0)*100:.1f}")
