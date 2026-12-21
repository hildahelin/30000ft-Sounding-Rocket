"""23_rev2_sekiller.py — Rev. 2 rapor şekilleri."""
import json, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import falcon_model as fm
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.alpha": .25})
BL, OR, GR, INK = "#2F6FB0", "#C2541C", "#6B7280", "#1F2A37"
# 1) Isınma
z = np.load("data/isinma.npz"); t = z["t"]
fig, ax = plt.subplots(1, 2, figsize=(12, 4.2), dpi=180)
ax[0].axhspan(120, 140, color="#F7E4D6", label="G10 epoksi Tg (120–140 °C)")
ax[0].plot(t, z["Taw"], color=GR, ls="--", lw=1.5, label="Adyabatik duvar (üst sınır)")
ax[0].plot(t, z["Ty"], color=OR, lw=2.2, label="Kanatçık yüzeyi (ön kenardan 20 mm)")
ax[0].plot(t, z["To"], color=OR, lw=1.5, ls=":", label="Kanatçık kesit ortalaması")
ax[0].plot(t, z["Ty_g"], color=BL, lw=2.0, label="Gövde yüzeyi (x = 0,45 m)")
ax[0].set_xlim(0, 30); ax[0].set_xlabel("Zaman (s)"); ax[0].set_ylabel("Sıcaklık (°C)"); ax[0].legend(fontsize=8.5, loc="upper right")
ax[0].set_title("Aerodinamik ısınma", fontsize=12)
tt = z["tt"]; m = tt > 1
ax[1].axhline(1.5, color=GR, ls="--", lw=1.2); ax[1].text(11.8, 1.53, "en az 1,5", ha="right", fontsize=9, color=GR)
ax[1].plot(tt[m], z["oran0"][m], color=BL, lw=2, label="Oda sıcaklığında G")
ax[1].plot(tt[m], z["oranW"][m], color=OR, lw=2, label="Isınmış dış katmanlarla etkin G")
ax[1].set_ylim(1.2, 4); ax[1].set_xlim(1, 12); ax[1].set_xlabel("Zaman (s)"); ax[1].set_ylabel("Flutter hızı / uçuş hızı")
ax[1].legend(fontsize=9); ax[1].set_title("Flutter oranı", fontsize=12)
fig.tight_layout(); fig.savefig("rapor_sekil/sekil_rev2_isinma.png"); plt.close()
# 2) Cd RocketPy vs OpenRocket + SM
d = json.load(open("data/openrocket_ROUNDED.json")); Mo = np.array(d["M"]); cdo = np.array(d["cd"]); to = np.array(d["t"])
off = np.loadtxt("data/cd_poweroff_standart.csv", delimiter=","); on = np.loadtxt("data/cd_poweron_standart.csv", delimiter=",")
fig, ax = plt.subplots(1, 2, figsize=(12, 4.2), dpi=180)
ax[0].plot(off[:, 0], off[:, 1], color=BL, lw=2.2, label="Bu çalışma, motor kapalı")
ax[0].plot(on[:, 0], on[:, 1], color=BL, lw=1.6, ls="--", label="Bu çalışma, motor çalışırken")
k = to > 4.4
ax[0].plot(Mo[k], cdo[k], color=OR, lw=2.2, label="OpenRocket 23.09")
ax[0].set_xlim(0.2, 2.3); ax[0].set_ylim(0.4, 0.75); ax[0].set_xlabel("Mach"); ax[0].set_ylabel("Cd"); ax[0].legend(fontsize=9)
ax[0].set_title("Cd – Mach çapraz doğrulama", fontsize=12)
f = fm.ucus(fm.roket(), terminate_on_apogee=True); r = f.rocket
km = (to > 0.5) & (to < 4.3); cg = np.array([r.center_of_mass(x) for x in to[km]])
cp_or = np.array(d["cp"])[km]; sm_or = (cp_or - cg) / 0.0795
sm_rp = np.array([r.stability_margin(Mi, x) for Mi, x in zip(Mo[km], to[km])])
ax[1].axhspan(1.5, 3.0, color="#E7F3EA"); ax[1].plot(Mo[km], sm_rp, color=BL, lw=2.2, label="RocketPy (Barrowman)")
ax[1].plot(Mo[km], sm_or, color=OR, lw=2.2, label="OpenRocket CP, aynı CG")
ax[1].set_xlabel("Mach (güçlü faz)"); ax[1].set_ylabel("Statik marj (kalibre)"); ax[1].legend(fontsize=9)
ax[1].set_title("Statik marj: iki model", fontsize=12)
fig.tight_layout(); fig.savefig("rapor_sekil/sekil_rev2_openrocket.png"); plt.close()
print(f"SM OR-CP: {sm_or.min():.2f}–{sm_or.max():.2f}; RP: {sm_rp.min():.2f}–{sm_rp.max():.2f}")
# 3) Monte Carlo
k = json.load(open("data/monte_carlo.json")); a = np.array([x["apo"] for x in k])
xl = np.array([x["xl"] for x in k]); yl = np.array([x["yl"] for x in k])
fig, ax = plt.subplots(1, 2, figsize=(12, 4.2), dpi=180)
ax[0].axvspan(9144, 9600, color="#E7F3EA", label="Hedef bandı")
ax[0].hist(a, bins=30, color=BL, alpha=.85, edgecolor="white"); ax[0].axvline(9431, color=OR, lw=2, label="Nominal 9431 m")
ax[0].set_xlabel("Tepe noktası (m AGL)"); ax[0].set_ylabel("Uçuş sayısı"); ax[0].legend(fontsize=9)
ax[0].set_title(f"Monte Carlo, {len(a)} uçuş: ort {a.mean():.0f} m, σ {a.std():.0f} m", fontsize=12)
ax[1].scatter(xl / 1000, yl / 1000, s=8, color=BL, alpha=.6); ax[1].plot(0, 0, "^", color=INK, ms=10, label="Fırlatma")
th = np.linspace(0, 2 * np.pi, 200); R95 = np.percentile(np.hypot(xl, yl), 95) / 1000
ax[1].plot(R95 * np.cos(th), R95 * np.sin(th), color=OR, lw=1.5, ls="--", label=f"%95 yarıçapı {R95:.1f} km".replace(".", ","))
ax[1].set_aspect("equal"); ax[1].set_xlabel("Doğu (km)"); ax[1].set_ylabel("Kuzey (km)"); ax[1].legend(fontsize=9, loc="lower right")
ax[1].set_title("İniş noktaları (rüzgâr 0–9 m/s, rastgele yön)", fontsize=12)
fig.tight_layout(); fig.savefig("rapor_sekil/sekil_rev2_montecarlo.png"); plt.close()
