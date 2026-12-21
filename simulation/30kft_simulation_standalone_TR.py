#!/usr/bin/env python
# coding: utf-8
# Tek başına çalışır: motor ve Cd verileri dosyanın içine gömülüdür.
#   pip install rocketpy pandas matplotlib
#   python HelinUlugturken_30kft_Simulasyon.py

# # FALCON 30.000 ft Sondaj Roketi — RocketPy Simülasyonu
# 
# Bu dosya şartnamenin 10. bölümündeki simülasyon isterlerine karşılık gelir (SIM-01, SIM-08, SIM-09).
# 
# - **Gövde:** 75 mm minimum çaplı, Ø79,5 mm dış çap, toplam boy 2300 mm
# - **Motor:** Cesaroni Pro75 8429M2020-P (M sınıfı, Imax yakıt)
# - **Kurtarma:** çift olaylı; haç tipi drogue tepe noktasında, Iris Ultra 48" ana paraşüt 500 m AGL'de açılır
# 
# - **Kütle:** SOLIDWORKS montajından ölçülen 3,3496 kg + çizilmeyen kalemler (paraşüt, aviyonik vb., tahminlere %10 marj) = **4,856 kg** (motorsuz), CG burun ucundan 1,031 m. Bu değerler mass override ile girilmiştir (SIM-03).
# - **İtki eğrisi:** ThrustCurve.org, Cesaroni 8429M2020-P sertifika verisi (RASP .eng)
# - **Sürüklenme (Cd) eğrileri:** bileşen bazlı hesap (`14_cd_hesabi.py`, OpenRocket/Barrowman yöntemi), yüzey pürüzlülüğü 20 µm (zımparalı + boyalı), kanatçık kenarları bevelli.

# In[1]:


import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)
from importlib.metadata import version
from rocketpy import Environment, Flight, Rocket, GenericMotor
print("RocketPy sürümü:", version("rocketpy"))

# --- Gömülü veriler: motor itki eğrisi ve Cd–Mach tabloları (14_cd_hesabi.py çıktısı) ---
# Bu dosya tek başına çalışsın diye veriler burada; ilk çalıştırmada data/ klasörüne yazılır.
import os
_VERI = {
    'Cesaroni_8429M2020-P.eng': '; Pro-75-6G IMax Plugged\n8429-M2020-IM-P 75 757 P 4.349 7.0318 CTI\n   0.023 2070.111\n   0.036 1929.889\n   0.053 2147.601\n   0.073 2369.004\n   0.089 2505.535\n   0.136 2649.446\n   0.182 2627.306\n   0.262 2608.856\n   0.364 2616.236\n   0.566 2623.616\n   1.387 2575.646\n   1.639 2538.745\n   1.986 2450.185\n   2.198 2394.834\n   2.457 2295.203\n   2.708 2206.642\n   2.831 2162.362\n   2.933 2088.561\n   3.036 1988.93\n   3.109 1800.738\n   3.175 1594.096\n   3.307 1335.793\n   3.45 1014.76\n   3.589 708.487\n   3.698 601.476\n   3.814 461.255\n   3.996 339.483\n   4.115 202.952\n   4.201 88.561\n   4.301 0.0',
    'cd_poweroff_standart.csv': '0.000,0.8848\n0.100,0.6120\n0.200,0.5726\n0.300,0.5766\n0.400,0.5824\n0.500,0.5899\n0.600,0.5994\n0.700,0.6110\n0.800,0.6249\n0.825,0.6293\n0.850,0.6351\n0.875,0.6424\n0.900,0.6510\n0.925,0.6610\n0.950,0.6724\n0.975,0.6852\n1.000,0.6994\n1.025,0.6954\n1.050,0.6911\n1.075,0.6857\n1.100,0.6790\n1.125,0.6707\n1.150,0.6610\n1.175,0.6503\n1.200,0.6391\n1.225,0.6327\n1.250,0.6264\n1.275,0.6204\n1.300,0.6145\n1.400,0.5930\n1.500,0.5743\n1.600,0.5561\n1.700,0.5412\n1.800,0.5308\n1.900,0.5146\n2.000,0.4943\n2.100,0.4778\n2.200,0.4636\n2.300,0.4502\n2.400,0.4376\n2.500,0.4256\n2.600,0.4143\n2.700,0.4036\n2.800,0.3953\n2.900,0.3876\n3.000,0.3804\n',
    'cd_poweroff_kaba.csv': '0.000,0.8848\n0.100,0.7699\n0.200,0.7712\n0.300,0.7734\n0.400,0.7768\n0.500,0.7813\n0.600,0.7872\n0.700,0.7948\n0.800,0.8042\n0.825,0.8075\n0.850,0.8121\n0.875,0.8181\n0.900,0.8255\n0.925,0.8343\n0.950,0.8444\n0.975,0.8560\n1.000,0.8689\n1.025,0.8636\n1.050,0.8579\n1.075,0.8513\n1.100,0.8432\n1.125,0.8336\n1.150,0.8226\n1.175,0.8105\n1.200,0.7979\n1.225,0.7901\n1.250,0.7825\n1.275,0.7751\n1.300,0.7679\n1.400,0.7408\n1.500,0.7166\n1.600,0.6930\n1.700,0.6727\n1.800,0.6571\n1.900,0.6359\n2.000,0.6106\n2.100,0.5893\n2.200,0.5705\n2.300,0.5527\n2.400,0.5358\n2.500,0.5197\n2.600,0.5045\n2.700,0.4901\n2.800,0.4764\n2.900,0.4634\n3.000,0.4511\n',
    'cd_poweroff_boya60.csv': '0.000,0.8848\n0.100,0.6691\n0.200,0.6709\n0.300,0.6741\n0.400,0.6786\n0.500,0.6847\n0.600,0.6924\n0.700,0.7020\n0.800,0.7136\n0.825,0.7175\n0.850,0.7228\n0.875,0.7294\n0.900,0.7374\n0.925,0.7468\n0.950,0.7576\n0.975,0.7698\n1.000,0.7833\n1.025,0.7787\n1.050,0.7737\n1.075,0.7677\n1.100,0.7603\n1.125,0.7514\n1.150,0.7410\n1.175,0.7296\n1.200,0.7178\n1.225,0.7106\n1.250,0.7037\n1.275,0.6970\n1.300,0.6905\n1.400,0.6662\n1.500,0.6448\n1.600,0.6239\n1.700,0.6063\n1.800,0.5934\n1.900,0.5747\n2.000,0.5519\n2.100,0.5330\n2.200,0.5165\n2.300,0.5010\n2.400,0.4862\n2.500,0.4722\n2.600,0.4590\n2.700,0.4464\n2.800,0.4345\n2.900,0.4232\n3.000,0.4125\n',
    'cd_poweroff_parlak.csv': '0.000,0.8848\n0.100,0.6120\n0.200,0.5637\n0.300,0.5434\n0.400,0.5347\n0.500,0.5331\n0.600,0.5368\n0.700,0.5449\n0.800,0.5567\n0.825,0.5609\n0.850,0.5665\n0.875,0.5735\n0.900,0.5820\n0.925,0.5920\n0.950,0.6034\n0.975,0.6162\n1.000,0.6371\n1.025,0.6337\n1.050,0.6299\n1.075,0.6251\n1.100,0.6191\n1.125,0.6115\n1.150,0.6025\n1.175,0.5925\n1.200,0.5821\n1.225,0.5765\n1.250,0.5711\n1.275,0.5659\n1.300,0.5609\n1.400,0.5431\n1.500,0.5283\n1.600,0.5141\n1.700,0.5032\n1.800,0.4969\n1.900,0.4847\n2.000,0.4682\n2.100,0.4554\n2.200,0.4448\n2.300,0.4348\n2.400,0.4254\n2.500,0.4165\n2.600,0.4080\n2.700,0.4000\n2.800,0.3924\n2.900,0.3851\n3.000,0.3782\n',
    'cd_poweron_standart.csv': '0.000,0.8411\n0.100,0.5678\n0.200,0.5270\n0.300,0.5286\n0.400,0.5311\n0.500,0.5343\n0.600,0.5386\n0.700,0.5441\n0.800,0.5508\n0.825,0.5533\n0.850,0.5571\n0.875,0.5623\n0.900,0.5688\n0.925,0.5767\n0.950,0.5859\n0.975,0.5964\n1.000,0.6083\n1.025,0.6065\n1.050,0.6043\n1.075,0.6010\n1.100,0.5962\n1.125,0.5897\n1.150,0.5818\n1.175,0.5727\n1.200,0.5632\n1.225,0.5583\n1.250,0.5535\n1.275,0.5489\n1.300,0.5444\n1.400,0.5279\n1.500,0.5135\n1.600,0.4992\n1.700,0.4876\n1.800,0.4802\n1.900,0.4667\n2.000,0.4488\n2.100,0.4344\n2.200,0.4222\n2.300,0.4106\n2.400,0.3996\n2.500,0.3892\n2.600,0.3793\n2.700,0.3699\n2.800,0.3627\n2.900,0.3562\n3.000,0.3500\n',
    'cd_poweron_kaba.csv': '0.000,0.8411\n0.100,0.7257\n0.200,0.7255\n0.300,0.7254\n0.400,0.7254\n0.500,0.7257\n0.600,0.7264\n0.700,0.7278\n0.800,0.7301\n0.825,0.7315\n0.850,0.7341\n0.875,0.7381\n0.900,0.7434\n0.925,0.7500\n0.950,0.7579\n0.975,0.7672\n1.000,0.7778\n1.025,0.7747\n1.050,0.7711\n1.075,0.7665\n1.100,0.7604\n1.125,0.7526\n1.150,0.7433\n1.175,0.7329\n1.200,0.7220\n1.225,0.7157\n1.250,0.7096\n1.275,0.7036\n1.300,0.6978\n1.400,0.6757\n1.500,0.6559\n1.600,0.6361\n1.700,0.6191\n1.800,0.6065\n1.900,0.5879\n2.000,0.5650\n2.100,0.5459\n2.200,0.5291\n2.300,0.5131\n2.400,0.4978\n2.500,0.4833\n2.600,0.4695\n2.700,0.4563\n2.800,0.4439\n2.900,0.4320\n3.000,0.4207\n',
    'cd_poweron_boya60.csv': '0.000,0.8411\n0.100,0.6249\n0.200,0.6253\n0.300,0.6261\n0.400,0.6273\n0.500,0.6291\n0.600,0.6316\n0.700,0.6351\n0.800,0.6396\n0.825,0.6415\n0.850,0.6448\n0.875,0.6494\n0.900,0.6553\n0.925,0.6625\n0.950,0.6711\n0.975,0.6810\n1.000,0.6922\n1.025,0.6898\n1.050,0.6869\n1.075,0.6829\n1.100,0.6775\n1.125,0.6704\n1.150,0.6618\n1.175,0.6521\n1.200,0.6418\n1.225,0.6362\n1.250,0.6308\n1.275,0.6255\n1.300,0.6204\n1.400,0.6011\n1.500,0.5840\n1.600,0.5669\n1.700,0.5527\n1.800,0.5427\n1.900,0.5267\n2.000,0.5063\n2.100,0.4896\n2.200,0.4751\n2.300,0.4613\n2.400,0.4482\n2.500,0.4358\n2.600,0.4239\n2.700,0.4127\n2.800,0.4020\n2.900,0.3918\n3.000,0.3822\n',
    'cd_poweron_parlak.csv': '0.000,0.8411\n0.100,0.5678\n0.200,0.5181\n0.300,0.4954\n0.400,0.4834\n0.500,0.4775\n0.600,0.4760\n0.700,0.4779\n0.800,0.4827\n0.825,0.4849\n0.850,0.4885\n0.875,0.4935\n0.900,0.4999\n0.925,0.5077\n0.950,0.5168\n0.975,0.5274\n1.000,0.5460\n1.025,0.5448\n1.050,0.5431\n1.075,0.5404\n1.100,0.5362\n1.125,0.5305\n1.150,0.5233\n1.175,0.5150\n1.200,0.5062\n1.225,0.5021\n1.250,0.4982\n1.275,0.4944\n1.300,0.4908\n1.400,0.4780\n1.500,0.4675\n1.600,0.4572\n1.700,0.4496\n1.800,0.4463\n1.900,0.4367\n2.000,0.4226\n2.100,0.4120\n2.200,0.4033\n2.300,0.3952\n2.400,0.3874\n2.500,0.3800\n2.600,0.3730\n2.700,0.3663\n2.800,0.3598\n2.900,0.3537\n3.000,0.3478\n',
}
os.makedirs("data", exist_ok=True)
for _ad, _icerik in _VERI.items():
    with open(os.path.join("data", _ad), "w") as _f:
        _f.write(_icerik)


# ## 1. Fırlatma ortamı
# 
# Fırlatma alanı deniz seviyesinden 1000 m yüksekte; atmosfer olarak Uluslararası Standart Atmosfer (ISA) kullanılıyor (GEN-08).

# In[2]:


env = Environment(latitude=40.0, longitude=33.0, elevation=1000)
env.set_atmospheric_model(type="standard_atmosphere")


# ## 2. Motor
# 
# Cesaroni Pro75 8429M2020-P: toplam kütle 7,032 kg, yakıt 4,349 kg, toplam itki 8429 N·s, yanma süresi 4,3 s, boy 893 mm (Pro75-6G kovan).

# In[3]:


M2020 = GenericMotor.load_from_eng_file(
    "data/Cesaroni_8429M2020-P.eng",
    nozzle_radius=0.024,
    chamber_radius=0.033,
    chamber_height=0.793,
    chamber_position=0.4465,
    center_of_dry_mass_position=0.4465,
    nozzle_position=0,
)
M2020.plots.thrust()


# ## 3. Roket
# 
# Konumlar burun ucundan arkaya doğru ölçülür (`nose_to_tail`). Kütle ve ağırlık merkezi motorsuz roket içindir.

# In[4]:


def roket_kur(ana_parasut=True, cd="standart"):
    r = Rocket(
        radius=0.0795 / 2,
        mass=4.8556,
        inertia=(1.534, 1.534, 0.00534),
        power_off_drag=f"data/cd_poweroff_{cd}.csv",
        power_on_drag=f"data/cd_poweron_{cd}.csv",
        center_of_mass_without_motor=1.0307,
        coordinate_system_orientation="nose_to_tail",
    )
    r.set_rail_buttons(upper_button_position=1.30, lower_button_position=2.25, angular_position=60)
    r.add_motor(M2020, position=2.31)
    r.add_nose(length=0.400, kind="von karman", position=0)
    r.add_trapezoidal_fins(n=3, root_chord=0.180, tip_chord=0.063, span=0.066,
                           sweep_length=0.117, position=2.12, cant_angle=0)
    r.add_parachute("drogue", cd_s=0.317, trigger="apogee", sampling_rate=105, lag=1.5)
    if ana_parasut:
        r.add_parachute("main", cd_s=2.568, trigger=500, sampling_rate=105, lag=1.5)
    return r

falcon = roket_kur()
falcon.draw()


# ## 4. Nominal uçuş (rüzgârsız)
# 
# Ray 6 m uzunluğunda, düşeyden 5° eğik (GEN-05).

# In[5]:


ucus = Flight(rocket=falcon, environment=env, rail_length=6.0, inclination=85, heading=0)


# ## 5. Simülasyon çıktıları (SIM-09)

# In[6]:


t = np.linspace(0, ucus.apogee_time, 600)
tg = np.linspace(0.05, 4.3, 300)   # motor yanarken (stabilite, CP, CG)

def grafik(ax, x, y, xl, yl, baslik):
    ax.plot(x, y, lw=2); ax.set_xlabel(xl); ax.set_ylabel(yl); ax.set_title(baslik); ax.grid(alpha=.3)

fig, ax = plt.subplots(1, 3, figsize=(15, 4))
grafik(ax[0], t, ucus.altitude(t), "Zaman (s)", "İrtifa AGL (m)", "İrtifa – zaman")
grafik(ax[1], t, ucus.speed(t), "Zaman (s)", "Hız (m/s)", "Hız – zaman")
grafik(ax[2], t, ucus.acceleration(t), "Zaman (s)", "İvme (m/s²)", "İvme – zaman")
plt.tight_layout(); plt.show()

fig, ax = plt.subplots(1, 2, figsize=(12, 4))
grafik(ax[0], t, ucus.mach_number(t), "Zaman (s)", "Mach", "Mach – zaman")
grafik(ax[1], t, ucus.dynamic_pressure(t) / 1000, "Zaman (s)", "Dinamik basınç (kPa)", "Dinamik basınç – zaman")
plt.tight_layout(); plt.show()


# In[7]:


mach_g = ucus.mach_number(tg)
sm = np.array([falcon.stability_margin(m, ti) for m, ti in zip(mach_g, tg)])
cp = np.array([falcon.cp_position(m) for m in mach_g])
cg = np.array([falcon.center_of_mass(ti) for ti in tg])

fig, ax = plt.subplots(1, 3, figsize=(15, 4))
grafik(ax[0], tg, sm, "Zaman (s)", "Statik marj (kalibre)", "Statik marj – zaman")
grafik(ax[1], mach_g, sm, "Mach", "Statik marj (kalibre)", "Statik marj – Mach")
for a in ax[:2]:
    a.axhspan(1.5, 3.0, color="green", alpha=.1, label="İzin verilen aralık (AER-15)"); a.legend()
ax[2].plot(tg, cp, lw=2, label="CP"); ax[2].plot(tg, cg, lw=2, label="CG")
ax[2].set_xlabel("Zaman (s)"); ax[2].set_ylabel("Burun ucundan konum (m)")
ax[2].set_title("CP ve CG – zaman"); ax[2].legend(); ax[2].grid(alpha=.3)
plt.tight_layout(); plt.show()

m = np.linspace(0, 3, 300)
plt.figure(figsize=(6, 4))
plt.plot(m, falcon.power_off_drag(m), lw=2, label="Motor kapalı")
plt.plot(m, falcon.power_on_drag(m), lw=2, label="Motor çalışırken")
plt.xlabel("Mach"); plt.ylabel("Cd"); plt.title("Cd – Mach"); plt.legend(); plt.grid(alpha=.3); plt.show()


# ### İster kontrolü

# In[8]:


i = (tg > ucus.out_of_rail_time)
tablo = pd.DataFrame([
    ["GEN-01", "Tepe noktası (m AGL)", "9144 – 9600", f"{ucus.apogee - env.elevation:.0f}"],
    ["GEN-06", "Ray çıkış hızı (m/s)", "≥ 30", f"{ucus.out_of_rail_velocity:.1f}"],
    ["AER-15", "Statik marj, ray çıkışından sonra (kalibre)", "1,5 – 3,0", f"{sm[i].min():.2f} – {sm[i].max():.2f}"],
    ["—", "Maksimum Mach", "—", f"{ucus.max_mach_number:.2f}"],
    ["—", "Maksimum dinamik basınç (kPa)", "—", f"{ucus.max_dynamic_pressure / 1000:.0f}"],
], columns=["İster", "Büyüklük", "Hedef", "Sonuç"])
print("\n=== İster karşılaştırması ===")
print(tablo.to_string(index=False))


# ### Yüzey pürüzlülüğü duyarlılığı (SIM-04, SIM-05, SIM-06)
# 
# Eşdeğer kum tanesi pürüzlülüğü k_s, OpenRocket yüzey sınıflarından alınmıştır (Niskanen, 2009). Her senaryo için Cd eğrisi
# `14_cd_hesabi.py` ile ayrı hesaplanmış ve uçuş tekrar simüle edilmiştir.

# In[9]:


senaryolar = [("Kaba (boyasız cam elyaf)", 150, "kaba"), ("Normal boya", 60, "boya60"),
              ("Standart (zımparalı + boyalı) — tasarım", 20, "standart"), ("Parlatılmış", 2, "parlak")]
satirlar = []
m = np.linspace(0, 3, 300)
plt.figure(figsize=(7, 4))
for ad, ks, dosya in senaryolar:
    r = roket_kur(cd=dosya)
    f = Flight(rocket=r, environment=env, rail_length=6.0, inclination=85, heading=0, terminate_on_apogee=True)
    satirlar.append([ad, ks, f"{r.power_off_drag(0.5):.3f}", f"{f.apogee - env.elevation:.0f}"])
    plt.plot(m, r.power_off_drag(m), lw=2, label=f"{ad} ({ks} µm)")
plt.xlabel("Mach"); plt.ylabel("Cd (motor kapalı)"); plt.title("Pürüzlülüğe göre Cd – Mach")
plt.legend(fontsize=8); plt.grid(alpha=.3); plt.show()
print("\n=== Yüzey pürüzlülüğü ===")
print(pd.DataFrame(satirlar, columns=["Yüzey", "k_s (µm)", "Cd (M 0,5)", "Tepe noktası (m)"]).to_string(index=False))


# Tepe noktası hedefi (9144 m) yalnızca zımparalı ve boyalı yüzeyle (≤ 20 µm) sağlanır; bu nedenle yüzey kalitesi bir üretim
# isteridir (MEC-04).

# ## 6. Rüzgâr senaryoları (GEN-05, PAR-13)
# 
# Rüzgâr 0, 3, 6 ve 9 m/s, her irtifada sabit ve doğudan batıya doğru esiyor kabul edildi. Roket rüzgâra karşı (doğuya) fırlatılıyor.

# In[10]:


# Basınç ve sıcaklık ISA'dan alınır, üzerine sabit rüzgâr eklenir
h = np.linspace(0, 30000, 301)
P = [(x, env.pressure(x)) for x in h]
T = [(x, env.temperature(x)) for x in h]

sonuc, inis = [], {}
for w in [0, 3, 6, 9]:
    e = Environment(latitude=40.0, longitude=33.0, elevation=1000)
    e.set_atmospheric_model(type="custom_atmosphere", pressure=P, temperature=T,
                            wind_u=[(0, -w), (30000, -w)], wind_v=[(0, 0), (30000, 0)])
    f = Flight(rocket=falcon, environment=e, rail_length=6.0, inclination=85, heading=90)
    inis[w] = (f.x_impact, f.y_impact)
    sonuc.append([w, f"{f.apogee - 1000:.0f}", f"{f.out_of_rail_velocity:.1f}",
                  f"{np.hypot(f.x_impact, f.y_impact):.0f}", f"{abs(f.impact_velocity):.1f}"])
print("\n=== Rüzgâr senaryoları ===")
print(pd.DataFrame(sonuc, columns=["Rüzgâr (m/s)", "Tepe noktası (m)", "Ray çıkış hızı (m/s)",
                             "Sürüklenme (m)", "İniş hızı (m/s)"]).to_string(index=False))


# In[11]:


plt.figure(figsize=(6, 6))
plt.scatter(0, 0, marker="^", s=120, c="k", label="Fırlatma noktası")
for w, (x, y) in inis.items():
    plt.scatter(x, y, s=80, label=f"{w} m/s")
plt.xlabel("Doğu (m)"); plt.ylabel("Kuzey (m)"); plt.title("İniş noktaları")
plt.axis("equal"); plt.grid(alpha=.3); plt.legend(); plt.show()


# Rüzgâr arttıkça roket rüzgâra doğru döndüğü için tepe noktası düşüyor; en kötü durumda (9 m/s) bile 9144 m alt sınırının üzerinde kalıyor.

# ## 7. Ana paraşütün açılmaması (SIM-08)
# 
# Rüzgârsız durumda roket yalnızca drogue paraşütüyle iniyor.

# In[12]:


ucus_drogue = Flight(rocket=roket_kur(ana_parasut=False), environment=env,
                     rail_length=6.0, inclination=85, heading=0)
print("\n=== Ana paraşüt arıza senaryosu ===")
print(pd.DataFrame([
    ["Normal (iki paraşüt)", f"{abs(ucus.impact_velocity):.1f}", f"{ucus.t_final:.0f}"],
    ["Ana paraşüt açılmadı", f"{abs(ucus_drogue.impact_velocity):.1f}", f"{ucus_drogue.t_final:.0f}"],
], columns=["Senaryo", "İniş hızı (m/s)", "Toplam uçuş süresi (s)"]).to_string(index=False))


# Roket tek kademeli olduğu için kademe ayrılmasıyla ilgili senaryolar (sustainer ateşlenmemesi, booster kurtarma) bu tasarımda yoktur.
