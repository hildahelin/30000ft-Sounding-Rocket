"""16_analitik_dogrulama.py — SIM-10: Barrowman CP ve 1B irtifa el hesabı ile RocketPy karşılaştırması."""
import numpy as np, importlib.util
import kutle_butcesi_cad as kb
s = importlib.util.spec_from_file_location("cd", "14_cd_hesabi.py"); cd = importlib.util.module_from_spec(s); s.loader.exec_module(cd)
D = 0.0795; R = D/2; L_N = 0.4
# --- Barrowman CP (M→0) ---
x = np.linspace(0, L_N, 4001); r = cd.vk_r(x); V = np.trapezoid(np.pi*r**2, x)
X_n = L_N - V/(np.pi*R**2); CN_n = 2.0
cr, ct, sp, N, x_f = 0.180, 0.063, 0.066, 3, 2.120
x_t = cr - ct                                   # ön kenar süpürme boyu
l_m = np.sqrt(sp**2 + (x_t + ct/2 - cr/2)**2)   # orta kord çizgisi uzunluğu
CN_f = (1 + R/(sp + R)) * 4*N*(sp/D)**2 / (1 + np.sqrt(1 + (2*l_m/(cr + ct))**2))
X_f = x_f + x_t*(cr + 2*ct)/(3*(cr + ct)) + (cr + ct - cr*ct/(cr + ct))/6
X_cp = (CN_n*X_n + CN_f*X_f)/(CN_n + CN_f)
print(f"Barrowman: burun CNα {CN_n:.2f} @ {X_n*1000:.0f} mm, kanatçık CNα {CN_f:.2f} @ {X_f*1000:.0f} mm -> CP {X_cp*1000:.0f} mm")
# --- 1B irtifa (dikey, ISA, sertifika itki eğrisi, hesaplanan Cd) ---
d = np.loadtxt("data/Cesaroni_8429M2020-P.eng", skiprows=2); tt = np.r_[0, d[:,0]]; FF = np.r_[0, d[:,1]]
I_cum = np.r_[0, np.cumsum(np.diff(tt)*(FF[1:]+FF[:-1])/2)]; I_tot = I_cum[-1]
cdo = np.loadtxt("data/cd_poweroff_standart.csv", delimiter=","); cdn = np.loadtxt("data/cd_poweron_standart.csv", delimiter=",")
M_body = kb.toplam()[0]; m_p = 4.349; m0 = M_body + 7.032
h, v, t, dt = 1000.0, 0.0, 0.0, 0.002
while True:
    rho, a, _ = cd.isa(h); T = np.interp(t, tt, FF, right=0); burn = t < tt[-1]
    m = m0 - m_p*np.interp(t, tt, I_cum)/I_tot
    c = np.interp(abs(v)/a, *(cdn if burn else cdo).T)
    acc = (T*np.cos(np.radians(5)) - 0.5*rho*v*abs(v)*c*cd.A_REF)/m - 9.81
    v += acc*dt; h += v*dt*np.cos(np.radians(5)) if False else v*dt; t += dt
    if t > 5 and v <= 0: break
print(f"1B el hesabı tepe noktası: {h-1000:.0f} m AGL (t={t:.1f} s)")
