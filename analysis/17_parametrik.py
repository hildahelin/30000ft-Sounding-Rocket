"""17_parametrik.py — AER-18 parametrik çalışma, AER-15 maks. Mach'ta SM, AER-17 dinamik stabilite."""
import sys, warnings; warnings.filterwarnings("ignore")
import numpy as np, importlib.util
from rocketpy import Environment, Flight, Rocket, GenericMotor
import kutle_butcesi_cad as kb
s = importlib.util.spec_from_file_location("cd", "14_cd_hesabi.py"); cd = importlib.util.module_from_spec(s); s.loader.exec_module(cd)
env = Environment(latitude=40.0, longitude=33.0, elevation=1000); env.set_atmospheric_model(type="standard_atmosphere")
mot = GenericMotor.load_from_eng_file("data/Cesaroni_8429M2020-P.eng", nozzle_radius=0.024, chamber_radius=0.033,
        chamber_height=0.793, chamber_position=0.4465, center_of_dry_mass_position=0.4465, nozzle_position=0)
M0, cg0, I0, Ir = kb.toplam()
def cdfile(nose_L, name):
    f_new = nose_L / cd.D
    for on, son in ((False, "poweroff"), (True, "poweron")):
        with open(f"/tmp/cd_{son}_{name}.csv", "w") as fh:
            for M in cd.MACH:
                base = cd.cd_toplam(M, 20e-6, on)
                k = cd.cd_burun(M) / 0.04 if M >= 0.8 else 0
                fh.write(f"{M:.3f},{base + k*(1/f_new**2 - 0.04):.4f}\n")
    return name
def run(span=0.066, cr=0.18, nose_L=0.40, dm=0.0, cdn=None):
    sweep = cr - 0.35*cr
    shift = nose_L - 0.40                       # burun uzarsa her şey geriye kayar
    M = M0 + dm; cg = (M0*(cg0 + shift) + dm*(0.24 + shift*0.6))/M
    r = Rocket(radius=cd.R, mass=M, inertia=(I0, I0, Ir),
               power_off_drag=f"/tmp/cd_poweroff_{cdn}.csv" if cdn else "data/cd_poweroff_standart.csv",
               power_on_drag=f"/tmp/cd_poweron_{cdn}.csv" if cdn else "data/cd_poweron_standart.csv",
               center_of_mass_without_motor=cg, coordinate_system_orientation="nose_to_tail")
    r.set_rail_buttons(1.30 + shift, 2.25 + shift, angular_position=60); r.add_motor(mot, position=2.31 + shift)
    r.add_nose(length=nose_L, kind="von karman", position=0)
    r.add_trapezoidal_fins(n=3, root_chord=cr, tip_chord=0.35*cr, span=span, sweep_length=sweep, position=2.30 + shift - cr)
    f = Flight(rocket=r, environment=env, rail_length=6.0, inclination=85, heading=0, terminate_on_apogee=True)
    tg = np.linspace(f.out_of_rail_time, 4.3, 120); sm = [r.stability_margin(f.mach_number(t), t) for t in tg]
    return r, f, min(sm), max(sm)
if __name__ == "__main__":
    r, f, a, b = run()
    tm = f.max_speed_time; Mm = f.mach_number(tm)
    print(f"Nominal: SM ray çıkışı {r.stability_margin(f.mach_number(f.out_of_rail_time), f.out_of_rail_time):.2f}, "
          f"maks. Mach ({Mm:.2f}, t={tm:.2f}) anında SM {r.stability_margin(Mm, tm):.2f}")
    for Mx in (0.3, 1.5, 2.0):
        print(f"  C_Nα toplam (M={Mx}): {r.total_lift_coeff_der(Mx):.2f} /rad, CP {r.cp_position(Mx)*1000:.0f} mm")
    # dinamik: doğal frekans Max-Q anında
    tq = f.max_dynamic_pressure_time; Mq = f.mach_number(tq); q = f.max_dynamic_pressure
    I_t = I0 + M0*(cg0 - r.center_of_mass(tq))**2 + 0  # yaklaşık
    k = q*cd.A_REF*r.total_lift_coeff_der(Mq)*(r.cp_position(Mq) - r.center_of_mass(tq))
    Itot = 1.534 + 2.0   # motor dahil boyuna atalet ~ (motor ~2 kg·m², yaklaşık)
    print(f"  Max-Q: M={Mq:.2f}, doğal frekans ≈ {np.sqrt(k/Itot)/(2*np.pi):.1f} Hz (I ≈ {Itot:.1f} kg·m²)")
    print("\nAER-18 parametrik:")
    for lab, kw in [("açıklık 60", dict(span=0.060)), ("açıklık 66*", {}), ("açıklık 72", dict(span=0.072)),
                    ("kök 160", dict(cr=0.16)), ("kök 200", dict(cr=0.20)),
                    ("burun 4:1", dict(nose_L=0.318, cdn=cdfile(0.318, "n4"), dm=-0.06)),
                    ("burun 6:1", dict(nose_L=0.477, cdn=cdfile(0.477, "n6"), dm=0.06))]:
        r, f, a, b = run(**kw)
        print(f"  {lab:12}: tepe {f.apogee-1000:5.0f} m, SM {a:.2f}–{b:.2f}, maks Mach {f.max_mach_number:.2f}")
