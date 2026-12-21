"""falcon_model.py — Ortak RocketPy modeli (Rev. 2). Diğer analiz betikleri buradan kurar."""
import numpy as np, warnings; warnings.filterwarnings("ignore")
from rocketpy import Environment, Flight, Rocket, GenericMotor
import kutle_butcesi_cad as kb

M_GOVDE, CG, I_L, I_R = kb.toplam()
CDS_DROGUE = 0.317      # Rev. 2: 500 m AGL'de 21 m/s (PAR-01)
CDS_MAIN = 2.568        # Iris Ultra 48", Cd 2,2
FIN = dict(n=3, root_chord=0.180, tip_chord=0.063, span=0.066, sweep_length=0.117, position=2.12)

def ortam(ruzgar=0.0):
    env = Environment(latitude=40.0, longitude=33.0, elevation=1000)
    if ruzgar == 0:
        env.set_atmospheric_model(type="standard_atmosphere")
    else:
        e0 = Environment(latitude=40.0, longitude=33.0, elevation=1000); e0.set_atmospheric_model(type="standard_atmosphere")
        h = np.linspace(0, 20000, 201)
        env.set_atmospheric_model(type="custom_atmosphere",
            pressure=[(x, e0.pressure(x)) for x in h], temperature=[(x, e0.temperature(x)) for x in h],
            wind_u=[(0, -ruzgar), (20000, -ruzgar)], wind_v=[(0, 0), (20000, 0)])
    return env

def motor(eng="data/Cesaroni_8429M2020-P.eng", carp=1.0):
    return GenericMotor.load_from_eng_file(eng, nozzle_radius=0.024, chamber_radius=0.033, chamber_height=0.793,
        chamber_position=0.4465, center_of_dry_mass_position=0.4465, nozzle_position=0)

def roket(cd="standart", fin=None, kutle=None, cg=None, mot=None, ana=True, drogue_cds=CDS_DROGUE,
          cd_carpani=1.0, nose_L=0.400):
    fin = dict(FIN, **(fin or {}))
    pa, pn = f"data/cd_poweroff_{cd}.csv", f"data/cd_poweron_{cd}.csv"
    if cd_carpani != 1.0:
        pa = [(m, c * cd_carpani) for m, c in np.loadtxt(pa, delimiter=",")]
        pn = [(m, c * cd_carpani) for m, c in np.loadtxt(pn, delimiter=",")]
    r = Rocket(radius=0.0795 / 2, mass=kutle or M_GOVDE, inertia=(I_L, I_L, I_R), power_off_drag=pa, power_on_drag=pn,
               center_of_mass_without_motor=cg or CG, coordinate_system_orientation="nose_to_tail")
    r.set_rail_buttons(1.30, 2.25, angular_position=60)
    r.add_motor(mot or motor(), position=2.31)
    r.add_nose(length=nose_L, kind="von karman", position=0)
    r.add_trapezoidal_fins(**fin)
    r.add_parachute("drogue", cd_s=drogue_cds, trigger="apogee", sampling_rate=105, lag=1.5)
    if ana:
        r.add_parachute("main", cd_s=CDS_MAIN, trigger=500, sampling_rate=105, lag=1.5)
    return r

def ucus(r, env=None, egim=85, terminate_on_apogee=False):
    return Flight(rocket=r, environment=env or ortam(), rail_length=6.0, inclination=egim, heading=0,
                  terminate_on_apogee=terminate_on_apogee)
