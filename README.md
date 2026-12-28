# 30,000 ft Sounding Rocket – Design & Flight Simulation

Conceptual design of a single-stage, M-class sounding rocket with dual-deployment recovery, targeting an apogee of 9,144–9,600 m (about 30,000 ft). Completed as a design assignment for **FALCON Rocket Team** (Marmara University).

I modeled the rocket and its fin alignment fixture in **SOLIDWORKS** and simulated the flight in **RocketPy** (Python).

| Role | Team | Tools | Status |
|---|---|---|---|
| Mechanical design, individual assignment | FALCON Rocket Team | SOLIDWORKS, Python, RocketPy | Design and simulation complete, not built or flown |

![Full assembly, side view](images/assembly-side.jpg)
![Exploded view](images/exploded-view.jpg)

*Full assembly (2.30 m) · exploded view*

## Results

All figures come from simulation.

| Quantity | Target | Result |
|---|---|---|
| Apogee, no wind (AGL) | 9,144 – 9,600 m | **9,431 m** |
| Apogee in 9 m/s wind | 9,144 – 9,600 m | **9,266 m** |
| Rail exit speed | ≥ 30 m/s | **45.9 m/s** |
| Static margin, while the motor burns | 1.5 – 3.0 calibers | **1.55 – 2.95** |
| Maximum Mach | – | **2.16** |
| Landing speed | – | **7.2 m/s** |

![Altitude, speed and acceleration](images/flight-profile.png)

<img src="images/mach-profile.png" width="80%" alt="Mach number over the flight">

## The rocket

| Item | Value |
|---|---|
| Airframe | 75 mm class, Ø79.5 mm outer diameter, 2.30 m long, fiberglass |
| Motor | Cesaroni Pro75 8429M2020-P, 8,429 N·s, 4.3 s burn |
| Nose | Von Kármán, 5:1, aluminum tip |
| Fins | 3 × G10, 180 / 63 / 66 mm (root / tip / span), 6.35 mm thick |
| Payload | 0.85 kg |
| Mass | 4.86 kg without motor, 11.9 kg at lift-off |
| Recovery | Cruciform drogue at apogee (21 m/s at 500 m), Iris Ultra 48" main at 500 m (7.2 m/s landing) |

## Key decisions

- **75 mm airframe:** 54 mm left only one or two usable motors and 98 mm was needlessly heavy. 75 mm kept many motor options open, which paid off when I had to change the motor.
- **Motor change from M1590 to M2020:** my first choice was on target with an estimated Cd of about 0.46. A component-based calculation gave about 0.59, and the M1590 then stopped at 7.9 km. The M2020 uses the same casing, so the airframe did not change.
- **Von Kármán nose:** never the single best shape at any one speed, but good across the whole Mach 1.2–2.2 range.
- **Fins sized for stability and flutter:** a 60 mm span gave too little margin and 72 mm too much. At 6.35 mm thickness the flutter ratio is 1.82 (minimum 1.5).
- **Redundant avionics:** two altimeters of different brands, each with its own battery, switch and charge.

## Revision 2 (after team review)

The team captain's review led to these changes:

- **Black powder:** the gas constant had been used in the wrong units, which halved the charge. Corrected charges are 1.50 g (main) and 2.59 g (drogue), with 25% larger backup charges for the cold at altitude.
- **Smaller drogue:** resized so the rocket falls at 21 m/s at 500 m instead of 17 m/s. The main parachute then opens with about 1,080 N, so the eye bolts were upgraded from M6 to M8 (safety factor 3.7; Kevlar cord 6.2).
- **Longer main parachute bay:** the payload bulkhead moved from 600 to 565 mm, giving a 265 mm bay and a 74% packing ratio.
- **New analyses:** aerodynamic heating and flutter when hot, body bending at Max-Q, a Tsiolkovsky estimate, a short versus long burn comparison, a 500-run Monte Carlo and an OpenRocket cross-check.
- **Fin fixture:** the slot was narrowed to 6.40 mm and the plates moved 100 mm apart, so the worst-case fin cant fell from 0.18° to 0.03°.
- **Technical drawings** for the general assembly and the fin fixture.

## Surface finish decides the apogee

The same rocket reaches anywhere from 7.9 to 10.0 km depending only on surface roughness, so a sanded and painted surface (≤ 20 µm) is a manufacturing requirement.

<img src="images/surface-roughness.png" width="70%" alt="Cd versus Mach by surface roughness">

| Surface | Roughness | Apogee |
|---|---|---|
| Unpainted fiberglass | 150 µm | 7,891 m |
| Regular paint | 60 µm | 8,596 m |
| **Sanded + painted (design)** | **20 µm** | **9,431 m** |
| Polished | 2 µm | 10,006 m |

## Fin alignment fixture

Two plates hold the three fins 120° apart and square to the airframe while the epoxy cures. Designed in ABS. The critical dimensions are the Ø79.8 ±0.05 mm bore, 6.40 +0.03/0 mm slots and 100 mm plate spacing; with these, the worst-case fin cant is 0.03°.

<p>
  <img src="images/fixture-3d.jpg" width="30%" alt="Fin alignment fixture">
  <img src="images/fixture-front.jpg" width="35%" alt="Fin alignment fixture, front view">
</p>

## Technical drawings

<img src="images/drawing-general-assembly.png" width="90%" alt="General assembly drawing">

[General assembly (PDF)](drawings/General_Assembly.pdf) · [Fin fixture (PDF)](drawings/Fin_Fixture.pdf)

Both drawings are single A3 sheets in Turkish. They were generated from the design values in the report rather than exported from SOLIDWORKS, with every fixture dimension checked against the CAD model.

## Checks and limits

- **OpenRocket cross-check:** I built the same rocket by hand in the OpenRocket 23.09 interface ([`FALCON_30k_Helin.ork`](openrocket/FALCON_30k_Helin.ork)). It reaches 9,457 m, 0.3% from RocketPy; the main parachute opens at 21 m/s and the rocket lands at 6.8 m/s. While coasting, OpenRocket’s Cd is 2–8% lower at every speed, so our drag estimate is slightly conservative ([plot](openrocket/figures/Cd_comparison_OpenRocket_EN.png)). While the motor burns, OpenRocket’s static margin peaks at 4.4 through Mach 1.4 ([plot](openrocket/figures/OpenRocket_statik_marj.png)); the 3.0 upper limit applies only to the powered phase.
- Center of pressure by hand (Barrowman) matches RocketPy: 1,637 mm in both. A simple 1D model gives 9,454 m apogee, 0.2% from RocketPy.
- **Monte Carlo (500 flights):** mean apogee 9,406 m with a standard deviation of 541 m; 33% of flights land in the 9,144–9,600 m band. About half of the scatter comes from motor impulse and half from Cd, so the simulation should be updated with the real motor lot and measured mass before flight.
- **Heating and flutter:** the fin surface reaches about 169 °C near burnout, which softens the outer layers of the G10. The flutter ratio drops from 1.82 to 1.64, still above the 1.5 limit.
- **Not built or flown:** black powder charges still need a ground ejection test, and the center of gravity must be measured after assembly (expected 1,523 mm ±10 mm from the nose tip).

## Files

| Path | Content |
|---|---|
| [`docs/Technical_Report_TR.pdf`](docs/Technical_Report_TR.pdf) | 31-page technical design report, Revision 2 (Turkish) |
| [`docs/RocketPy_Simulation.pdf`](docs/RocketPy_Simulation.pdf) | Simulation notebook as PDF (Revision 2) |
| [`docs/Design_Presentation.pdf`](docs/Design_Presentation.pdf) | 27-slide design presentation (Revision 2, Turkish), including the OpenRocket cross-check slides |
| [`simulation/30kft_simulation.ipynb`](simulation/30kft_simulation.ipynb) | Simulation notebook with saved outputs |
| [`simulation/30kft_simulation_standalone_TR.py`](simulation/30kft_simulation_standalone_TR.py) | Same simulation as one script that runs on its own (Turkish comments) |
| [`simulation/data/`](simulation/data) | Motor thrust curve (ThrustCurve.org) and Cd tables |
| [`analysis/`](analysis) | Other calculations: Cd, recovery and black powder, hand checks, parametric study, heating, Monte Carlo, body bending, fin sweep |
| [`openrocket/`](openrocket) | OpenRocket model built by hand (`FALCON_30k_Helin.ork`, opens directly in OpenRocket) and a script that builds the same rocket for the fin cross-section comparison |
| [`drawings/`](drawings) | Technical drawings (PDF) |
| [`cad/`](cad) | SOLIDWORKS assembly and parts for the rocket and the fin fixture |

### Running the simulation

```bash
pip install -r simulation/requirements.txt
cd simulation
jupyter notebook 30kft_simulation.ipynb
```

The scripts in `analysis/` run from inside that folder (for example `python 15_kurtarma_yapisal.py`). The OpenRocket script also needs Java 17+, `OpenRocket-23.09.jar` in the same folder and `pip install orhelper`.

## Next steps

- Build the rocket, measure its mass and center of gravity, and update the simulation
- Ground-test the black powder charges

---
**Helin Uluğtürken** · Mechanical Engineering, Politecnico di Torino · [LinkedIn](https://www.linkedin.com/in/helin-hilda-uluğtürken6344)
