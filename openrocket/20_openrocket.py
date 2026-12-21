"""
20_openrocket.py — OpenRocket 23.09 ile çapraz doğrulama (SIM-11).
Aynı geometri, kütle (override), itki eğrisi ve yüzey (SMOOTH = 20 µm) ile OpenRocket'te roket kurulur,
.ork olarak kaydedilir ve simüle edilir; tepe noktası ve Cd–Mach RocketPy ile karşılaştırılır.
Gereken: Java 17+, pip install orhelper jpype1
"""
import numpy as np, orhelper, json, sys
from orhelper import FlightDataType, FlightEvent
import kutle_butcesi_cad as kb
JAR = "OpenRocket-23.09.jar"  # openrocket.info adresinden indirip bu klasöre koyun
KESIT = sys.argv[1] if len(sys.argv) > 1 else "ROUNDED"

with orhelper.OpenRocketInstance(JAR, log_level="ERROR") as inst:
    orh = orhelper.Helper(inst)
    J = orhelper.JPackage = None
    import jpype
    rc = jpype.JPackage("net").sf.openrocket.rocketcomponent
    mot = jpype.JPackage("net").sf.openrocket.motor
    doc_pk = jpype.JPackage("net").sf.openrocket.document
    util = jpype.JPackage("net").sf.openrocket.util
    M_G, CG, IL, IR = kb.toplam()

    rocket = rc.Rocket(); rocket.setName("FALCON 30k")
    stage = rc.AxialStage(); stage.setName("Tek kademe"); rocket.addChild(stage)
    R = 0.0795 / 2
    nose = rc.NoseCone(); nose.setName("Burun (von Karman 5:1)")
    nose.setShapeType(rc.Transition.Shape.HAACK); nose.setShapeParameter(0.0)
    nose.setLength(0.400); nose.setAftRadius(R); nose.setThickness(0.002)
    nose.setFinish(rc.ExternalComponent.Finish.SMOOTH); stage.addChild(nose)
    body = rc.BodyTube(); body.setName("Gövde"); body.setLength(2.300 - 0.400); body.setOuterRadius(R)
    body.setThickness(0.00165); body.setFinish(rc.ExternalComponent.Finish.SMOOTH); stage.addChild(body)
    fins = rc.TrapezoidFinSet(); fins.setName("Kanatçıklar"); fins.setFinCount(3)
    fins.setRootChord(0.180); fins.setTipChord(0.063); fins.setSweep(0.117); fins.setHeight(0.066)
    fins.setThickness(0.00635); fins.setCrossSection(getattr(rc.FinSet.CrossSection, KESIT))
    fins.setFinish(rc.ExternalComponent.Finish.SMOOTH)
    fins.setAxialMethod(rc.position.AxialMethod.BOTTOM); fins.setAxialOffset(0.0)
    body.addChild(fins)
    mm = rc.InnerTube(); mm.setName("Motor yuvası"); mm.setOuterRadius(0.0381); mm.setThickness(0.001)
    mm.setLength(0.893); mm.setAxialMethod(rc.position.AxialMethod.TOP); mm.setAxialOffset(1.417 - 0.400)
    mm.setMotorMount(True); body.addChild(mm)
    rb = rc.RailButton(); rb.setName("Ray butonları"); rb.setInstanceCount(2); rb.setInstanceSeparation(0.95)
    rb.setAxialMethod(rc.position.AxialMethod.ABSOLUTE); rb.setAxialOffset(1.30); body.addChild(rb)
    # Kütle: motorsuz roket için override (CAD + diğer kalemler)
    # Yapısal parçaların kütlesi 0'a çekilir; motorsuz roketin tüm kütlesi (4,856 kg) CG'ye bir kütle olarak konur
    for c in (nose, body, fins, mm, rb):
        c.setMassOverridden(True); c.setOverrideMass(0.0)
    km = rc.MassComponent(); km.setName("Motorsuz roket kütlesi (CAD + diğer kalemler)"); km.setComponentMass(M_G)
    km.setLength(0.05); km.setRadius(0.03); km.setAxialMethod(rc.position.AxialMethod.ABSOLUTE); km.setAxialOffset(CG - 0.025)
    body.addChild(km)
    # Motor: aynı .eng dosyasından
    loader = jpype.JPackage("net").sf.openrocket.file.motor.RASPMotorLoader()
    fis = jpype.java.io.FileInputStream("data/Cesaroni_8429M2020-P.eng")
    builders = loader.load(fis, "Cesaroni_8429M2020-P.eng")
    b = builders.get(0); b.setDesignation("8429M2020-P"); b.setManufacturer(mot.Manufacturer.getManufacturer("Cesaroni Technology"))
    motor = b.build()
    fcid = rc.FlightConfigurationId()
    fc = rocket.createFlightConfiguration(fcid); rocket.setSelectedConfiguration(fcid)
    inst_m = mot.MotorConfiguration(mm, fcid); inst_m.setMotor(motor)
    inst_m.setIgnitionEvent(mot.IgnitionEvent.LAUNCH); inst_m.setIgnitionDelay(0.0)
    mm.setMotorConfig(inst_m, fcid)
    fc.update() if hasattr(fc, "update") else None
    # Paraşütler (kurtarma için; tepe ve Cd karşılaştırması için gerekmez)
    para_d = rc.Parachute(); para_d.setName("Drogue"); para_d.setCD(0.75); para_d.setDiameter(np.sqrt(4 * 0.317 / 0.75 / np.pi))
    dd = para_d.getDeploymentConfigurations().getDefault(); dd.setDeployEvent(rc.DeploymentConfiguration.DeployEvent.APOGEE)
    para_d.setMassOverridden(True); para_d.setOverrideMass(0.0)
    body.addChild(para_d)
    para_m = rc.Parachute(); para_m.setName("Ana"); para_m.setCD(2.2); para_m.setDiameter(48 * 0.0254)
    dc = para_m.getDeploymentConfigurations().getDefault(); dc.setDeployEvent(rc.DeploymentConfiguration.DeployEvent.ALTITUDE); dc.setDeployAltitude(500.0)
    para_m.setMassOverridden(True); para_m.setOverrideMass(0.0)
    body.addChild(para_m)

    doc = doc_pk.OpenRocketDocumentFactory.createDocumentFromRocket(rocket)
    sim = doc_pk.Simulation(rocket); doc.addSimulation(sim)
    opts = sim.getOptions()
    opts.setLaunchRodLength(6.0); opts.setLaunchRodAngle(np.radians(5)); opts.setLaunchRodDirection(0.0)
    opts.setLaunchAltitude(1000.0); opts.setLaunchLatitude(40.0); opts.setLaunchLongitude(33.0)
    opts.setWindSpeedAverage(0.0); opts.setWindTurbulenceIntensity(0.0); opts.setISAAtmosphere(True)
    opts.setTimeStep(0.005)
    sim.setFlightConfigurationId(fcid)
    orh.run_simulation(sim)
    d = orh.get_timeseries(sim, [FlightDataType.TYPE_TIME, FlightDataType.TYPE_ALTITUDE, FlightDataType.TYPE_MACH_NUMBER,
                                 FlightDataType.TYPE_DRAG_COEFF, FlightDataType.TYPE_VELOCITY_TOTAL, FlightDataType.TYPE_STABILITY,
                                 FlightDataType.TYPE_CP_LOCATION, FlightDataType.TYPE_CG_LOCATION])
    t = np.array(d[FlightDataType.TYPE_TIME]); h = np.array(d[FlightDataType.TYPE_ALTITUDE]); M = np.array(d[FlightDataType.TYPE_MACH_NUMBER])
    cdv = np.array(d[FlightDataType.TYPE_DRAG_COEFF]); v = np.array(d[FlightDataType.TYPE_VELOCITY_TOTAL])
    sm = np.array(d[FlightDataType.TYPE_STABILITY]); cp = np.array(d[FlightDataType.TYPE_CP_LOCATION])
    cg = np.array(d[FlightDataType.TYPE_CG_LOCATION])
    print(f"  OR CG: kalkış {cg[0]*1000:.0f} mm, yanma sonu {np.interp(4.3, t, cg)*1000:.0f} mm; motor kütlesi {motor.getLaunchMass():.3f} kg, CG {motor.getLaunchCGx()*1000:.0f} mm (motor önünden)")
    ia = h.argmax()
    print(f"OpenRocket ({KESIT} kesit): tepe {h.max():.0f} m AGL (t={t[ia]:.1f} s), max Mach {np.nanmax(M):.2f}, max hız {np.nanmax(v):.0f} m/s")
    up = (t > 0.5) & (t < t[ia])
    from math import isnan
    v_r = np.interp(6.0, h, v) if False else None
    ok = up & np.isfinite(sm)
    print(f"  stabilite (OR, cal) ray sonrası güçlü faz: {np.nanmin(sm[ok & (t<4.3) & (h>6)]):.2f} – {np.nanmax(sm[ok & (t<4.3) & (h>6)]):.2f}; CP (M~0.3) "
          f"{np.interp(0.3, M[up][:20], cp[up][:20])*1000:.0f} mm")
    json.dump(dict(t=t[up].tolist(), M=M[up].tolist(), cd=cdv[up].tolist(), apo=float(h.max()), sm=sm[up].tolist(), cp=cp[up].tolist()),
              open(f"data/openrocket_{KESIT}.json", "w"))
    saver = jpype.JPackage("net").sf.openrocket.file.GeneralRocketSaver()
    saver.save(jpype.java.io.File(f"FALCON_30k_{KESIT}.ork"), doc)
    print("  kaydedildi: FALCON_30k_%s.ork" % KESIT)
