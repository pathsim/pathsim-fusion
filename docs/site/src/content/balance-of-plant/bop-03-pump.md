---
id: BoP-3
title: "Pump"
aka: "molten salt and feedwater pumps"
order: 30
status: notes
summary: "A pump pushes coolant around a loop against friction. The primary pumps circulate FLiBe through the blanket and heat exchanger."
---
## What it is

A pump pushes coolant around a loop against friction. The primary pumps circulate FLiBe through the blanket and heat exchanger. The feedwater pump raises water to steam-generator pressure.

Low-pressure fluid and shaft power go in. Higher-pressure fluid comes out. The pressure rise ("head") falls as flow rises, following a curve fixed by the impeller. Changing shaft speed shifts that curve in a predictable way (the affinity laws).

Molten salt pumps are vertical centrifugal pumps with the motor and bearings above the hot salt. Most historical units were "short-shaft" designs with a cantilevered impeller, because salt-wetted bearings were difficult [Robb 2016]. When power is lost the rotor coasts down, and its inertia decides how fast flow decays.

## L0 model

Prescribed flow, with pumping power from the hydraulic work. No states.

Inputs: flow demand m_dot [kg/s], inlet stream (h_in, p_in), required pressure rise Δp [Pa]. Outputs: outlet stream, electric power P_el [W].

$$
P_{hyd} = \dot{V}\,\Delta p = \frac{\dot{m}\,\Delta p}{\rho}, \qquad P_{el} = \frac{P_{hyd}}{\eta}, \qquad h_{out} = h_{in} + \frac{P_{el}}{\dot{m}}
$$

::source[own construction, built on Kuang 2018 Sec. 5.5 (pumping power as flow times pressure differential, stated in words)]{status=own}

Pumping power as the product of volumetric flow and pressure differential is the form used in [Kuang 2018, Sec. 5.5]; efficiency as hydraulic power over shaft power is `eta = dp_pump*V_flow_single/W_single` in [MSL source]. Putting all pump power into the fluid is my simplification.

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| V_dot | ARC FLiBe flow | 0.37 + 0.69 + 0.19 = 1.25 m3/s | [Kuang 2018] Table 11 and Sec. 5.5 |
| P_hyd | ARC total pumping power | about 3.05 MW (heat exchanger and external piping excluded) | [Kuang 2018] Table 12 |
| eta | efficiency | 0.8 default in Modelica.Fluid; 0.5 assumed for an ARC water loop | [MSL source]; [Sorbom 2015] Sec. 5.4 |
| feedwater pump | pressure rise | 5 bar to 250 bar | [Colliva 2025] Sec. 3.1.1 |

Leaves out: the head-flow curve, speed, start-up and coastdown.

## L1 candidates

### L1-A: Quasi-static characteristic with affinity laws

Idea: store the head-flow curve at nominal speed and scale it with speed by kinematic similarity. No state unless fluid volume is included.

$$
H = \left(\frac{N}{N_0}\right)^2 f_H\!\left(\dot{V}\,\frac{N_0}{N}\right), \qquad \Delta p = \rho\,g\,H
$$

::source[MSL source, not held (source code, not a publication)]{status=unverified}

$$
W = \left(\frac{N}{N_0}\right)^3 \frac{\rho}{\rho_0}\; f_W\!\left(\dot{V}\,\frac{N_0}{N}\right), \qquad \eta = \frac{\Delta p\,\dot{V}}{W}
$$

::source[MSL source, not held (source code, not a publication)]{status=unverified}

These are the `PartialPump` equations of [MSL source]; ThermoPower `PumpBase` uses the same head relation [ThermoPower source]. The two-point form used for a salt pump [Robb 2016, Eq. 11]:

$$
Q_2 = Q_1\,\frac{rpm_2}{rpm_1}, \qquad \Delta H_2 = \Delta H_1 \left(\frac{rpm_2}{rpm_1}\right)^2
$$

::source[Robb 2016, eq. 11 and the line under it]{status=verified}

A simple curve shape (quadratic, used for pumps in EPANET with relative speed omega) [EPANET manual]:

$$
h = \omega^2\left(h_0 - r\left(\frac{Q}{\omega}\right)^{n}\right)
$$

::source[EPANET manual, eq. 12.2, written as head gain]{status=verified}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| MSRE prototype fuel pump | head / flow / speed | 15 m / 272 m3/h / 1150 rpm, 593-816 C | [Robb 2016] pump summary table |
| PKP salt pump | head / flow / speed | 116 m / 341 m3/h / 3500 rpm | [Robb 2016] pump summary table |
| MSRE loop flows | primary / secondary | 1200 gpm (0.0757 m3/s) / 850 gpm | [de Wet 2019] |
| h_0, r, n | shutoff head and curve coefficients | fitted to vendor curve | [EPANET manual] |

Own note: ARC needs 1.25 m3/s (4500 m3/h), more than ten times the largest historical salt pump in the table, so several pumps in parallel or new designs are implied. [Colliva 2025] assumes three parallel loops.

Adds over L0: flow becomes a result of the pump-system balance; speed control; correct part-load power.
Limitation: valid for normal forward operation only; no dynamics.

### L1-B: Characteristic plus rotor inertia (coastdown)

Idea: add one state, the shaft speed. After a trip the motor torque is zero and hydraulic and friction torques slow the rotor [Wang 2020, Eq. 1].

State: omega [rad/s].

$$
I\,\frac{d\omega}{dt} = T_{motor} - T_h - T_f
$$

::source[own construction, built on Wang 2020 eq. 1 (T_h + T_f + I dω/dt = 0, unpowered)]{status=own}

([Wang 2020] writes T_h + T_f + I dω/dt = 0 for the unpowered case.)

$$
T_h = \frac{W}{\omega}
$$

::source[MSL source, not held (source code)]{status=unverified}

$$
E = \tfrac{1}{2} I \omega^2
$$

::source[Wang 2020, eq. 2]{status=verified}

The first follows from shaft power `W_single = omega*shaft.tau` in [MSL source]; the stored energy is Eq. 2 of [Wang 2020]. If hydraulic torque scales as ω² and friction is neglected, the speed decays hyperbolically. This closed form is my own derivation from the two equations above:

$$
\frac{\omega(t)}{\omega_0} = \frac{1}{1 + t/t_{1/2}}, \qquad t_{1/2} = \frac{I\,\omega_0^2}{W_0}
$$

::source[own construction]{status=own}

| Symbol | Meaning | Typical value | Source |
|---|---|---|---|
| I | rotor plus flywheel inertia | 0.15-0.75 kg m2 in a scaled test rig; plant value is design-specific | [Wang 2020] |
| finding | larger inertia | speed, flow and head fall more slowly | [Wang 2020] |
| W_0 | rated shaft power | from L0 | - |

Adds over L1-A: loss-of-flow transient; start-up ramp.
Limitation: ignores loop fluid inertia, which dominates when rotor inertia is small; needs the flow-network block for that.

### L1-C: Pump with fluid volume and reverse-flow / check-valve handling

Idea: as L1-A, plus a small fluid volume to give a well-defined outlet enthalpy at zero flow, and an optional built-in check valve. This is the ThermoPower `PumpBase` formulation.

State: h (fluid enthalpy in pump body).

$$
\rho V \frac{dh}{dt} = \dot{m}\,(h_{in} - h) + W
$$

::source[own construction, built on ThermoPower source PumpBase]{status=own}

Simplified reading of the `PumpBase` energy balance in [ThermoPower source], which is written per pump with `hin`/`hout`.

Adds over L1-A: robust at zero flow; reverse-flow protection.
Limitation: one extra state per pump for little physical gain.

Fusion-specific points: salt pumps need a cover-gas space in the pump tank, which doubles as a surge volume in MSR practice [Robb 2016]; pumps must sit outside the high magnetic field and the hot tank [Kuang 2018]; freezing at 732 K rules out a stagnant cold pump.

Start with L1-B: one state, physical parameters, and it is the only candidate that gives the trip transient.

## Unverified leads

- Four-quadrant homologous pump curves (head and torque versus speed and flow ratios) as used in RELAP5 (NUREG/CR-5535): the manual volumes on nrc.gov returned HTTP 403; not opened.
- Gao et al., Nucl. Eng. Des. 241 (2011), DOI 10.1016/j.nucengdes.2010.09.033: analytic coastdown solution in terms of an energy ratio between rotor and loop fluid (search snippet only).
- Smith, ORNL-TM-2987 (1970), MSRE fuel and coolant salt pumps: cited in ORNL slides, not opened.

## References

- [MSL source] Modelica Association, Modelica Standard Library, `Modelica/Fluid/Machines.mo` (`PartialPump`). https://github.com/modelica/ModelicaStandardLibrary (raw source opened). (source code, not a publication; not held)
- [ThermoPower source] F. Casella et al., ThermoPower, `ThermoPower/Water.mo` (`PumpBase`, `PumpMech`). https://github.com/casella/ThermoPower
- [Robb 2016] K. R. Robb, P. K. Jain, T. J. Hazelwood, "High-Temperature Salt Pump Review and Guidelines - Phase I Report", ORNL/TM-2016/199, 2016. https://info.ornl.gov/sites/publications/files/Pub62809.pdf
- [Wang 2020] X. Wang et al., "An Experimental Study on Transient Characteristics of a Nuclear Reactor Coolant Pump in Coast-Down Process Under Power Failure Condition", Frontiers in Energy Research (2020). https://doi.org/10.3389/fenrg.2020.579291
- [EPANET manual] L. A. Rossman, H. Woo, M. Tryby, F. Shang, R. Janke, T. Haxton, "EPANET 2.2 User Manual", US EPA, EPA/600/R-20/133, 2020, chapter 12 "Analysis Algorithms" (PDF read; equation numbers are those of the PDF). Online copy: https://epanet-manual.readthedocs.io/en/latest/analysis_algorithms.html
- [Kuang 2018] A. Q. Kuang et al., Fusion Eng. Des. 137 (2018) 221-242. https://arxiv.org/pdf/1809.10555
- [Sorbom 2015] B. N. Sorbom et al., Fusion Eng. Des. 100 (2015) 378-405. https://ar5iv.labs.arxiv.org/html/1409.3540
- [Colliva 2025] F. Colliva, PhD thesis, Sapienza University of Rome, 2025. https://hdl.handle.net/11573/1739987
- [de Wet 2019] D. de Wet, M. S. Greenwood, ORNL/TM-2019/1359. https://info.ornl.gov/sites/publications/Files/Pub133245.pdf
