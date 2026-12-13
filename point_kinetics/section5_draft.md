# Section 5 draft: Transient Analysis (for review before it goes into Word)

Written in the report's conventions: first person plural, the report's abbreviations (CZP, HFP, ACI, ACO, BOL), course-notes citations as "(Kinetics and Dynamics) [3]", table captions above tables and figure captions below, equations numbered (7)–(12) after the text that introduces them, American spelling. <sub>/<sup> mark subscripts and superscripts. Figures 12–13, Tables 9–13, references [5]–[14]. Every number is checked against the repo by `check_section5.py`.

---

## 5. Transient Analysis

### 5.1 Scenario and Acceptance Criteria

The project requires a safety analysis of our core using the point reactor kinetics equations (PRKE), for either an unprotected loss of heat sink (ULOHS) or a reactivity insertion accident (RIA). We chose the ULOHS because it tests whether temperature feedback alone, with no control rod motion and no operator action, can shut the reactor down and keep it within safe limits. In this transient all secondary heat removal is lost at once while the primary pumps keep running, so the heat produced in the core stays in the primary water. Table 9 summarizes the assumptions and the three acceptance criteria we used to judge the result.

*Table 9. ULOHS scenario and acceptance criteria.*

| Item | Assumption or criterion |
|---|---|
| Initiating event | All secondary heat removal lost instantly at t = 0 |
| Reactor protection | None: no scram, control rods held at their critical positions |
| Primary pumps | Running at the full-power flow of 189.4 kg/s |
| System pressure | Held at 15.5 MPa (pressurizer not modeled) |
| Initial state | Critical at 20 MWth, BOL, xenon-free; fuel 900 K, coolant inlet/outlet 555/575 K (565 K average) |
| Primary water | 10 t (2–20 t studied in Section 5.6) |
| Decay heat | Not modeled: the fuel is heated by fission only, as in the course point-kinetics model (Kinetics and Dynamics) [3] |
| C1: No return to power | Total reactivity ρ(t) ≤ 0 for t > 0, and fission power never above its initial value |
| C2: Fuel below melting | Peak fuel centerline temperature below 3113 K, the melting point of UO<sub>2</sub> [9] |
| C3: Coolant below saturation | Core-average and hot-channel outlet temperatures below T<sub>sat</sub> = 617.94 K at 15.5 MPa [5] throughout the transient |

### 5.2 Critical State and Kinetics Parameters

The PRKE require a critical starting state, which is not one of the states in Table 4, where the rods are either all in (ACI) or all out (ACO). At HFP our core is held critical by two banks of control rods. The holding bank, 16 of the 25 guide tubes in every assembly, is fully inserted. The regulating bank, made up of the other 9 guide tubes (the center tube, the four tubes on the assembly’s center lines nearest its edges, and the four tubes nearest its corners), is inserted 26.05 cm from the top of the active core. A run with 100,000 particles per batch for 300 batches (50 inactive) at this position gives k<sub>eff</sub> = 0.99942 ± 0.00018. The holding bank is worth 27,383 pcm and the regulating bank 18,386 pcm, and near the critical position the regulating bank is worth about 61 pcm/cm.

The same run tallied the kinetics parameters using the iterated fission probability method [12], which weights them by neutron importance. Table 10 lists the effective delayed neutron fraction β<sub>i</sub> of each of the six delayed-neutron groups. The decay constants λ<sub>i</sub> are the ENDF/B-VIII.0 values for U-235 [2].

*Table 10. Kinetics parameters at the critical HFP state (1σ).*

| Group i | β<sub>i</sub> (pcm) | λ<sub>i</sub> (s<sup>−1</sup>) |
|---|---|---|
| 1 | 25.1 ± 1.4 | 0.01334 |
| 2 | 116.6 ± 2.7 | 0.03274 |
| 3 | 123.6 ± 2.7 | 0.1208 |
| 4 | 276.6 ± 3.7 | 0.3028 |
| 5 | 126.6 ± 2.9 | 0.8495 |
| 6 | 52.2 ± 1.7 | 2.853 |
| Total | β<sub>eff</sub> = 721 ± 6 pcm | Λ = 12.25 ± 0.03 μs |

### 5.3 Reactivity Feedback at the Operating Point

We computed the temperature feedback at the critical state by changing one temperature at a time, with 100,000 particles per batch for 300 batches in each run (Table 11). The fuel runs changed the fuel temperature with the water held at 565 K. The coolant runs changed the water temperature with the fuel held at 900 K, and changed the water density by the IAPWS-IF97 density change at 15.5 MPa [5], applied to the 0.72 g/cm<sup>3</sup> used for HFP in Table 3.

*Table 11. Feedback runs at the critical HFP state. Δρ is relative to the critical run; the uncertainties (1σ) are those of each run alone, and the critical run adds a common ±18 pcm.*

| Run | Temperature (K) | Water density (g/cm<sup>3</sup>) | Δρ (pcm) |
|---|---|---|---|
| Fuel | 560 | 0.72 | +690 ± 19 |
| Fuel | 600 | 0.72 | +613 ± 19 |
| Fuel | 750 | 0.72 | +309 ± 20 |
| Fuel | 1000 | 0.72 | −97 ± 19 |
| Coolant | 555 | 0.7383 | +939 ± 19 |
| Coolant | 575 | 0.7000 | −924 ± 19 |
| Coolant | 595 | 0.6526 | −3,408 ± 19 |
| Coolant | 610 | 0.6055 | −6,175 ± 21 |
| Coolant | 617 | 0.5763 | −8,002 ± 22 |

The fuel results follow the Doppler form ρ<sub>f</sub> = A(√T<sub>f</sub> − √900 K), with A = −99.4 ± 3.1 pcm K<sup>−½</sup>, which gives α<sub>f</sub> = −1.66 ± 0.05 pcm/K at 900 K. The coolant results follow ρ<sub>c</sub> = g<sub>1</sub>y + g<sub>2</sub>y<sup>2</sup>, where y is the change in water density from its value at 565 K, with g<sub>1</sub> = 48,020 pcm/(g/cm<sup>3</sup>) and g<sub>2</sub> = −56,880 pcm/(g/cm<sup>3</sup>)<sup>2</sup>. The 555 K and 575 K runs give α<sub>c</sub> = −93.2 ± 1.3 pcm/K at 565 K. We used the fits only within the range of the runs, between 560 and 1000 K for the fuel and between 555 and 617 K for the coolant. The critical run itself sat 60 pcm (3.3σ) below the fuel fit and 74 pcm (4.0σ) below the coolant fit, so it was left out of both fits; only reactivity differences enter the transient model.

These coefficients differ from Table 5 because they answer a different question. Table 5 gives average slopes from the cold state (CZP) to the hot states with all rods withdrawn, as the course requires, while a transient needs the slope at the critical state where it starts. The coolant coefficient at the critical state is 6.2 times larger for two reasons. First, at 565 K and 15.5 MPa the water density falls by 1.91 kg/m<sup>3</sup> per kelvin, about 1.9 times the average of 1.02 kg/m<sup>3</sup> per kelvin between CZP and HFP. Second, each mg/cm<sup>3</sup> of water is worth 48 pcm at the critical state but 14.6 pcm in the rods-out comparison of Table 5. At the critical state k<sub>eff</sub> is 1 rather than about 1.46, the water is hotter and less dense, and most of the rods are inserted, so they gain worth as the water heats up (Table 6). One dollar of reactivity (β<sub>eff</sub>) therefore corresponds to about 7.7 K of coolant temperature.

### 5.4 Point Kinetics and Thermal Model

The reactor power follows the PRKE with six delayed-neutron groups, in the form outlined in the course notes (Kinetics and Dynamics) [3], with the reactivity given by the feedback of Section 5.3:

  dP(t)/dt = [ρ(t) − β<sub>eff</sub>]/Λ · P(t) + Σ<sub>i</sub> λ<sub>i</sub>C<sub>i</sub>(t) + S        (7)

  dC<sub>i</sub>(t)/dt = (β<sub>i</sub>/Λ)·P(t) − λ<sub>i</sub>C<sub>i</sub>(t),  i = 1…6        (8)

  ρ(t) = A[√T<sub>f</sub>(t) − √900 K] + g<sub>1</sub>y(t) + g<sub>2</sub>y(t)<sup>2</sup>        (9)

Here P(t) is the fission power and C<sub>i</sub>(t) the precursor concentrations, both in W, t is the time in s, Λ = 12.25 μs and λ<sub>i</sub> is in s<sup>−1</sup>. S = S<sub>n</sub>E<sub>f</sub>/(νΛ) is the intrinsic neutron source expressed in W/s, where S<sub>n</sub> = 3.8 × 10<sup>4</sup> n/s from spontaneous fission of U-238 [14], E<sub>f</sub> = 200 MeV per fission and ν = 2.43 neutrons per fission; it only sets the lowest power the core reaches once it is far subcritical. No external reactivity is added, since there is no scram and no rod motion.

Three heat balances couple the power to the temperatures of the fuel, the coolant in the core, and the rest of the primary loop, which returns to the core inlet well mixed:

  M<sub>f</sub>c<sub>f</sub>(T<sub>f</sub>)·dT<sub>f</sub>/dt = P(t) − [T<sub>f</sub>(t) − T<sub>c</sub>(t)]/R<sub>f</sub>        (10)

  M<sub>c</sub>c<sub>p</sub>·dT<sub>c</sub>/dt = [T<sub>f</sub>(t) − T<sub>c</sub>(t)]/R<sub>f</sub> − 2Wc<sub>p</sub>[T<sub>c</sub>(t) − T<sub>in</sub>(t)],  T<sub>out</sub> = 2T<sub>c</sub> − T<sub>in</sub>        (11)

  M<sub>L</sub>c<sub>p</sub>·dT<sub>in</sub>/dt = 2Wc<sub>p</sub>[T<sub>c</sub>(t) − T<sub>in</sub>(t)] − Q<sub>sink</sub>(t),  Q<sub>sink</sub> = 0 for t > 0        (12)

The fuel is heated by the fission power P(t) of Eq. (7) alone, which starts at P<sub>0</sub> = 20 MWth; decay heat is not included. Temperatures are in K, masses in kg, heat capacities in J/(kg·K) and powers in W. The masses are M<sub>f</sub> = 3,647 kg of UO<sub>2</sub>, M<sub>c</sub> = 455 kg of water in the core and M<sub>L</sub> = 9,545 kg in the rest of the loop, for 10 t of primary water in total. The flow is W = 189.4 kg/s, and the fuel-to-coolant resistance R<sub>f</sub> = 16.75 K/MW holds the average fuel at 900 K at full power. With these values the fuel time constant is 18.8 s, the core transit time 2.4 s and the loop transit time 50 s. The UO<sub>2</sub> heat capacity follows Fink [8] and the water properties follow IAPWS-IF97 [5].

We solved the equations with the implicit Radau method in SciPy [13] at a relative tolerance of 10<sup>−8</sup>. The solver passes 30 automated checks, including exact matrix-exponential solutions, the inhour periods for +$0.3 (13.36 s) and +$0.8 (0.72 s) reactivity steps, and energy conservation to 10<sup>−13</sup>, and 25 hand checks. For example, a hand energy balance reproduces the final temperature of the primary water in Section 5.5 to within 0.001 K.

### 5.5 Results

Figure 12 shows the power and temperatures for the 10 t baseline, and Figure 13 shows the reactivity and the six precursor groups. As soon as heat removal stops, the coolant heats up by about 7 K in the first minute, which inserts −$0.94. The cooling fuel gives back +$0.57 through the Doppler feedback, so the net reactivity at 60 s is −$0.37 and the power falls. The fission power falls to 17.5% of P<sub>0</sub> at 60 s and below 1% at 229 s. From then on it falls by a factor of e every 75–81 s, close to the limit 1/λ<sub>1</sub> = 75.0 s set by the longest-lived precursor group (Kinetics and Dynamics) [3]. As the power falls the fuel cools to the temperature of the water, so the Doppler feedback becomes positive (+$0.83) and the coolant feedback alone (−$1.35) holds the reactor $0.52 subcritical. The total reactivity never rises above zero, and all six precursor groups fall below 10<sup>−6</sup> of their initial values within about 20 min. With no heat removed and no heat source left, the fuel, the core coolant and the rest of the loop settle at a common 574.9 K within about 10 min, 43 K below saturation. The 10 t of primary water has absorbed the 356 MJ stored in the fuel above that temperature and the 673 MJ of fission heat released after the heat sink was lost, as much as 34 s at full power.

Criteria C2 and C3 are set by the hottest pin. The pin powers from the critical run give a hot-pin factor F<sub>ΔH</sub> = 2.26 (the mean of its symmetric copies is 2.18 ± 0.01) and a peaking factor F<sub>Q</sub> = 3.46, so the hottest pin peaks at 104 W/cm. This pin sits on the edge of a peripheral assembly, next to an empty core corner filled with water. We modeled its subchannel with the Dittus–Boelter heat transfer correlation [10] and IAPWS water viscosity and conductivity [6], [7], with no credit for mixing between subchannels. At full power the hot-channel outlet is 599.4 K, 18.5 K below saturation, and the fuel centerline peaks at 1766 K at z = −13 cm. We scaled the gap conductance so that the average pin sits at the 900 K fuel temperature of our OpenMC model; the open 84 μm helium gap alone would give 654 K. Subcooled nucleate boiling occurs on the hottest pin between z = −29 and +33 cm [11], and departure from nucleate boiling was not evaluated. We chose inlet and outlet temperatures of 555/575 K because 545/585 K would put the hot-channel outlet at 624 K, above saturation, already at full power. Table 12 compares the baseline with the acceptance criteria.

**[Figure 12: `results/ulohs_power.png` (top) and `results/ulohs_temperatures.png` (bottom)]**

*Figure 12. ULOHS with no scram and 10 t of primary water: (top) fission power relative to P<sub>0</sub>; (bottom) fuel, coolant, inlet, outlet and hot-channel outlet temperatures.*

**[Figure 13: `results/ulohs_reactivity.png` (top) and `results/ulohs_precursors.png` (bottom)]**

*Figure 13. ULOHS with no scram and 10 t of primary water: (top) total reactivity and its coolant and Doppler parts; (bottom) the six delayed-neutron precursor groups relative to their initial values.*

*Table 12. Baseline ULOHS (10 t) compared with the acceptance criteria.*

| Criterion | Result | Limit | Status |
|---|---|---|---|
| C1: No return to power | ρ(t) ≤ 0 for all t > 0; fission power never above P<sub>0</sub> | ρ ≤ 0 | Pass |
| C2: Fuel below melting | 1766 K at t = 0; the fuel only cools during the transient | 3113 K | Pass (1347 K margin) |
| C3: Coolant below saturation | Hot-channel outlet 599.4 K at t = 0, its highest value; all temperatures then settle at 574.9 K | 617.94 K | Pass (18.5 K margin) |

### 5.6 Sensitivity

The final temperature depends mostly on how much water absorbs the heat released after the heat sink is lost, which is an assumption rather than a design value. Table 13 varies the primary water mass together with the other inputs that affect the result. The pump-heat cases add a constant heat Q<sub>pump</sub> to the right side of Eq. (12).

*Table 13. Final temperature of the primary water.*

| Case | Final temperature (K) |
|---|---|
| Baseline, 10 t of primary water | 574.9 |
| 2 t | 598.9 |
| 5 t | 580.6 |
| 20 t | 572.7 |
| Primary-pump heat 50 kW / 100 kW | None: the core outlet reaches T<sub>sat</sub> after 16.0 h / 8.0 h |
| Heat sink lost over 30 s instead of instantly | 574.9 |
| Constant coefficients α<sub>f</sub> and α<sub>c</sub> instead of Eq. (9) | 574.8 |
| β<sub>eff</sub>, Λ, fuel and coolant feedback each ±1σ | within 0.13 K of the baseline |

Criteria C1 and C2 are met in every case. C3 is met in every case without pump heat, always with the smallest margin, 18.5 K, in the hot channel at t = 0; with 2 t of water the end state is 24 K hotter but still 19 K below saturation. Primary-pump heat is the only heat source left once fission stops, so with the pumps running the water would reach saturation after 8 to 16 h. The kinetics parameters and their uncertainties hardly matter, because the outcome is set by the feedback and the heat capacity of the primary water.

### 5.7 Limitations

The PRKE assume that the neutron flux keeps one fixed shape while its magnitude changes. In this transient no rods move and every assembly receives water at the same inlet temperature, so the disturbance is nearly uniform across the core. It is not uniform along the core height. As fission stops, the temperature rise across the core collapses from 20 K to almost zero, so the bottom of the core (555 K → about 575 K) loses much more water density than the top, which stays near 575 K. Because the power peaks low in our core, at z = −11 cm, below the regulating bank, the flux will shift upward, which a fixed-shape model cannot follow. Our OpenMC coefficients also come from uniform changes of the water temperature, so their weighting is approximate. A one-dimensional axial kinetics model would be needed to quantify this effect.

The thermal model is also simplified. The fuel, the core coolant and the rest of the loop are each represented by a single node; the pressurizer, relief valves and any boiling are not modeled; and the analysis covers BOL only. Decay heat is not included, as in the course point-kinetics model, so the 574.9 K end state marks the end of the point-kinetics transient rather than a long-term plant state: after fission stops, decay heat would keep warming the primary water.

---

## References to add

[5] W. Wagner et al., "The IAPWS Industrial Formulation 1997 for the Thermodynamic Properties of Water and Steam," J. Eng. Gas Turbines Power, vol. 122, pp. 150–184, 2000.
[6] M. L. Huber et al., "New International Formulation for the Viscosity of H<sub>2</sub>O," J. Phys. Chem. Ref. Data, vol. 38, pp. 101–125, 2009.
[7] M. L. Huber et al., "New International Formulation for the Thermal Conductivity of H<sub>2</sub>O," J. Phys. Chem. Ref. Data, vol. 41, 033102, 2012.
[8] J. K. Fink, "Thermophysical properties of uranium dioxide," J. Nucl. Mater., vol. 279, pp. 1–18, 2000.
[9] SCDAP/RELAP5/MOD3.3 Code Manual, Vol. 4: MATPRO, NUREG/CR-6150, Rev. 2, 2001.
[10] F. W. Dittus and L. M. K. Boelter, "Heat transfer in automobile radiators of the tubular type," Univ. Calif. Publ. Eng., vol. 2, pp. 443–461, 1930.
[11] W. H. Jens and P. A. Lottes, "Analysis of heat transfer, burnout, pressure drop and density data for high-pressure water," ANL-4627, Argonne National Laboratory, 1951.
[12] Y. Nauchi and T. Kameyama, "Development of calculation technique for iterated fission probability and reactor kinetic parameters using continuous-energy Monte Carlo method," J. Nucl. Sci. Technol., vol. 47, pp. 977–990, 2010.
[13] P. Virtanen et al., "SciPy 1.0: fundamental algorithms for scientific computing in Python," Nat. Methods, vol. 17, pp. 261–272, 2020.
[14] D. Reilly et al., Passive Nondestructive Assay of Nuclear Materials, NUREG/CR-5550, 1991.

## Sources

| Numbers | File |
|---|---|
| Scenario, criteria, β<sub>i</sub>, λ<sub>i</sub>, Λ, feedback fits and runs, plant inputs, hot-channel factors | `pk_inputs.json` |
| Critical depth, k<sub>eff</sub>, bank worths, differential worth | `openmc_hfp900/critical_state.json` (from `summary.json`, `final_critical/result.json`) |
| Baseline transient, masses, time constants, hot channel | `results/ulohs_analysis.json` |
| Sensitivity values | `results/ulohs_sensitivity.md` |
| Verification counts and values | `results/verification.json`, `results/sanity_checks.json` |
| Coolant rise and reactivity at 60 s, inlet temperature at 300 s | rerun of the baseline with `pk_solver.py` (dense output) |
