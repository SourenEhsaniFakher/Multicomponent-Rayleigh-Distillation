# Multicomponent Rayleigh Distillation

An academic chemical engineering project by **Souren Ehsani Fakher**, Sharif University of Technology (Advanced Numerical Methods, Fall 2026).

A standalone Python simulation of differential batch distillation of multicomponent hydrocarbon mixtures, coupling material balances with non-ideal vapor–liquid equilibrium using the Peng–Robinson equation of state.

## Model and numerical methods

- Peng–Robinson EOS with analytic fugacity and partial molar volume derivatives.
- Damped Newton iteration for multicomponent bubble-point equilibrium.
- Implicit three-stage Gauss collocation for receiver-volume-based Rayleigh balances.
- Grid refinement (100 and 200 steps), sixth-order finite-difference sensitivities, and an independent DOP853 integration check.
- Tangent-plane distance (TPD) and receiver bubble-temperature checks for phase stability.

| Feed | Components | Absolute pressure (bar) |
| --- | ---: | ---: |
| Natural gasoline | 9 | 1.01325 |
| Naphtha | 10 | 1.01325 |
| LPG | 4 | 15.00 |
| Kerosene | 10 | 1.01325 |

## Run the simulation

Python 3.10+ and NumPy, SciPy, and Matplotlib are required. The feed and property data are embedded; no external data download is required.

```bash
python -m pip install -r requirements.txt
python Rayleigh_Project_Final.py
```

The program creates a `Rayleigh_Results/` directory alongside the script, containing temperature–recovery curves, composition sensitivity plots, CSV tables, JSON convergence histories, and detailed mathematical explanations. For a shorter run, use `--skip-reference` (omits the independent DOP853 check).

## Scientific findings and limitations

The recorded baseline results indicate that the early natural-gasoline receiver is not a stable homogeneous liquid at 15 °C. Its formal liquid-root path reaches the receiver bubble-temperature crossing near 11.21 cm³ (10.65% volume recovery). Its entire calculated curve is therefore conditional on the liquid-root assumption; the crossing does not validate the preceding path.

The 200-step integration was cross-checked against DOP853 in the recorded baseline runs. Agreement is evidence of numerical consistency, not experimental validation. The atmospheric-pressure curves are simulated D86-style curves, not ASTM D86 measurements, and the LPG result is a pressurized analogue.

## Documentation

- [Mathematical formulation and recorded results](Project_Explanation_EN.md)
- [Thermophysical data provenance](DATA_PROVENANCE.md)

Core data source: ChemSep v8.3, as distributed with DWSIM. See data provenance for details and source attribution.
