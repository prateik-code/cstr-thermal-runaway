# Python Model of Thermal Runaway in a Non-Isothermal Continuous-Stirred Tank Reactor(CSTR)
 
## A simulation model of thermal runaway in a CSTR conducting the decomposition of Hydrogen Peroxide(H₂O₂)

Developed using Python (`scipy.integrate.solve_ivp`, `numpy`, `matplotlib`). 

**[Read the Full Technical Brief & Safety Analysis (PDF)](cstr_technical_brief.pdf)**
## Problem Overview

In exothermic liquid-phase processes—ranging from industrial peroxide synthesis to continuously replenished semiconductor wet-chemical wafer cleaning baths (such as RCA $\text{SC-1}$ and $\text{SC-2}$ mixtures)—there is a severe risk of thermal runaway when internal heat generation outpaces boundary cooling. This instability arises from the competition between two competing thermal mechanisms:

* **Exponential heat generation** governed by the Arrhenius equation:
  $$k(T) = A \exp\left(-\frac{E_a}{RT}\right)$$
* **Linear heat removal** through the external cooling jacket:
  $$\dot{Q}_{\text{cooling}} = \frac{UA(T - T_{\text{cool}})}{V}$$

This coupled mass-and-energy balance also represents the canonical Semenov thermal runaway framework used to model Arrhenius self-heating in electrochemical energy storage systems, such as exothermic Solid Electrolyte Interphase (SEI) decomposition in lithium-ion cells and thermal management loops in circulating redox flow reservoirs.


## Governing Equations

### 1. Mass Balance Equation(conservation of species mass)
Accumulation  = Inflow - Outflow - Reaction Consumption
$$
\frac{dC_A}{dt} = \frac{q}{V}(C_{A0} - C_A) - k(T) C_A
$$
Where:


$\frac{q}{V}(C_{A0})$(Inflow): The rate at which H₂O₂ enters the reactor from the stream of feed solution


$\frac{q}{V}(C_A)$(Outflow) : The rate at which H₂O₂ is carried out through the drain at the tank's current concentration.


$k(T) C_A$ (Chemical Consumption): The rate of H₂O₂ destroyed by decomposition(first order)


Note: $\frac{V}{q}$ is the residence time(average number of minutes for which the fluid element is in the vessel)


### 2. Energy Balance Equation(conservation of thermal energy)
Accumulation = Inflow - Outflow + Generation - Cooling
$$
\frac{dT}{dt} = \frac{q}{V}(T_{\text{feed}} - T) + \frac{(-\Delta H) \cdot k(T) C_A}{\rho C_p} - \frac{UA(T - T_{\text{cool}})}{\rho C_p V}
$$

Where:


$ \frac{q}{V}(T_{\text{feed}} - T) $ (Sensible Flow): The net temperature change from cold fluid entering at $T_{\text{feed}}$ and hot fluid leaving at the current reactor temperature at T


$ \frac{(-\Delta H) \cdot k(T) C_A}{\rho C_p} $ (Reaction Heat Generation): The heat that is released per liter by the exothermic cycle. The negative sign is present as $ \Delta H $ is negative for exothermic reactions so adding the negative sign gives a positive temperature rise.
.


$ \frac{UA(T - T_{\text{cool}})}{\rho C_p V} $ (Cooling Jacket Dissipation): Heat conducted across the steel wall into the cooling fluid according to Newton's Law of Cooling.


$ \rho C_p $ (Thermal Inertia): The volumetric heat capacity of water that resists rapid temperature shifts(4184 J/(L $ \cdot $ K))

### 3. Coupling Mechanism (Arrhenius Law)
$$
  k(T) = A \exp\left(-\frac{E_a}{RT}\right)
  $$

The Mass Balance needs k(T), which depends on the current temperature from the Energy Balance

The Energy Balance needs the reaction rate($k(T) C_A$), which depends on the concentration from the Mass Balance.

The mutual coupling is why the differential equations are non-linear and require numerical integration(using solve_ivp).

## System Parameters & Operating Conditions

| Parameter | Math Symbol | Python Variable | Value | Units | Physical Significance |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Reactor Working Volume** | $V$ | `Volume` | $100.0$ | $\text{L}$ | Liquid holdup inside the vessel |
| **Volumetric Flow Rate** | $q$ | `flow_rate` | $10.0$ | $\text{L/min}$ | Feed throughput ($\tau = V/q = 10\text{ min}$) |
| **Inlet Peroxide Concentration** | $C_{A0}$ | `C_H2O2` | $5.0$ | $\text{mol/L}$ | Aqueous feed concentration of $H_2O_2$ |
| **Feed Inlet Temperature** | $T_{\text{feed}}$ | `T_feed` | $298.15$ | $\text{K}$ | Ambient feed stream temperature ($25^\circ\text{C}$) |
| **Pre-exponential Factor** | $A$ | `A_factor` | $2.0 \times 10^{11}$ | $\text{min}^{-1}$ | Kinetic collision frequency factor |
| **Arrhenius Temperature Ratio** | $E_a / R$ | `Ea_dividedby_R` | $9000.0$ | $\text{K}$ | Temperature sensitivity parameter |
| **Enthalpy of Decomposition** | $\Delta H$ | `delta_H` | $-98200.0$ | $\text{J/mol}$ | Exothermic heat released per mole $H_2O_2$ |
| **Volumetric Heat Capacity** | $\rho C_p$ | `rho_c` | $4184.0$ | $\text{J/(L}\cdot\text{K)}$ | Matrix thermal inertia ($\text{density} \times C_p$) |
| **Jacket Heat Transfer Product** | $UA$ | `UA` | $3000.0$ | $\text{J/(min}\cdot\text{K)}$ | Overall cooling capacity |
| **Coolant Jacket Temperature** | $T_{\text{cool}}$ | `T_coolant` | $290.00$ | $\text{K}$ | Temperature of external cooling fluid ($16.85^\circ\text{C}$) |

### Initial Conditions & Simulation Settings
* **Initial State Vector (`initial_state`):** $[C_A(0), T(0)] = [0.0\text{ mol/L}, 298.15\text{ K}]$ (tank initially contains pure water at room temperature)
* **Simulation Horizon (`time_span`):** $0$ to $60\text{ minutes}$ across $600$ time points
* **Solver Method:** Explicit Runge-Kutta 4th/5th order (`RK45` via `scipy.integrate.solve_ivp`)

## How To Run It
### Getting Started & Execution

### Prerequisites
* Python 3.9+
* Required scientific packages: `numpy`, `scipy`, `matplotlib`

### 1. Clone the Repository
```bash
git clone https://github.com/prateik-code/cstr-thermal-runaway.git
cd cstr-thermal-runaway
```
### 2. Install Dependencies
```bash
pip install numpy scipy matplotlib
```

### 3. Run the Simulation
```bash
python cstr_simulation.py
```
---

---

## Simulation Results & Dynamic Response

![CSTR Dynamic Response](cstr_dynamics_plot.png)

### 1. Induction & Peroxide Accumulation ($0 \le t \le 16\text{ min}$)
* **Slow Initial Kinetics:** Starting at room temperature ($T(0) = 298.15\text{ K}$), the initial reaction rate constant $k(T)$ is low. Incoming reactant enters at $C_{A0} = 5.0\text{ mol/L}$ significantly faster than it can decompose.
* **Inventory Buildup:** Unreacted hydrogen peroxide accumulates continuously inside the vessel, reaching a dangerous peak concentration of $3.2\text{ mol/L}$ around minute $16$. During this induction phase, the reactor temperature rises gradually from $298.15\text{ K}$ to $\sim 320\text{ K}$.

### 2. The Thermal Runaway Spike ($t \approx 17.5\text{ to } 19\text{ min}$)
* **The Arrhenius Tipping Point:** Around $17.5\text{ minutes}$, the core temperature surpasses $\sim 330\text{ K}$. At this point, exponential heat generation outpaces the linear heat removal capacity of the jacket ($UA(T - T_{\text{cool}})$).
* **Thermal Explosion:** The accumulated $3.2\text{ mol/L}$ reservoir of $H_2O_2$ rapidly decomposes. Core temperature rises almost vertically from $325\text{ K}$ to nearly $395\text{ K}$ in less than two minutes, reaching temperatures much higher than the aqueous boiling limit of $373.15\text{ K}$ ($100^\circ\text{C}$).
**Materials Processing & Battery Parallel:** In a semiconductor wet bench, crossing this thermal threshold triggers rapid oxidant exhaustion, uncontrolled silicon oxide etch-rate drift, and vapor-evolution hazards—directly mirroring the exothermic electrolyte and SEI decomposition cascades seen in battery thermal runaway.

### 3. Reactant Depletion & Upper "Ignited" Steady State ($t > 20\text{ min}$)
* **Flash Consumption:** Reactant concentration plummets from $3.2\text{ mol/L}$ to virtually zero ($\approx 0.02\text{ mol/L}$) as the decomposition rate becomes nearly instantaneous.
* **High-Temperature Plateau:** With the inventory exhausted, the system transitions to an ignited upper steady-state branch. Fresh incoming peroxide decomposes immediately upon entering, sustaining an elevated vessel temperature around $406\text{ K}$ ($133^\circ\text{C}$) where jacket cooling and outflow heat losses finally balance fresh feed generation.

---

## Process Safety & Engineering Takeaways

* **False Sense of Security During Induction:** The long induction period ($\sim 16\text{ minutes}$) illustrates why thermal runaways are industrially hazardous. The slow initial temperature rise gives operators a false impression of stability while reactant inventory silently accumulates to critical levels.
* **Boiling & Overpressurization Risk:** Reaching $406\text{ K}$ means a real aqueous system would violently boil, generating rapid steam and non-condensable oxygen gas ($O_2$), risking catastrophic vessel overpressurization if relief vents are undersized.

* **Safety Recommendations:**
  1. **Early Trigger Interlocks:** Emergency shutdown protocols cannot wait for boiling temperatures; automated emergency feed shutoffs must trigger early during the induction curve (e.g., if $T > 325\text{ K}$ or if $\frac{dT}{dt} > 2.0\text{ K/min}$)—the same rate-of-rise detection principle used in Battery Management Systems (BMS) and semiconductor wet-bench process controllers to arrest thermal runaway before ignition.
  2. **Increased Heat Transfer Margin:** The baseline jacket capacity ($UA = 3000\text{ J/(min}\cdot\text{K)}$) is insufficient to prevent ignition under this feed rate. Preventing runaway requires either pre-cooling the feed, lowering feed concentration, or expanding heat exchange area.

## References

1. **Fogler, H. S.** (2016). *Elements of Chemical Reaction Engineering* (5th ed.). Prentice Hall. (Chapter 8: Steady-State Nonisothermal Reactor Design & Multiple Steady States).
2. **Levenspiel, O.** (1999). *Chemical Reaction Engineering* (3rd ed.). John Wiley & Sons.
3. **NIST Chemistry WebBook**. *Hydrogen Peroxide Decomposition Thermochemistry & Reaction Kinetics*, SRD 69.
4. **Kern, W. (Ed.)** (2018). *Handbook of Semiconductor Wafer Cleaning Technology* (2nd ed.). William Andrew / Elsevier.
5. **Spotnitz, R., & Franklin, J.** (2003). Abuse behavior of high-power, lithium-ion cells. *Journal of Power Sources*, 113(1), 81–100.
---

## License

Distributed under the MIT License. See `LICENSE` for more information.