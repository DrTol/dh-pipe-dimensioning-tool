# District Heating Pipe Dimensioning Tool in Python

**Open-source Python tool for hydraulic pipe sizing of radial district heating networks using Darcy-Weisbach pressure loss, Colebrook friction factors, simultaneity factors, catalogue-based diameter selection, service-pipe sizing, CSV inputs, Excel outputs, and QGIS-supported network preparation.**

This repository provides a transparent engineering workflow for **district heating pipe dimensioning** at planning and pre-design stage. It is intended for branched, single-source district heating networks where pipe diameters must be selected from a discrete catalogue while respecting a permissible linear pressure-loss criterion derived from available pump differential pressure and the critical network route.

The tool is particularly relevant to **low-temperature district heating (LTDH), 4th-generation district heating (4GDH), renewable heat integration, waste-heat networks, geothermal district heating, heat-pump-based district energy systems, and early-stage thermal-infrastructure planning**.

[![ko-fi](https://ko-fi.com/img/githubbutton_sm.svg)](https://ko-fi.com/F2F01JB1KE)

## What the tool does

The current implementation performs the following workflow:

1. reads network, service-connection, design-load, temperature, pump-head, and pipe-catalogue data from CSV files;
2. checks that the main distribution network can be interpreted as a **single-source radial tree**;
3. identifies terminal leaf nodes and reconstructs source-to-leaf routes;
4. determines the longest route in terms of main-pipe length;
5. calculates the permissible linear pressure-loss gradient from the available hydraulic head;
6. aggregates downstream consumers on every main-pipe segment;
7. applies simultaneity factors to space-heating and domestic-hot-water loads;
8. converts thermal design loads to mass flow from the specified supply and return temperatures;
9. evaluates Reynolds number and Darcy friction factor;
10. calculates pipe pressure loss using a Darcy-Weisbach formulation;
11. selects the smallest catalogue inner diameter satisfying the permissible pressure gradient;
12. dimensions service pipes independently using the same hydraulic criterion; and
13. exports the dimensioned network, service pipes, original node data, input data, and metadata to one Excel workbook.

A separate topology utility, <code>diagnose_cycles.py</code>, supports QA of the radial-network assumption.

## Intended engineering use

This repository is designed primarily for:

- conceptual and pre-design sizing of district heating distribution networks;
- low-temperature and ultra-low-temperature district heating studies;
- 4GDH network planning;
- geothermal and shallow-geothermal district heating concepts;
- industrial waste-heat distribution;
- heat-pump-based heat networks;
- renewable district heating feasibility studies;
- comparison of pipe catalogues and design temperature levels;
- research studies on network topology, simultaneity, and pipe sizing;
- GIS/QGIS-assisted district heating planning; and
- reproducible academic or engineering workflows where the sizing logic should remain inspectable.

It is deliberately a **reduced-complexity steady-state dimensioning tool**, rather than a full hydraulic network simulator.

## Scientific and hydraulic formulation

### 1. Thermal load to design mass flow

The tool considers separate reference loads for:

- space heating, Q<sub>SH</sub>; and
- domestic hot water, Q<sub>DHW</sub>.

For each load component, the reference mass flow is determined from the corresponding supply/return enthalpy difference:

```math
\dot{m}
=
\frac{Q}
{h(T_{\mathrm{s}})-h(T_{\mathrm{r}})}.
```

In the current implementation, water specific enthalpy is represented by the linearized relation

```math
h(T)
=
4.18683\,T + 0.079769
\qquad [\mathrm{kJ/kg}],
```

with temperature T expressed in °C.

Because 1 kW = 1 kJ/s, dividing the thermal load in kW by the specific enthalpy difference in kJ/kg directly gives mass flow in kg/s.

The code permits different return temperatures for space heating and DHW:

- <code>Return_Temperature_sh_degC</code>
- <code>Return_Temperature_dhw_degC</code>

This allows the two design-flow contributions to be evaluated independently before aggregation.

### 2. Simultaneity factors

The design flow on a main-pipe segment depends on the number of downstream reference consumers, denoted here by N.

For space heating, the implemented simultaneity factor is

```math
SF_{\mathrm{SH}}
=
0.62+\frac{0.38}{N}.
```

The corresponding diversified space-heating mass flow is

```math
\dot{m}_{\mathrm{SH,seg}}
=
\dot{m}_{\mathrm{SH,ref}}\,
SF_{\mathrm{SH}}\,
N.
```

For domestic hot water, the code uses

```math
SF_{\mathrm{DHW}}
=
\frac{A N + B\sqrt{N}+C}
{\left(A+B+C\right)N},
```

with coefficients selected according to the <code>substation_type</code> argument:

| Substation type | Interpretation in code | A | B | C |
|---|---|---:|---:|---:|
| 0 | with storage | 1.19 | 1.5 | 0.3 |
| 1 | without storage | 1.19 | 18.0 | 13.1 |

The main-pipe design mass flow is then

```math
\dot{m}_{\mathrm{seg}}
=
\dot{m}_{\mathrm{SH,ref}}\,
SF_{\mathrm{SH}}\,N
+
\dot{m}_{\mathrm{DHW,ref}}\,
SF_{\mathrm{DHW}}\,N.
```

These simultaneity relationships are empirical design assumptions inherited from the earlier dimensioning methodology. Users applying the tool to other building stocks, countries, consumer types, or operating philosophies should review whether alternative diversity models are more appropriate.

### 3. Radial-network flow aggregation

The main network is represented as directed edges:

<code>pre_node → suc_node</code>.

For a valid radial network:

- there must be exactly one source;
- each successor node may have only one predecessor;
- every downstream node must have a valid chain back to the source; and
- cycles are not permitted.

The number of reference consumers connected through each pipe is obtained by tracing every leaf back to the source and accumulating the <code>ref_build</code> values of the downstream service connections.

This topology-based aggregation is one of the key distinctions between a simple pipe calculator and a network dimensioning workflow: the design flow of an upstream pipe reflects the diversified demand of all consumers hydraulically downstream of that segment.

## Critical route and permissible pressure gradient

The source-to-leaf path lengths are calculated from the main-pipe segment lengths. The implemented critical length is the maximum of these path lengths:

```math
L_{\mathrm{crit}}
=
\max_j
\left(
\sum_{i\in \mathcal{P}_j} L_i
\right),
```

where P<sub>j</sub> is the main-pipe path from the source to leaf j.

The available differential pressure for the distribution network is

```math
\Delta p_{\mathrm{net,avail}}
=
\Delta p_{\mathrm{pump}}
-
\Delta p_{\mathrm{consumer}}.
```

The target maximum linear pressure gradient is then

```math
\left(\frac{\Delta p}{L}\right)_{\max}
=
\frac{
\Delta p_{\mathrm{pump}}
-
\Delta p_{\mathrm{consumer}}
}{
L_{\mathrm{crit}}
}.
```

The current code applies this permissible gradient to every main and service pipe when selecting a diameter.

### Important interpretation of the pressure-head convention

The implementation calculates the target gradient using the **listed main-pipe route length**. It does not automatically double the route length to represent separate supply and return pipes, nor does it explicitly reconstruct a return network.

Therefore, the user must ensure that:

- the pump-head value;
- the end-user differential-pressure allowance; and
- the way pipe lengths are represented

are mutually consistent with the intended hydraulic convention.

For detailed design, this assumption should be checked against the actual supply/return layout and pump duty definition.

## Reynolds number and flow regime

For a circular pipe with inner diameter D, the Reynolds number is calculated as

```math
Re
=
\frac{4\dot{m}}
{\pi D\mu},
```

where:

- ṁ is mass flow [kg/s];
- D is inner diameter [m]; and
- μ is dynamic viscosity [Pa·s].

The current implementation uses fixed water properties representative of approximately 70 °C:

| Property | Value used in code |
|---|---:|
| Density, ρ | 977.74 kg/m³ |
| Dynamic viscosity, μ | 0.0004024 Pa·s |
| Gravitational acceleration, g | 9.80665 m/s² |

For laminar flow,

```math
f = \frac{64}{Re}
\qquad
(0 < Re < 2300).
```

For higher Reynolds numbers, the code uses an iterative **Clamond solution of the Colebrook equation**.

## Darcy-Weisbach friction and Colebrook equation

The hydraulic resistance is based on the Darcy-Weisbach relationship. In conventional velocity form,

```math
\Delta p
=
f\,
\frac{L}{D}\,
\frac{\rho v^2}{2}.
```

Using

```math
v
=
\frac{4\dot{m}}
{\rho\pi D^2},
```

the pressure loss can equivalently be expressed in terms of mass flow.

For turbulent flow, the Darcy friction factor is based on the Colebrook relation:

```math
\frac{1}{\sqrt{f}}
=
-2\log_{10}
\left(
\frac{\varepsilon/D}{3.7}
+
\frac{2.51}{Re\sqrt{f}}
\right),
```

where ε/D is relative roughness.

Rather than solving this implicit equation with a generic iterative root finder, the code implements the efficient method proposed by **Didier Clamond**. The <code>friction_iters</code> argument controls the number of refinement iterations and defaults to 2.

## Catalogue-based pipe selection

Pipe sizes are not continuously optimized. The tool evaluates the available catalogue in ascending order of inner diameter and selects the **first diameter** satisfying

```math
\frac{\Delta p_i}{L_i}
\le
\left(\frac{\Delta p}{L}\right)_{\max}.
```

Therefore, within the supplied catalogue, the selected pipe is the smallest diameter satisfying the implemented pressure-gradient condition.

If no catalogue pipe satisfies the criterion, the current implementation falls back to the **largest available catalogue diameter**. This should be treated as a warning condition in engineering interpretation, because it does not prove that the hydraulic requirement has been met.

### What the current selector does not enforce

The present version does **not** independently enforce:

- a minimum or maximum water velocity;
- a maximum Reynolds number;
- a noise criterion;
- cavitation limits;
- minimum residual pressure at every node;
- local fitting/valve pressure losses;
- elevation/static-head effects; or
- pump efficiency or pump optimization.

These are useful extensions for detailed network design but are outside the current selection logic.

## Service-pipe dimensioning

Each service connection is dimensioned separately using:

- its own <code>ref_build</code>;
- its own service-pipe length;
- the same SH and DHW design-flow methodology;
- the same pipe catalogue; and
- the same permissible linear pressure-gradient criterion used for the main network.

Service-pipe pressure loss is therefore **not currently added to the main source-to-consumer route when establishing the critical route**. Users performing detailed pressure-budget calculations should account for this distinction.

## Pipe catalogue

The supplied <code>pipe_catalogue.csv</code> contains:

- pipe type;
- nominal diameter;
- external diameter;
- wall thickness;
- inner diameter; and
- absolute roughness.

Only <code>InnerDiameter_mm</code> and <code>Roughness_mm</code> are required by the current hydraulic sizing routine.

If no catalogue file is available, the script falls back to an internal diameter list from 20 to 300 mm with a default roughness of 0.1 mm.

Because diameter selection is discrete, the catalogue itself is part of the engineering design assumption.

## Input files

The script expects the following files in the working directory.

### <code>input-data.csv</code>

Semicolon-separated, one design row:

| Column | Meaning |
|---|---|
| <code>Space_Heating_kW</code> | Reference space-heating design load per end user |
| <code>Domestic_Hot_Water_kW</code> | Reference DHW design load per end user |
| <code>Supply_Temperature_degC</code> | Network design supply temperature |
| <code>Return_Temperature_sh_degC</code> | Return temperature used for SH design flow |
| <code>Return_Temperature_dhw_degC</code> | Return temperature used for DHW design flow |
| <code>Pump_Head_Lift_bar</code> | Available pump differential pressure |
| <code>End-User_Differential_Pressure_bar</code> | Differential-pressure allowance reserved for the consumer/substation |

### <code>pipe_segments.csv</code>

| Column | Meaning |
|---|---|
| <code>id</code> | Pipe-segment identifier |
| <code>pre_node</code> | Upstream node |
| <code>suc_node</code> | Downstream node |
| <code>length_m</code> | Main-pipe segment length [m] |

### <code>nodes.csv</code>

At minimum:

| Column | Meaning |
|---|---|
| <code>id</code> | Node identifier |

### <code>service_pipes.csv</code>

| Column | Meaning |
|---|---|
| <code>id</code> | Service-pipe identifier |
| <code>node_connc</code> | Main-network node to which the service is connected |
| <code>ref_build</code> | Number of reference buildings/end users represented by the service |
| <code>length_m</code> | Service-pipe length [m] |

### <code>pipe_catalogue.csv</code>

Required hydraulic columns:

| Column | Meaning |
|---|---|
| <code>InnerDiameter_mm</code> | Hydraulic inner diameter [mm] |
| <code>Roughness_mm</code> | Absolute roughness [mm] |

Additional catalogue columns are preserved but are not currently used by the sizing calculation.

## QGIS and spatial workflow

The repository includes <code>CaseArea.qgz</code> to support spatial inspection of the example network.

A practical GIS-to-Python workflow is:

1. prepare or digitize the network topology in QGIS;
2. assign unique node IDs;
3. orient pipe segments from source toward consumers;
4. calculate or export segment lengths;
5. export the main pipes, nodes, and service connections to the required CSV structure;
6. run <code>diagnose_cycles.py</code>;
7. correct cycles, multiple predecessors, disconnected paths, or ID inconsistencies;
8. run the dimensioning script; and
9. join the resulting selected diameters back to the GIS layer using pipe IDs.

This makes the tool suitable for early-stage spatial district-heating planning without embedding a GIS dependency in the hydraulic calculation itself.

## Repository structure

~~~text
.
├── pipe-dimensioning-tool.py   # Main hydraulic sizing workflow
├── diagnose_cycles.py          # Radial-topology / cycle diagnostic
├── input-data.csv              # Global design loads, temperatures and pressure data
├── nodes.csv                   # Node identifiers
├── pipe_segments.csv           # Directed main-network segments
├── service_pipes.csv           # Service connections and reference-building counts
├── pipe_catalogue.csv          # Available diameters and roughness values
├── CaseArea.qgz                # QGIS example project
├── LICENSE                     # MIT License
└── README.md
~~~

## Requirements

The current script requires:

~~~text
Python 3.9+
pandas
openpyxl
~~~

The standard-library modules <code>math</code>, <code>pathlib</code>, and <code>typing</code> are also used.

NumPy is **not required by the current main script**.

Install the required packages with, for example:

~~~bash
python -m pip install pandas openpyxl
~~~

or install them through Conda in an existing scientific Python environment.

## How to run

Clone the repository:

~~~bash
git clone https://github.com/DrTol/dh-pipe-dimensioning-tool.git
cd dh-pipe-dimensioning-tool
~~~

First check the radial topology:

~~~bash
python diagnose_cycles.py
~~~

Then run the dimensioning workflow:

~~~bash
python pipe-dimensioning-tool.py
~~~

By default, the script reads the CSV files from the current working directory and writes:

~~~text
dimensioning_results.xlsx
~~~

## Output workbook

The Excel output contains:

| Sheet | Content |
|---|---|
| <code>InputData</code> | Original global design input row |
| <code>PipeList</code> | Main-pipe data plus <code>Selected_D_mm</code> |
| <code>NodeList</code> | Original node table |
| <code>ServicePipes</code> | Service-pipe data plus <code>Selected_D_mm</code> |
| <code>Meta</code> | Critical route length, permissible pressure gradient, source node, and number of leaves |

The <code>Meta</code> sheet includes:

- <code>critical_length_m</code>
- <code>max_pressure_gradient_bar_per_m</code>
- <code>source_node</code>
- <code>n_leaves</code>

## Topology checker

Run:

~~~bash
python diagnose_cycles.py
~~~

The diagnostic script checks for:

- exactly one source;
- self-loops;
- nodes with multiple incoming main-pipe segments;
- directed cycles reachable from the source; and
- broken predecessor chains back to the source.

The dimensioning code itself also rejects multiple predecessors and detects cycles/broken paths during route tracing.

For robust project use, spatial and tabular IDs should still be independently checked before dimensioning.

## Design assumptions

The current version assumes:

- one heat source;
- a directed branched/tree main network;
- steady-state peak-design hydraulics;
- one global supply temperature;
- separate global SH and DHW return temperatures;
- reference building loads specified per end user;
- consumer diversity represented through the implemented simultaneity equations;
- constant water properties in the hydraulic calculation;
- full circular pipes;
- Darcy-Weisbach friction;
- laminar friction factor 64/Re;
- turbulent friction factor obtained through the Clamond solution of Colebrook;
- discrete diameter selection from a user-supplied catalogue; and
- main and service pipes dimensioned as separate classes.

## Current limitations

The repository is suitable for **planning and methodological studies**, but it is not a complete detailed-design hydraulic solver.

The current implementation does not model:

- meshed or looped district-heating networks;
- multiple sources or bidirectional network operation;
- hydraulic balancing between parallel routes;
- nodal pressure solution throughout the network;
- explicit supply-and-return network pairs;
- terrain elevation or hydrostatic pressure;
- local losses from bends, tees, valves, heat meters, strainers, or substations;
- control-valve authority;
- pump curves, variable-speed pump operation, or pump efficiency;
- velocity-based pipe-selection constraints;
- thermal heat loss from buried pipes;
- supply-temperature decay along the network;
- transient demand or dynamic hydraulics;
- pressure-dependent consumer behaviour;
- temperature-dependent density/viscosity during the simulation;
- glycol or other heat-transfer fluids; or
- economic optimization of CAPEX, pumping energy, or lifecycle cost.

For detailed design, the results should therefore be verified with a hydraulic model that resolves the complete pressure network and project-specific design constraints.

## Research and engineering extensions

The repository is intentionally transparent so that the assumptions can be inspected and extended. Technically relevant development directions include:

- simultaneous pressure-gradient and velocity constraints;
- explicit supply/return route pressure budgets;
- local-loss coefficients;
- temperature-dependent water properties;
- thermal pipe-loss models;
- pump-energy calculations;
- economic pipe-size optimization;
- lifecycle cost and pumping-cost trade-offs;
- multi-source and meshed-network hydraulics;
- integration with GeoPandas/QGIS workflows;
- automated GIS topology validation;
- scenario analysis for 4GDH and 5GDHC concepts; and
- validation against commercial hydraulic tools or measured district-heating data.

Research groups, utilities, engineering companies, and students working on related district-heating network problems are welcome to use the repository, compare results, report reproducible cases, and propose technically documented improvements through GitHub issues or pull requests.

## Scientific references

The underlying district-heating dimensioning approach is related to:

**Tol, H. I. (2015).** *District Heating in Areas with Low Energy Houses – Detailed Analysis of District Heating Systems Based on Low Temperature Operation and Use of Renewable Energy.* PhD thesis, Technical University of Denmark.  
[https://orbit.dtu.dk/en/publications/district-heating-in-areas-with-low-energy-houses-detailed-analysi](https://orbit.dtu.dk/en/publications/district-heating-in-areas-with-low-energy-houses-detailed-analysi/)

**Tol, H. I., & Svendsen, S. (2012).** Improving the dimensioning of piping networks and network layouts in low-energy district heating systems connected to low-energy buildings: A case study in Roskilde, Denmark. *Energy, 38*(1), 276–290.  
https://doi.org/10.1016/j.energy.2011.12.002

The turbulent friction-factor implementation follows:

**Clamond, D. (2009).** Efficient Resolution of the Colebrook Equation. *Industrial & Engineering Chemistry Research, 48*(7), 3665–3671.  
https://doi.org/10.1021/ie801626g

## Citation and reproducibility

If this repository contributes to academic work, please cite the repository and, where methodologically relevant, the publications above.

For reproducible use, report at minimum:

- repository version or commit;
- network topology and pipe lengths;
- pipe catalogue and roughness;
- design temperatures;
- SH and DHW reference loads;
- substation type;
- pump differential pressure;
- end-user differential-pressure allowance;
- simultaneity assumptions; and
- friction-iteration setting.

## License

This repository is distributed under the **MIT License**.

Copyright © 2025 Hakan İbrahim Tol.

The software may be used, modified, merged, published, distributed, sublicensed, and sold subject to the conditions of the MIT License. Retain the copyright and permission notice in copies or substantial portions of the software.

## Acknowledgements

Above all, I give thanks to **Allah, The Creator (C.C.)**, and honor His name **Al-‘Alīm (The All-Knowing)**.

This repository is lovingly dedicated to my parents who have passed away, in remembrance of their guidance and support.

I also thank **ChatGPT by OpenAI** for support in reviewing and improving parts of the Python implementation and technical documentation.

---

**Keywords:** district heating pipe dimensioning, district heating pipe sizing, heat network hydraulic design, low-temperature district heating, 4GDH, fifth-generation district heating, district energy, Darcy-Weisbach, Colebrook equation, Clamond friction factor, pipe pressure loss, hydraulic network sizing, district heating Python, heat network Python, thermal network planning, QGIS district heating, renewable heat networks, geothermal district heating, waste heat network, service pipe sizing, pipe catalogue optimization.
