# Design and Calculation of a Low Pressure Natural Gas Distribution Network
Overview

The purpose of this project is to analyze and compute a low-pressure natural gas distribution network capable of meeting the demands of a specified number of consumers. The natural gas is modeled as an incompressible, viscous fluid due to the low operating pressures and flow velocities within the network.

Pipe Diameter Calculation

In the first stage, the appropriate pipe diameters are calculated based on the given flow rates and in accordance with the network’s design specifications.

Pressure Variation Analysis

In the second stage, the daily variation of operating pressure at the network nodes is computed and visualized. This analysis uses the pipe diameters obtained in the first stage along with the provided daily flow fluctuation data.

Methodology

The Newton–Raphson method is employed to solve the nonlinear equations governing the network. The iterative procedure for determining both pipe diameters and node pressures is implemented in MATLAB.

Units & Conventions

All calculations are performed using the required conversions to the S.I. (International System of Units).
