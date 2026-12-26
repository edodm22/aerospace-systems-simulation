# Analysis and Simulation of Aerospace Systems

Three MATLAB/Simulink studies that take an aerospace system from its equations of motion to simulation: longitudinal flight of a business jet, control of an inverted pendulum on a cart, and liquid sloshing in a tank. The main responses are computed both with `ode` solvers and in Simulink; for sloshing they are also checked against the closed-form solution.

![Nonlinear response of the jet to an elevator pulse](docs/flight_nonlinear_response.png)

*Nonlinear response of the jet, trimmed at 120 kt at sea level, to a -1° elevator pulse between 5 and 10 s. Angle of attack and pitch rate react within a few seconds. Speed and altitude then exchange slowly: speed varies between 57.6 and 64.6 m/s, altitude between -12.5 and +30.7 m, and the oscillation is still visible at 100 s.*

## Problem

- **Flight dynamics.** A 7484 kg jet flies level at 120 kt at sea level. Find the trim condition, then the response to the elevator pulse. Assumptions: rigid aircraft, motion in the vertical plane, thrust fixed at its trim value.
- **Inverted pendulum.** A 0.1 kg point mass on a 0.75 m rod is hinged to a 3 kg cart. Keep it upright after a 1 N push on the cart lasting 0.1 s. Friction is neglected in the control design. The assignment asks for overshoot below 20 % and peak time below 1 s.
- **Sloshing.** An upright cylindrical tank, 1 m in diameter with 1 m of water, is accelerated sideways. Find the lateral force of the liquid on the tank. Assumptions: small motion, damping ratio 0.003 for every sloshing mode.

## Approach

1. **Flight dynamics.** `fsolve` finds angle of attack, thrust and elevator deflection at trim. The nonlinear equations in body axes are integrated with an `ode` object and in Simulink.
2. **Inverted pendulum.** The hanging pendulum is studied first, comparing the nonlinear and linearised responses to forces of 1, 5 and 25 N. The model is then linearised about the upright position. A PD controller on the angle, $u = -k_P\theta - k_D\dot\theta$, is designed from the second-order formulas for overshoot and peak time; $u$ is the force on the cart and $\theta$ the angle from the vertical, positive when the pendulum leans towards negative $x$. Full-state feedback by pole placement then adds the cart position and speed.
3. **Sloshing.** The liquid is replaced by a fixed mass plus $n$ damped pendulums, with the formulas of Dodge (2000). $n$ is chosen by checking how much the impulse response changes when one pendulum is added.

## Results

| Quantity | Value | Conditions and requirement |
|---|---|---|
| Jet: trim angle of attack | 0.84° | 120 kt, sea level |
| Jet: trim elevator deflection | -0.98° | same |
| Jet: trim thrust | 13.8 kN | same |
| Pendulum: PD gains | $k_P$ = 65.5 N/rad, $k_D$ = 8.30 N s/rad | designed for 19 % overshoot and 0.9 s peak time; required < 20 % and < 1 s |
| Pendulum: cart position 5 s after the push starts, PD on the angle | about -0.13 m, still drifting | nonlinear Simulink model without friction |
| Sloshing: first pendulum | 178 kg, 0.96 Hz | total liquid mass 785 kg |
| Sloshing: change in peak impulse response | 0.37 % from 4 to 5 pendulums | below 1 % from 4 pendulums on; 5 used |
| Sloshing: force for a 1 m/s² step | peak 963 N, static value 785 N | opposite to the acceleration; still oscillating after 100 s |

For the sloshing step response, `ode45` and Simulink stay within 0.04 N of the closed-form solution over 100 s.

The PD controller brings the pendulum back upright but does not control the cart, which in this frictionless model keeps moving at constant speed. Full-state feedback removes the drift:

![States of the pendulum with full-state feedback](docs/pendulum_full_state_feedback.png)

*Linear model with full-state feedback after the same push: cart position and speed (top), pendulum angle and angular rate (bottom), time in seconds. The cart moves less than 2 mm and all states return to zero in about 3 s. The poles, -5, -10 and -1.85 ± 3.49i, were selected among four sets.*

![Frequency response from tank displacement to force](docs/sloshing_frequency_response.png)

*Force on the tank per metre of lateral displacement, 5 pendulums. The largest resonance peak is at the first sloshing frequency, about 6 rad/s, followed by a sharp minimum near 6.8 rad/s. The second mode, just above 10 rad/s, is much weaker and the higher ones are barely visible.*

## How to run

Tested with MATLAB R2025b on macOS. The Simulink models are saved in R2024b, so an earlier release will not open them. All three scripts need Simulink and the Control System Toolbox. The flight script also needs the Optimization and Aerospace Toolboxes, and the sloshing script the Signal Processing Toolbox. From the repository folder, in the MATLAB command window:

```matlab
cd flight_dynamics
flight_dynamics          % 21 figures
cd ../inverted_pendulum
inverted_pendulum        % 38 figures and a short animation
cd ../sloshing
sloshing                 % 19 figures
```

Each script takes one to two minutes, including MATLAB start-up. It clears the workspace and closes open figures. `inverted_pendulum` prints a Simulink warning about algebraic loops, which does not stop the run.

## Repository structure

```
flight_dynamics/     flight_dynamics.m and two models (nonlinear and linear response)
inverted_pendulum/   inverted_pendulum.m and four models (three open loop, one with PD control)
sloshing/            sloshing.m and one model (step response)
docs/                figures used in this page and submitted reports
```

Each folder works on its own. The models read their parameters from the workspace, so run the script rather than opening a model directly.

## Limitations

- **Both controllers were tested without friction**, actuator limits or measurement noise, and full-state feedback on the linear model only.
- **The sloshing model is linear**, so it does not cover large liquid motion.

## Context

Group coursework for *Analisi e Simulazione di Sistemi Aerospaziali* (Analysis and Simulation of Aerospace Systems), academic year 2024/2025. Edoardo De Marchi, Nicola Cabrini, Matteo Bartoli and Fabio Amura carried out all the work together. The course provided the problem statements, the data (including the aerodynamic derivatives) and the control requirements; the code and the models are by the group.

The submitted reports, in Italian, cover [flight dynamics](docs/report_flight_dynamics.pdf), the [inverted pendulum](docs/report_inverted_pendulum.pdf) and [sloshing](docs/report_sloshing.pdf). Where they differ from this page, this page is correct. In particular:

- the flight report labels the trim angles as degrees, but the values are in radians;
- the pendulum report calls the system with PD control marginally stable, while the cart position drifts without bound.

Code and models are released under the [MIT License](LICENSE). The reports are included for reference and are not covered by the license.
