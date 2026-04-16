  # RLC Circuit - Numerical Methods in MATLAB

  Simulation of a coupled RLC circuit with a nonlinear transformer, implemented from scratch in MATLAB as part of a
  Numerical Methods course. The project covers four groups of algorithms applied to the same physical system.

  ## Circuit

  A second-order coupled RLC circuit with a transformer (mutual inductance). The system is described by three ODEs:

  $$\frac{di_1}{dt}, \quad \frac{di_2}{dt}, \quad \frac{du_C}{dt}$$

  **Parameters:** R₁ = 0.1 Ω, R₂ = 10 Ω, C = 0.5 F, L₁ = 3 H, L₂ = 5 H

  ## Methods Implemented

  ### Part 1 - ODE Solvers (linear circuit, constant M = 0.8 H)

  Euler's method and improved Euler's method (midpoint rule) applied to the circuit's state-space representation. Tested
   with four excitation signals: step, sinusoidal at 1 Hz, 5 Hz, and 50 Hz.

  ### Part 2 - Nonlinear Inductance M(u₁)

  The mutual inductance M depends on the voltage u₁ = L₁ · (di₁/dt). Four methods are compared for approximating M(u₁)
  from sampled data:

  - Newton polynomial interpolation
  - Cubic spline interpolation
  - Polynomial approximation (3rd degree)
  - Polynomial approximation (5th degree)

  ### Part 3 - Numerical Integration (Active Power)

  Active power P = ∫ p(t) dt computed using:

  - Rectangle method
  - Simpson's method

  Applied to both the linear and nonlinear circuit variants, with two different time steps to compare accuracy.

  ### Part 4 - Root Finding (Frequency Search)

  Given a target active power P = 406 W, find the excitation frequency f such that F(f) = P(f) - P = 0. Three methods
  compared:

  - Bisection method
  - Secant method
  - Quasi-Newton method

  Results include iteration count and number of power evaluations per method.

  ## Results

  ### M(u₁) approximation comparison (Part 2)

  ![M(u1) plot](results/part2/Mu1.png)

  ### F(f) function for root finding (Part 4)

  ![F(f) plot](results/part4/Ff.png)

  ### Sample transient response - i₁, i₂ for e(t) = 240sin(t) (Part 1)

  ![i1 i2 plot](results/part1/i1i2_240sin.png)


  ## Requirements

  - MATLAB R2021a or newer (uses `yline`, string concatenation with `+`)
  - No external toolboxes required

  ## How to Run

  Open any file from `src/` in MATLAB and run it. Each script is self-contained and generates all plots for that part of
   the project.

  ## Author 
  Built by Kinga Kinowska.
