# Random Vibration Dynamics Solver

## Project Overview

This project investigates the nonlinear dynamic response of a preloaded mass–spring–damper system subjected to random base vibrations. The mass is constrained by a rigid unilateral stop, which prevents motion in one direction.

When the excitation-induced inertial force exceeds the preload, the mass can separate from the stop, oscillate and subsequently return into contact. The main objective is to predict this motion, determine the occurrence of separation events and estimate the resulting relative displacement.

## Physical Model

The system is described by the equation of motion:

$$
m\ddot{x}+c\dot{x}+kx=ma(t)-F_0+R(t)
$$

where $m$ is the mass, $c$ is the damping coefficient, $k$ is the spring stiffness, $F_0$ is the preload, $a(t)$ is the signed excitation acceleration (positive in the opening inertial-force direction), and $R(t)$ is the contact reaction.

The unilateral contact conditions are:

$$
x\geq 0,\qquad R\geq 0,\qquad xR=0
$$

The model assumes a rigid stop and perfectly inelastic impacts.

## Computational Approach

- **Python:** random excitation synthesis from a prescribed power spectral density (PSD) using the inverse fast Fourier transform (IFFT), signal processing and visualization.
- **C++:** time-domain integration using an analytical solution over individual time steps, with nonlinear contact and impact handling.

## Scope

The project is a generic engineering demonstration using synthetic input parameters. It is intended for studying vibration-induced separation and nonlinear contact dynamics, rather than predicting the performance of a specific industrial component. Experimental validation is outside the current scope.

## Mechanical Model

![Mechanical model](images/mechanical_model.png)

## Simulation Results

![Simulation results](images/simulation_results.png)

## Mathematical Documentation

[Mathematical documentation (PDF)](docs/mathematical_model.pdf)

