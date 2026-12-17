# Passive Damping of Hubble Space Telescope Reaction Wheels

## Overview

Reaction wheels control spacecraft attitude, but their harmonic disturbances can degrade telescope pointing. This MANE 4160 final project models Hubble's passive reaction wheel isolation system and evaluates whether a tuned mass damper can reduce resonant force transmission while preserving high-frequency isolation.

## Technical Approach

The baseline analysis models the disturbance spectrum of a hard-mounted reaction wheel, fits isolator stiffness and damping to published axial test data, and evaluates the frequency response of the coupled rotor and housing. The proposed design adds a third degree of freedom for the tuned mass damper. For each damper mass, constrained optimization selects stiffness and damping to minimize the integral of force transmissibility over the modeled frequency band. The study compares vibration reduction with estimated added launch cost.

Across the designs studied, peak force transmissibility fell by 14.3–54.2% relative to the baseline, and integrated transmissibility fell by 1.9–21.7%. The report estimates an added launch cost of $857–$42,844 per reaction wheel and finds diminishing returns as damper mass increases.

## Repository Contents

| File | Description |
| --- | --- |
| [Vibrations_project.pdf](Vibrations_project.pdf) | Final report covering the models, derivations, optimization, and results. |
| [RW_design.m](RW_design.m) | Simulates and estimates the transmitted force spectrum of a hard-mounted reaction wheel. |
| [RW_isolator.m](RW_isolator.m) | Fits isolator stiffness and damping to the measured axial resonance. |
| [RW_isolator_sys.m](RW_isolator_sys.m) | Sweeps the coupled wheel–isolator model to evaluate transmitted force. |
| [TMD_design.m](TMD_design.m) | Checks integration convergence, optimizes damper designs across mass ratios, and compares transmissibility and estimated launch cost. |

## Skills And Tools

MATLAB, mechanical vibrations, frequency-response analysis, spectral estimation, numerical integration, and constrained optimization. `RW_design.m` uses Signal Processing Toolbox. `RW_isolator.m` and `TMD_design.m` use Optimization Toolbox.

## Course

MANE 4160 Vibrations
