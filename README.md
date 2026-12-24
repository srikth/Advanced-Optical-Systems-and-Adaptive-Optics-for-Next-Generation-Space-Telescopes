# Advanced Optical Systems and Adaptive Optics for Next-Generation Space Telescopes

**Author:** Srikanth

## Overview
Next-generation space observatories—such as the James Webb Space Telescope (JWST) and the Habitable Worlds Observatory (HWO)—rely on segmented primary mirrors to achieve large collecting areas beyond the fairing limits of launch vehicles. Even in the absence of atmospheric turbulence, thermal gradients, structural micro-vibrations, and deployment tolerances introduce segment piston, tip, and tilt aberrations that degrade image contrast.

This repository presents a numerical simulation of a closed-loop **Adaptive Optics (AO) wavefront control system** operating on a **19-segment hexagonal primary mirror** (128 × 128 pupil grid). The simulation evaluates deformable mirror (DM) spatial resolution scaling, closed-loop convergence dynamics, Point Spread Function (PSF) restoration, and the stability trade-off between control loop gain and wavefront sensor (WFS) noise.

---

## Key Simulation Results

### 1. Segmented Wavefront Correction & Actuator Scaling
* **Initial Aberrated Wavefront:** Segment-level piston, tip, and tilt errors span roughly **−170 nm to +220 nm** peak-to-valley, corresponding to an initial wavefront error of **~78 nm RMS**.
* **Closed-Loop Convergence (60 Loop Steps):**
  * **12 × 12 DM:** Converges within ~6 steps to a residual floor of **~19 nm RMS**.
  * **24 × 24 DM:** Converges within ~8 steps to **~12.6 nm RMS**.
  * **40 × 40 DM:** Converges within ~10 steps to **~8.8 nm RMS**, effectively flattening segment interiors while isolating residual high-spatial-frequency fitting errors along the sharp inter-segment boundaries.

### 2. Point Spread Function (PSF) Restoration
* **Before Correction:** Severe phase discontinuities break up the focal plane into a distorted, asymmetric speckle pattern with poor Strehl ratio.
* **After Correction (40 × 40 DM):** Wavefront cophasing restores a sharp, high-contrast diffraction-limited central core surrounded by clean hexagonal diffraction spikes.

### 3. Loop Gain vs. Sensor Noise Trade-Off (24 × 24 DM)
Evaluating closed-loop performance across three WFS noise levels (**2 nm**, **10 nm**, and **30 nm**) over loop gains from **0.05 to 1.0** highlights classic control-loop dynamics:
* **Under-damped / Slow Convergence (`gain = 0.05`):** Residual error remains high (**~23.8 nm RMS**) across all noise levels because the integrator cannot fully correct the wavefront within the allotted steps.
* **Optimal Gain Regime (`gain ≈ 0.4`):** Balances convergence speed against noise propagation, achieving **~13.1 nm RMS** even under high WFS noise (30 nm).
* **Noise Amplification (`gain = 0.8 – 1.0`):** In the **30 nm noise** regime, excessive gain injects measurement noise back into the DM commands, degrading performance up to **~13.9 nm RMS**, whereas low-noise regimes (**2 nm** and **10 nm**) remain stable at **~12.5–12.6 nm RMS**.

---

## Methodology & System Architecture
1. **Segmented Aperture Model:** Constructs a 19-hexagon primary mirror pupil mask with configurable per-segment piston, tip, and tilt phase errors (in nanometers).
2. **Deformable Mirror Influence Functions:** Models continuous-facesheet Gaussian influence functions across \(12 \times 12\), \(24 \times 24\), and \(40 \times 40\) actuator grids.
3. **Wavefront Reconstruction & Leaky Integrator Control:** Computes the interaction matrix (poke matrix), applies regularized pseudo-inversion (SVD) to form the control matrix, and updates DM actuator commands iteratively with configurable loop gain and additive Gaussian WFS noise.
4. **Focal-Plane Imaging:** Propagates the complex pupil field via 2D Fast Fourier Transform (FFT) to evaluate logarithmic PSF intensity distributions before and after AO correction.

---

## Repository Structure
```text
├── src/
│   ├── aperture.py          # 19-segment hexagonal mirror geometry & aberration generator
│   ├── deformable_mirror.py # Actuator grid & influence function modeling (12x12, 24x24, 40x40)
│   ├── ao_loop.py           # Interaction matrix, SVD reconstructor, and closed-loop controller
│   └── psf.py               # Fourier optics PSF computation and RMS metrics
├── results/
│   └── ao_performance.png   # Wavefront maps, convergence curves, PSFs, and gain trade-offs
├── main.py                  # End-to-end simulation runner and figure generation
└── requirements.txt         # Python dependencies (NumPy, SciPy, Matplotlib)
```

---

## Getting Started

### Prerequisites
* Python 3.9+
* `numpy`, `scipy`, `matplotlib`

### Installation & Execution
```bash
git clone https://github.com
cd Advanced-Optical-Systems-and-Adaptive-Optics-for-Next-Generation-Space-Telescopes
pip install -r requirements.txt
python main.py
```
