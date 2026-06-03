# Time-Synthetic Mesh Lattice Construction Notes

These notes summarize how the time-domain mesh lattice is constructed in the local Science 2023 thermodynamic simulations and in closely related coupled-fiber-loop literature.

## Core Physical Construction

A time-synthetic mesh lattice is usually implemented with two fiber loops of slightly different lengths connected by a fiber coupler. The two loops carry the two internal/coin amplitudes, commonly denoted `u` and `v` or short-loop and long-loop fields. One round trip is the discrete evolution coordinate `m`. The length mismatch makes pulses from the two loops arrive at different time slots; those arrival slots are mapped to the synthetic spatial coordinate `n`.

The essential hardware blocks are:

- two single-mode fiber loops with length difference `Delta L`;
- a central 50:50 or variable coupler, setting the inter-loop coupling;
- phase modulators, usually driven by an arbitrary waveform generator, to write site- and step-dependent phases;
- amplitude modulators or MZMs when gain/loss, input/output gating, or non-Hermitian dynamics are needed;
- optical amplifiers, usually SOA or EDFA, to compensate passive loss;
- tap couplers and photodiodes/oscilloscope for time-bin-resolved readout;
- optional highly nonlinear fiber when photon-photon interaction / four-wave-mixing thermalization is required.

The mapping is:

- `m`: round-trip number, the slow evolution coordinate.
- `n`: time-bin index inside one round trip, the synthetic spatial coordinate.
- `u_n^m`, `v_n^m`: pulse amplitudes in the two loops at site `n` after step `m`.
- short-loop propagation advances one time bin; long-loop propagation delays one time bin.
- the coupler creates nearest-neighbor interference in the equivalent mesh graph.

## Linear Coupled-Loop Map

The common linear update can be written, up to convention-dependent signs and loop labels, as

```text
u_n^(m+1) = exp(i phi_n^m) [ cos(eta) u_(n+1)^m + i sin(eta) v_(n+1)^m ]
v_n^(m+1) =                 [ cos(eta) v_(n-1)^m + i sin(eta) u_(n-1)^m ]
```

Here `eta` sets the coupler splitting; `eta = pi/4` is a 50:50 coupler. A variable coupler lets the experiment tune the effective band structure. A phase modulator in one loop writes `phi_n^m`, which can represent a linear gradient, random disorder, a temporal interface, or a Floquet drive.

For full synthetic gauge-field control, phase modulation in both loops is needed:

```text
u_n^(m+1) = exp(i phi_n) [ cos(theta) u_(n+1)^m + i sin(theta) v_(n+1)^m ]
v_n^(m+1) = exp(i psi_n) [ cos(theta) v_(n-1)^m + i sin(theta) u_(n-1)^m ]
```

The sum and difference of `phi` and `psi` shift different parts of the dispersion; using only one loop fixes the gauge-field direction more rigidly.

## Regensburger Thesis Interpretation

Regensburger's dissertation, "Experiments on pulse dynamics and parity-time symmetry in optical fiber networks", gives a useful construction-level interpretation of the two-loop mesh.

The spatial mesh lattice would be a triangular/crossed network of waveguides periodically connected by 50:50 splitters. Directly building this network is inefficient because the component count grows quickly with the number of propagation steps and because long interferometric phase stability is hard. The two-loop scheme replaces the many spatial couplers by repeatedly reusing one coupler and one fixed sequence of loop components.

The key equivalence is path based:

- a short-loop round trip is one synthetic step in one transverse direction;
- a long-loop round trip is one synthetic step in the opposite direction;
- the length difference `Delta L` maps these steps into separated arrival times;
- all paths ending at the same `(m,n)` have the same counts of short- and long-loop traversals, only in a different order;
- therefore, during one measurement shot, they acquire nearly common slow drifts and can still interfere stably at the central coupler.

This explains why hundreds of meters or kilometers of fiber can still emulate a stable mesh lattice without active long-term interferometric stabilization, provided the shot duration is short compared with environmental drift. Fast changes inside one shot, such as programmed phase or amplitude modulation, do affect the mesh and are exactly how the synthetic potential is written.

In the thesis notation, for a passive 50:50 lattice,

```text
u_n^(m+1) = (u_(n+1)^m + i v_(n+1)^m) / sqrt(2)
v_n^(m+1) = (i u_(n-1)^m + v_(n-1)^m) exp(i phi(n)) / sqrt(2)
```

`u` is the short-loop field, `v` is the long-loop field, `m` is the round-trip number, and `n` is the time-bin/synthetic-position index. The phase modulator in the long loop writes `phi(n)`, the discrete-time analog of a refractive-index potential. For PT-symmetric lattices, the same recursion receives alternating gain/loss prefactors `G^(+/-1/2)` in the two loops, and the gain/loss role is switched between loops after every round trip.

The dissertation also clarifies input preparation. A broad coherent Gaussian pulse sequence should be generated inside the loop system from a single laser pulse, rather than externally injected as many unrelated pulses, so that the relative phases remain stable. A Gaussian input has envelope `exp(-n^2/n0^2) exp(i k0 n)` and can selectively excite a narrow region of the Floquet-Bloch band structure.

## Minimal MATLAB Prototype

The file `D:\Matlab\bin\simu_pulse_evo.m` is a compact implementation of this passive two-loop model. It stores the fields as MATLAB arrays:

```matlab
u = zeros(M, 2*N+1); % short loop
v = zeros(M, 2*N+1); % long loop
```

The update is

```matlab
u(m, n+N+1) = (cos(beta)*u(m-1, n+N+2) + 1i*sin(beta)*v(m-1, n+N+2))*exp(1i*phi_vec);
v(m, n+N+1) = (cos(beta)*v(m-1, n+N)   + 1i*sin(beta)*u(m-1, n+N))  *exp(-1i*phi_vec);
```

This is the same mesh rule with a tunable coupler angle `beta`. The index `n+N+2` corresponds to the `n+1` neighbor and `n+N` to the `n-1` neighbor. In this implementation, both loops receive opposite constant phases `+phi_vec` and `-phi_vec`; with `phi_vec = 0`, it is an empty passive lattice. The initial condition is a Gaussian wave packet on even lattice sites:

```matlab
exp(-(n-n_initial)^2/n0^2) * exp(1i*Q_0*(n-n_initial))
```

The code computes an eigenvector-like loop ratio from

```matlab
lambda = asinh(cot(beta)*sin(Q_0));
U = 1/sqrt(1+exp(-2*lambda));
V = U*exp(-lambda)*exp(-1i*Q_0);
```

so the initial wave packet mostly excites the chosen band around Bloch momentum `Q_0`. This is the same strategy described in the dissertation: choose a broad Gaussian envelope and a phase tilt to localize the excitation in band space.

Important differences from the repo's Science 2023 thermodynamic code:

- `simu_pulse_evo.m` uses a one-step passive walk and open numerical boundaries set by the finite array size.
- the Science 2023 local code uses `psi=[v;u]`, builds a finite two-roundtrip Floquet operator, and uses reflective boundary conditions.
- the prototype's `beta` is an amplitude coupler angle; the Science 2023 code uses the power parameter `C` with `t=sqrt(C)` and `r=sqrt(1-C)`.
- the prototype has no Kerr phase, no EDFA compensation model, and no modal thermalization calculation.

## Science 2023 Thermodynamic Mesh

The Science 2023 negative-temperature experiment uses the same two-loop time-bin construction, but with several thermodynamic-specific ingredients:

- a finite number of time bins/supermodes `M`;
- reflective boundary conditions to terminate the lattice;
- a variable coupler with power splitting parameter `C`;
- a phase `phi0` controlling the bandgap;
- a nonlinear fiber segment so weak Kerr/four-wave-mixing interactions redistribute modal occupancies;
- EDFA loss compensation to keep the total optical power approximately invariant.

The paper describes loop lengths of about 4 km, a loop-length difference of about 100 m, pulse trains separated by about 22 ns, MZMs/PMs for amplitude and phase control, a variable coupler, EDFAs, and a highly nonlinear fiber segment. In the local MATLAB convention:

- `psi = [v(:); u(:)]`;
- `science2023_one_roundtrip_step.m` performs coupler mixing, Kerr phase, loop phase, and the synthetic shift;
- `science2023_two_roundtrip_step.m` builds the two-roundtrip Floquet period;
- `build_mesh_from_science2023_sm.m` imposes reflective edges with `t(edge)=0`, `r(edge)=1`, and returns the finite linear operator `U`;
- the local parameter `C` is a power coupling/splitting parameter, with `t = sqrt(C)` and `r = sqrt(1-C)`.

The finite-band thermodynamics then uses eigenmodes of the linear finite mesh. Positive or negative Rayleigh-Jeans temperature is selected by the initial modal occupancies and the conserved pair `(P, U)`, not by a thermal bath.

## How To Construct A Lattice For Simulation

1. Choose the number of finite time-bin sites. In this repo, `cfg.N` even gives `nSites = N + 1`.
2. Choose the state order and keep it fixed. The repo uses `psi = [v; u]`.
3. Choose the coupler convention:
   - 50:50 literature convention: `eta = pi/4`.
   - Science 2023 local convention: `t = sqrt(C)`, `r = sqrt(1-C)`.
4. Apply the local coupler mixing at each time bin.
5. Apply nonlinear Kerr phase if modeling thermalization.
6. Apply loop phase modulation. Use one-loop phase for scalar potential/disorder; use both-loop phases for gauge-field or independent dispersion shifts.
7. Shift `u` and `v` in opposite directions to encode short/long loop delay.
8. Add boundary handling:
   - open output port for lossy walk experiments;
   - periodic boundary for ideal band calculations;
   - reflective boundary for finite microcanonical thermodynamic lattices.
9. Build the one-step or two-step Floquet matrix by applying the stepper to basis vectors.
10. Diagonalize the finite matrix, compute mode energies/eigenphases, and initialize modal occupancies for the intended thermodynamic state.

## Literature Anchors

- Regensburger et al., "Photon Propagation in a Discrete Fiber Network", Phys. Rev. Lett. 107, 233902 (2011), DOI: 10.1103/PhysRevLett.107.233902. This is the basic double-loop time-multiplexed discrete network, including loss engineering and phase gradients.
- Regensburger et al., "Parity-time synthetic photonic lattices", Nature 488, 167-171 (2012), DOI: 10.1038/nature11298. This adds alternating gain/loss and phase modulation to realize PT-symmetric temporal lattices.
- Vatnik et al., "Anderson localization in synthetic photonic lattices", Scientific Reports 7, 4301 (2017), DOI: 10.1038/s41598-017-04059-z. This gives a clean general update equation and shows arbitrary time-bin phase programming for disorder.
- Lumer et al., "Observation of localized modes at effective gauge field interface in synthetic mesh lattice", Scientific Reports 9, 3464 (2019), DOI: 10.1038/s41598-019-39916-6. This shows why independent phase control in both loops is needed for full gauge-field control.
- Marques Muniz et al., "Observation of photon-photon thermodynamic processes under negative optical temperature conditions", Science 379, 1019-1023 (2023), DOI: 10.1126/science.ade6523. This is the finite nonlinear time-synthetic mesh lattice used for positive/negative optical temperature processes.
- Li et al., "Quantum state processing through controllable synthetic temporal photonic lattices", Nature Photonics (2024), DOI: 10.1038/s41566-024-01546-4. This shows modern dynamic gating and ultrafast variable coupler control in a fiber-loop temporal photonic lattice.
- Ren et al., "Observation of momentum-gap topology of light at temporal interfaces in a time-synthetic lattice", Nature Communications 16, 745 (2025), DOI: 10.1038/s41467-025-56021-7. This shows a modern time-interface implementation with variable coupler, MZM, PM, EDFA, and long loop delay.
