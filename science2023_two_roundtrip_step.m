function psi2 = science2023_two_roundtrip_step(psi0, t, r, phi0, chi)
%SCIENCE2023_TWO_ROUNDTRIP_STEP Apply one full two-roundtrip mesh period.
% The single-roundtrip update follows the Science 2023 SM Eq. (3)-(4)
% structure: coupler mixing, Kerr phase, and loop phase modulation.

    psi1 = science2023_one_roundtrip_step(psi0, t, r, +phi0/2, -phi0/2, chi);
    psi2 = science2023_one_roundtrip_step(psi1, t, r, -phi0/2, +phi0/2, chi);
end
