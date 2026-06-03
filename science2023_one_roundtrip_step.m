function psiNext = science2023_one_roundtrip_step(psi, t, r, phiU, phiV, chi)
%SCIENCE2023_ONE_ROUNDTRIP_STEP Pointwise mesh-lattice field evolution.
% Implements the local update structure of Science 2023 SM Eqs. (3)-(4):
% local loop coupler mixing, Kerr phase, loop phase, and synthetic shift.

    nSites = numel(t);
    v = psi(1:nSites);
    u = psi((nSites+1):end);

    mixedU = t(:).*u + 1i*r(:).*v;
    mixedV = t(:).*v + 1i*r(:).*u;
    mixedU = mixedU .* exp(1i*chi*abs(mixedU).^2) * exp(1i*phiU);
    mixedV = mixedV .* exp(1i*chi*abs(mixedV).^2) * exp(1i*phiV);

    vNext = zeros(nSites,1);
    uNext = zeros(nSites,1);

    % Synthetic shift: u advances, v delays. Boundary components are
    % reflected back into the opposite loop so the finite map remains unitary.
    uNext(2:end) = mixedU(1:end-1);
    vNext(1:end-1) = mixedV(2:end);
    uNext(1) = mixedV(1);
    vNext(end) = mixedU(end);

    psiNext = [vNext; uNext];
end
