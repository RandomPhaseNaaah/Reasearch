function lat = build_mesh_from_NP2025_style(cfg)
%BUILD_MESH_FROM_NP2025_STYLE NP2025-style two-step Floquet matrix.
% This builder preserves the user's NP2025 construction as a separate
% convention for Hamiltonian audits.  It returns psi=[v(:); u(:)] order.

    arguments
        cfg struct
    end

    N = getfield_with_default(cfg, 'N', 20);
    beta = getfield_with_default(cfg, 'beta', pi/4);
    deltaPhiL = getfield_with_default(cfg, 'delta_phi_L', +0.0062*pi);
    deltaPhiR = getfield_with_default(cfg, 'delta_phi_R', -0.0062*pi);
    nPeak = getfield_with_default(cfg, 'n_peak', 0);

    nCells = N + 1;
    dim = 2*nCells;
    Ucell = [-sin(beta)^2, 1i*sin(beta)*cos(beta); ...
              1i*sin(beta)*cos(beta), -sin(beta)^2];
    Lcell = [cos(beta)^2, 1i*sin(beta)*cos(beta); 0, 0];
    Rcell = [0, 0; 1i*sin(beta)*cos(beta), cos(beta)^2];

    onesL = spdiags(ones(nCells,1), -1, nCells, nCells);
    onesR = spdiags(ones(nCells,1), +1, nCells, nCells);
    Uinterleaved = kron(speye(nCells), Ucell) + kron(onesL, Lcell) + kron(onesR, Rcell);
    Uinterleaved(1:2, dim-1:dim) = Lcell;
    Uinterleaved(dim-1:dim, 1:2) = Rcell;

    phi_n = zeros(1, 2*N+1);
    leftEnd = nPeak + N + 1;
    phi_n(1:leftEnd) = deltaPhiL*(0:(leftEnd-1));
    if leftEnd + 1 <= numel(phi_n)
        phi_n((leftEnd+1):end) = deltaPhiR*((leftEnd+1-(2*N+1)):0);
    end

    Uphi = speye(dim);
    for ii = 1:min(2*N, dim)
        Uphi(ii,ii) = exp(1i*(phi_n(ii) + phi_n(ii+1)));
    end
    Uinterleaved = Uphi*Uinterleaved;

    % NP2025 interleaved order is [v1,u1,v2,u2,...]. Convert to [v;u].
    permBlockToInterleaved = zeros(dim,1);
    permBlockToInterleaved(1:nCells) = 1:2:dim;
    permBlockToInterleaved((nCells+1):end) = 2:2:dim;
    P = sparse(permBlockToInterleaved, 1:dim, 1, dim, dim);
    U = P' * Uinterleaved * P;

    lat = struct();
    lat.name = 'NP2025_style';
    lat.description = 'NP2025-style two-step Floquet construction converted to [v;u] order.';
    lat.U = full(U);
    lat.N = N;
    lat.nSites = nCells;
    lat.dim = dim;
    lat.positions = (-N/2:N/2).';
    lat.beta = beta;
    lat.phi_n = phi_n(:);
    lat.stateOrder = '[v(1:N+1); u(1:N+1)] converted from NP2025 interleaved order';
    lat.boundary = 'NP2025-style closed/cyclic boundary terms';
    lat.phaseProtocol = 'NP2025 spatial triangular phase phi_n';
    lat.stepper = 'matrix_only';
end

function value = getfield_with_default(s, name, defaultValue)
    if isfield(s, name)
        value = s.(name);
    else
        value = defaultValue;
    end
end
