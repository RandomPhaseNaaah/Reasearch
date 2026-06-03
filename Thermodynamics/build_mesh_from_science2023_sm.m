function lat = build_mesh_from_science2023_sm(cfg)
%BUILD_MESH_FROM_SCIENCE2023_SM Two-roundtrip finite mesh map.
% State order is psi=[v(:); u(:)].  The linear mode operator is the
% two-roundtrip Floquet map used for thermodynamic eigenmode projection.

    arguments
        cfg struct
    end

    N = getfield_with_default(cfg, 'N', 20);
    if mod(N,2) ~= 0
        error('Science 2023 finite-lattice convention expects even cfg.N.');
    end
    nSites = N + 1;
    positions = (-N/2:N/2).';
    C = getfield_with_default(cfg, 'C', 0.30);
    phi0 = getfield_with_default(cfg, 'phi0', 0.25*pi);

    tBulk = sqrt(C);
    rBulk = sqrt(max(0, 1-C));
    t = tBulk*ones(nSites,1);
    r = rBulk*ones(nSites,1);
    t([1,end]) = 0;
    r([1,end]) = 1;

    dim = 2*nSites;
    U = zeros(dim, dim);
    for j = 1:dim
        e = zeros(dim,1);
        e(j) = 1;
        U(:,j) = science2023_two_roundtrip_step(e, t, r, phi0, 0);
    end

    lat = struct();
    lat.name = 'science2023_sm';
    lat.description = 'Science 2023 SM Eq. (13)-(17), reflective finite mesh, two roundtrips.';
    lat.U = U;
    lat.N = N;
    lat.nSites = nSites;
    lat.dim = dim;
    lat.positions = positions;
    lat.C = C;
    lat.phi0 = phi0;
    lat.t = t;
    lat.r = r;
    lat.stateOrder = '[v(-N/2:N/2); u(-N/2:N/2)]';
    lat.boundary = 'reflective: t(edge)=0, r(edge)=1';
    lat.phaseProtocol = 'Science2023 alternating loop phases over a two-roundtrip period';
    lat.stepper = 'science2023_two_roundtrip_step';
end

function value = getfield_with_default(s, name, defaultValue)
    if isfield(s, name)
        value = s.(name);
    else
        value = defaultValue;
    end
end
