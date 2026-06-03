function modes = calc_modes(lat)
%CALC_MODES Eigenphase and modal basis for a two-roundtrip Floquet map.

    U = full(lat.U);
    [V,Tschur] = schur(U, 'complex');
    lambda = diag(Tschur);
    epsilon = wrapToPiLocal(-angle(lambda));
    [epsilon, order] = sort(real(epsilon), 'ascend');
    lambda = lambda(order);
    V = V(:,order);

    for k = 1:size(V,2)
        nk = norm(V(:,k));
        if nk > 0
            V(:,k) = V(:,k)/nk;
        end
    end

    gramErr = norm(V'*V - eye(size(V,2)), 'fro')/max(1,size(V,2));
    unitaryErr = norm(U'*U - eye(size(U,1)), 'fro')/max(1,size(U,1));

    E = epsilon - mean(epsilon);
    modes = struct();
    modes.latName = lat.name;
    modes.V = V;
    modes.lambda = lambda;
    modes.epsilon = epsilon;
    modes.E = E;
    modes.energyZero = mean(epsilon);
    modes.M = numel(E);
    modes.gramErr = gramErr;
    modes.unitaryErr = unitaryErr;
    modes.branch = 'epsilon=wrapToPi(-angle(lambda)); E=epsilon-mean(epsilon)';
end

function y = wrapToPiLocal(x)
    y = mod(x + pi, 2*pi) - pi;
end
