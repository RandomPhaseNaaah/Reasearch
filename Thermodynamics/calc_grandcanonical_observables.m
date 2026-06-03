function obs = calc_grandcanonical_observables(psi, lat, modes, chi)
%CALC_GRANDCANONICAL_OBSERVABLES P/U/T/mu/S diagnostics for one subsystem.

    c = modes.V' * psi(:);
    occ = max(real(abs(c).^2), 0);
    P = sum(occ);
    U = sum(modes.E(:).*occ);
    [T, mu, occRJ, rjInfo] = solve_RJ_mesh(modes.E, P, U);

    obs = struct();
    obs.P = P;
    obs.U = U;
    obs.H_L = U;
    obs.H_NL = 0.5*chi*sum(abs(psi(:)).^4);
    obs.H_tot = obs.H_L + obs.H_NL;
    obs.T = T;
    obs.mu = mu;
    obs.S = sum(log(max(occ, realmin)));
    obs.occ = occ;
    obs.occRJ = occRJ;
    obs.RJ_error = norm(occ - occRJ)/max(norm(occ), realmin);
    obs.branch = rjInfo.branch;
    obs.u = U/max(P, realmin);
    obs.meanE = mean(modes.E);
    obs.latName = lat.name;
end
