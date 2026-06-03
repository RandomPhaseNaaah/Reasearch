function plot_mesh_isolated_thermalization(result)
%PLOT_MESH_ISOLATED_THERMALIZATION Diagnostics for isolated A/B runs.

    A = result.A;
    B = result.B;
    figure('Name','Isolated mesh thermodynamics','Position',[110 80 1200 780]);
    tiledlayout(3,2,'TileSpacing','compact','Padding','compact');

    nexttile;
    plot(A.m, A.P, 'LineWidth', 1.4); hold on;
    plot(B.m, B.P, 'LineWidth', 1.4);
    xlabel('roundtrip m'); ylabel('P'); title('Power conservation');
    legend('A negative-T target','B positive-T target','Location','best'); grid on;

    nexttile;
    plot(A.m, A.U, 'LineWidth', 1.4); hold on;
    plot(B.m, B.U, 'LineWidth', 1.4);
    xlabel('roundtrip m'); ylabel('U'); title('Linear internal energy');
    legend('A','B','Location','best'); grid on;

    nexttile;
    plot(A.m, A.T, 'LineWidth', 1.4); hold on;
    plot(B.m, B.T, 'LineWidth', 1.4);
    yline(0,'k:');
    xlabel('roundtrip m'); ylabel('T'); title('RJ temperature');
    legend('A','B','Location','best'); grid on;

    nexttile;
    plot(A.m, A.mu, 'LineWidth', 1.4); hold on;
    plot(B.m, B.mu, 'LineWidth', 1.4);
    xlabel('roundtrip m'); ylabel('\mu'); title('Chemical potential');
    legend('A','B','Location','best'); grid on;

    nexttile;
    plot(A.m, A.S, 'LineWidth', 1.4); hold on;
    plot(B.m, B.S, 'LineWidth', 1.4);
    xlabel('roundtrip m'); ylabel('S'); title('Optical entropy proxy');
    legend('A','B','Location','best'); grid on;

    nexttile;
    semilogy(A.m, A.RJ_error, 'LineWidth', 1.4); hold on;
    semilogy(B.m, B.RJ_error, 'LineWidth', 1.4);
    xlabel('roundtrip m'); ylabel('relative error'); title('RJ fit error');
    legend('A','B','Location','best'); grid on;

    figure('Name','Hamiltonian components','Position',[150 120 980 420]);
    tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
    nexttile;
    plot(A.m, A.H_L, 'LineWidth', 1.4); hold on;
    plot(A.m, A.H_NL, 'LineWidth', 1.4);
    plot(A.m, A.H_tot, 'LineWidth', 1.4);
    xlabel('roundtrip m'); ylabel('Hamiltonian proxy'); title('A negative-T target');
    legend('H_L','H_NL','H_{tot}','Location','best'); grid on;

    nexttile;
    plot(B.m, B.H_L, 'LineWidth', 1.4); hold on;
    plot(B.m, B.H_NL, 'LineWidth', 1.4);
    plot(B.m, B.H_tot, 'LineWidth', 1.4);
    xlabel('roundtrip m'); ylabel('Hamiltonian proxy'); title('B positive-T target');
    legend('H_L','H_NL','H_{tot}','Location','best'); grid on;

    if isfield(result, 'field') && isfield(result.field, 'enabled') && result.field.enabled
        figure('Name','Stored pointwise field intensities','Position',[180 140 1050 420]);
        tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
        nexttile;
        imagesc(result.field.roundtrip, [], result.field.intensityA);
        set(gca,'YDir','normal'); xlabel('roundtrip m'); ylabel('site index');
        title('A site intensity |u|^2+|v|^2'); colorbar;
        nexttile;
        imagesc(result.field.roundtrip, [], result.field.intensityB);
        set(gca,'YDir','normal'); xlabel('roundtrip m'); ylabel('site index');
        title('B site intensity |u|^2+|v|^2'); colorbar;
    end
end
