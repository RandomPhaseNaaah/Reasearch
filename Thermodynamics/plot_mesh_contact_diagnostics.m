function plot_mesh_contact_diagnostics(result)
%PLOT_MESH_CONTACT_DIAGNOSTICS Summary plots for grand-canonical contact.

    c = result.contact;
    figure('Name','Mesh grand-canonical contact diagnostics','Position',[120 80 1180 760]);
    tiledlayout(3,2,'TileSpacing','compact','Padding','compact');

    nexttile;
    plot(c.m, c.U_A, 'LineWidth', 1.4); hold on;
    plot(c.m, c.U_B, 'LineWidth', 1.4);
    xlabel('two-roundtrip periods'); ylabel('U'); title('Subsystem internal energies');
    legend('A','B','Location','best'); grid on;

    nexttile;
    plot(c.m, c.P_A, 'LineWidth', 1.4); hold on;
    plot(c.m, c.P_B, 'LineWidth', 1.4);
    xlabel('two-roundtrip periods'); ylabel('P'); title('Subsystem powers');
    legend('A','B','Location','best'); grid on;

    nexttile;
    plot(c.m, c.T_A, 'LineWidth', 1.4); hold on;
    plot(c.m, c.T_B, 'LineWidth', 1.4);
    yline(0,'k:');
    xlabel('two-roundtrip periods'); ylabel('T'); title('RJ temperatures');
    legend('A','B','Location','best'); grid on;

    nexttile;
    plot(c.m, c.mu_A, 'LineWidth', 1.4); hold on;
    plot(c.m, c.mu_B, 'LineWidth', 1.4);
    xlabel('two-roundtrip periods'); ylabel('\mu'); title('RJ chemical potentials');
    legend('A','B','Location','best'); grid on;

    nexttile;
    plot(c.m, c.J_U, 'LineWidth', 1.4); hold on;
    plot(c.m, c.J_P, 'LineWidth', 1.4);
    xlabel('two-roundtrip periods'); ylabel('current'); title('Grand-canonical currents');
    legend('J_U = -dU_A/dm','J_P = -dP_A/dm','Location','best'); grid on;

    nexttile;
    plot(c.m, c.S_A + c.S_B, 'LineWidth', 1.4); hold on;
    plot(c.m, c.dS_total, '--', 'LineWidth', 1.2);
    plot(c.m, c.dS_observed, ':', 'LineWidth', 1.4);
    xlabel('two-roundtrip periods'); ylabel('entropy diagnostic');
    title('Entropy and linearized entropy production');
    legend('S_A+S_B','dS_{total} estimate','observed \DeltaS','Location','best'); grid on;

    figure('Name','RJ fit diagnostics','Position',[160 120 980 420]);
    tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
    nexttile;
    plot(c.m, c.RJ_A, 'LineWidth', 1.4); hold on;
    plot(c.m, c.RJ_B, 'LineWidth', 1.4);
    xlabel('two-roundtrip periods'); ylabel('relative RJ error');
    title('RJ fit error'); legend('A','B','Location','best'); grid on;

    nexttile;
    plot(c.m, c.Htot_A, 'LineWidth', 1.4); hold on;
    plot(c.m, c.Htot_B, 'LineWidth', 1.4);
    xlabel('two-roundtrip periods'); ylabel('H_{tot} proxy');
    title('Subsystem Hamiltonian proxy'); legend('A','B','Location','best'); grid on;
end
