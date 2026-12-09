function plot_hasil(sim, hasil, RB, t, w, tipe, sys, ctrl)
%PLOT_HASIL  Grafik utama, disimpan ke results/figures.
%   Urutan gambar: PI (abu) -> LQR (biru, tebal) -> LQG (oranye, putus-putus)
%   supaya LQG yang sering berimpit dengan LQR tetap terlihat. Pada skenario
%   noise LQR digambar dulu karena gerakannya paling besar.
tm = t/60;
col = struct('LQR', [0.15 0.49 0.88], 'LQG', [0.96 0.45 0.19], 'PI', [0.54 0.54 0.54]);
lw  = struct('LQR', 2.2, 'LQG', 1.4, 'PI', 1.4);
ls  = struct('LQR', '-', 'LQG', '--', 'PI', '-');
urut = {'PI','LQR','LQG'};
lab  = {'T (degC)','P (bar)','L (m)'}; ulab = {'u_1 steam (%)','u_2 gas (%)','u_3 bottom (%)'};
sk   = {'s1','s2','s3'};
jud  = {'S1: step setpoint T +2 degC','S2: gangguan feed +10%','S3: noise sensor (regulasi)'};
for s = 1:3
    if s == 3, urut = {'LQR','PI','LQG'}; else, urut = {'PI','LQR','LQG'}; end
    f = figure('visible','off','position',[0 0 1200 650]);
    for i = 1:3
        subplot(2,3,i); hold on;
        for c = 1:3
            nm = urut{c};
            plot(tm, sim.(nm).(sk{s}).y(:,i), ls.(nm), 'color', col.(nm), 'linewidth', lw.(nm));
        end
        grid on; xlim([0 tm(end)]); xlabel('t (menit)'); ylabel(lab{i});
        if i == 1, title(jud{s}); legend(urut, 'location', 'best'); end
        subplot(2,3,i+3); hold on;
        for c = 1:3
            nm = urut{c};
            if s == 3, lwu = 0.8; else, lwu = lw.(nm); end
            plot(tm, sim.(nm).(sk{s}).u(:,i), ls.(nm), 'color', col.(nm), 'linewidth', lwu);
        end
        grid on; xlim([0 tm(end)]); xlabel('t (menit)'); ylabel(ulab{i});
    end
    print(f, '-dpng', '-r150', fullfile('results','figures', sprintf('skenario_%d.png', s)));
end
% sigma_min(I+L): sumbu y dibatasi 0-2 agar dip margin terlihat
f = figure('visible','off','position',[0 0 760 460]); hold on;
for c = 1:3
    nm = tipe{c};
    plot(w, min(hasil.(nm).mg.sigma, 2), ls.(nm), 'color', col.(nm), 'linewidth', 1.8);
end
set(gca, 'xscale', 'log'); ylim([0 2]); grid on;
plot([w(1) w(end)], [1 1], 'k:', 'linewidth', 1);
xlabel('\omega (rad/s)'); ylabel('\sigma_{min}(I + L(j\omega))');
legend([tipe {'batas 1'}], 'location', 'southwest');
title(sprintf('Return difference di input plant (min: LQR %.2f, LQG %.2f, PI %.2f)', ...
      hasil.LQR.mg.smin, hasil.LQG.mg.smin, hasil.PI.mg.smin));
print(f, '-dpng', '-r150', fullfile('results','figures','sigma_min.png'));

% Estimasi Kalman pada skenario noise (jendela 20-40 menit)
k = tm >= 20 & tm <= 40;
f = figure('visible','off','position',[0 0 1200 420]);
subplot(1,2,1); hold on;
plot(tm(k), sim.LQR.s3.u(k,1), 'color', col.LQR, 'linewidth', 0.8);
plot(tm(k), sim.PI.s3.u(k,1),  'color', col.PI,  'linewidth', 1.2);
plot(tm(k), sim.LQG.s3.u(k,1), 'color', col.LQG, 'linewidth', 1.4);
grid on; xlim([20 40]); xlabel('t (menit)'); ylabel('u_1 steam (%)');
legend('LQR','PI','LQG','location','northeast'); title('(a) Gerakan valve steam akibat noise sensor');
subplot(1,2,2); hold on;
plot(tm(k), sim.LQR.s3.xh(k,1), 'color', [0.78 0.78 0.78], 'linewidth', 0.8);   % indikasi bernoise
plot(tm(k), sim.LQG.s3.xh(k,1), 'color', col.LQG, 'linewidth', 1.6);            % estimasi Kalman
plot(tm(k), sim.LQG.s3.x(k,1),  'k--', 'linewidth', 1.2);                        % nilai sebenarnya
grid on; xlim([20 40]); xlabel('t (menit)'); ylabel('F_s deviasi (kg/s)');
legend('Indikasi flow (bernoise)','Estimasi Kalman','Nilai sebenarnya','location','northeast');
title('(b) Estimasi aliran steam');
print(f, '-dpng', '-r150', fullfile('results','figures','estimasi_kalman.png'));

% Peta pole dan sebaran IAE Monte Carlo
f = figure('visible','off','position',[0 0 1200 440]);
subplot(1,2,1); hold on;
eA = eig(sys.A); eL = ctrl.LQR.E; eK = eig(sys.A - ctrl.LQG.L*sys.C);
plot(real(eA), imag(eA), 'kx', 'markersize', 10, 'linewidth', 1.8);
plot(real(eL), imag(eL), 'o', 'color', col.LQR, 'markerfacecolor', col.LQR, 'markersize', 7);
plot(real(eK), imag(eK), 's', 'color', col.LQG, 'markerfacecolor', col.LQG, 'markersize', 7);
plot([0 0], [-0.02 0.02], 'k-', 'linewidth', 0.8);
grid on; xlim([-0.18 0.01]); ylim([-0.02 0.02]); xlabel('Re (rad/s)'); ylabel('Im (rad/s)');
legend('Open-loop','LQR (A_a - B_aK)','Kalman (A - LC)','location','northwest');
title('(a) Peta pole');
subplot(1,2,2); hold on;
for c = 1:3
    nm = tipe{c}; v = RB.(nm).IAE_T(RB.(nm).stabil); n = numel(v);
    x = c + 0.36*(((1:n)' - 0.5)/n - 0.5);
    plot(x, v, '.', 'color', col.(nm), 'markersize', 9);
    plot([c-0.25 c+0.25], median(v)*[1 1], 'k-', 'linewidth', 2);
end
set(gca, 'xtick', 1:3, 'xticklabel', tipe); xlim([0.5 3.5]); grid on;
ylabel('IAE suhu (degC.s)');
title(sprintf('(b) Monte Carlo \\pm30%%: stabil %d/%d, %d/%d, %d/%d', ...
      sum(RB.LQR.stabil), numel(RB.LQR.stabil), sum(RB.LQG.stabil), numel(RB.LQG.stabil), ...
      sum(RB.PI.stabil), numel(RB.PI.stabil)));
print(f, '-dpng', '-r150', fullfile('results','figures','robustness.png'));
end
