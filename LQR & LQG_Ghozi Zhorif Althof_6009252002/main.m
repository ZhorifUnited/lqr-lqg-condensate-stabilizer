clear; clc; close all;
addpath('src');
if ~exist('results', 'dir'), mkdir('results'); end
if ~exist(fullfile('results','figures'), 'dir'), mkdir(fullfile('results','figures')); end
if exist('doPlot', 'var') ~= 1, doPlot = true; end
flog = fullfile('results', 'log_hasil.txt');
if exist(flog, 'file'), delete(flog); end
diary(flog); diary on;

%% 1. Model dan analisis open-loop ---------------------------------------
p   = param_stabilizer();
sys = model_stabilizer(p);
A = sys.A; B = sys.B; C = sys.C; n = sys.n;
fprintf('=== 1. MODEL ===\n');
fprintf('Titik operasi: Fs0 = %.3f kg/s, Fg0 = %.2f kg/s, FB0 = %.2f kg/s\n', p.Fs0, p.Fg0, p.FB0);
disp('A ='); disp(A); disp('B ='); disp(B); disp('Bd ='); disp(sys.Bd');
eA = eig(A);
fprintf('Pole open-loop: '); fprintf('%.5f  ', sort(real(eA))); fprintf('\n');
fprintf('Konstanta waktu: tauv = %.0f s, tekanan = %.0f s, termal = %.0f s (%.1f menit), level = integrator\n', ...
        p.tauv, 1/abs(eA(abs(eA+0.0344)<0.01)), 1/min(abs(eA(abs(eA)>1e-9))), 1/min(abs(eA(abs(eA)>1e-9)))/60);
Co = ctrb(A, B); Ob = obsv(A, C);
fprintf('rank ctrb = %d, rank obsv = %d (n = %d)\n', rank(Co), rank(Ob), n);
fprintf('rank [A B; C 0] = %d (syarat aksi integral: %d)\n', rank([A B; C zeros(3)]), n+3);
G0 = C*((-A + 1e-9*eye(n))\B);
disp('Gain statik (T,P baris 1-2; level = laju, integrator):'); disp(G0(1:2,:));

%% 2. Desain LQR (LQI) ----------------------------------------------------
optL.xmax = [0.2 1.0 0.1 0.1];      % Fs[kg/s] T[degC] P[bar] L[m]
optL.zmax = [120 12 30];            % integral error maksimum [degC.s bar.s m.s]
optL.umax = 10;                     % gerakan valve maksimum [%]
lqrC = desain_lqr(sys, optL);
fprintf('\n=== 2. DESAIN LQR (LQI) ===\n');
disp('Kx ='); disp(lqrC.Kx); disp('Kz ='); disp(lqrC.Kz);
fprintf('||residu ARE|| = %.2e\n', lqrC.resARE);
fprintf('Pole loop tertutup LQR: '); fprintf('%.5f%+.5fj  ', [real(lqrC.E) imag(lqrC.E)]'); fprintf('\n');

%% 3. Desain Kalman filter dan LQG ---------------------------------------
optK.w = [0.3 0.02];                % std noise proses: feed [kg/s], steam header [kg/s]
optK.vscale = 4;                    % faktor konservatif noise sensor
kal = desain_kalman(sys, p, optK);
fprintf('\n=== 3. DESAIN KALMAN (LQE) ===\n');
disp('L ='); disp(kal.L);
fprintf('||residu Riccati filter|| = %.2e\n', kal.resRiccati);
fprintf('Pole estimator A-LC: '); fprintf('%.5f%+.5fj  ', [real(kal.E) imag(kal.E)]'); fprintf('\n');

%% 4. Baseline PI ---------------------------------------------------------
optP.tauv = p.tauv; optP.tc = [300 30 600];   % closed-loop time constant [s]
piC = desain_pi(sys, optP);
fprintf('\n=== 4. BASELINE PI (SIMC) ===\n');
fprintf('Kc = [%.3f %.3f %.3f], tauI = [%.0f %.1f %.0f] s\n', diag(piC.Kp), piC.tauI);

ctrl.LQR = lqrC;
ctrl.LQG = lqrC; ctrl.LQG.L = kal.L; ctrl.LQG.Am = A; ctrl.LQG.Bm = B; ctrl.LQG.Cm = C;
ctrl.PI  = piC;
tipe = {'LQR','LQG','PI'};

%% 5. Analisis kestabilan -------------------------------------------------
fprintf('\n=== 5. KESTABILAN ===\n');
w = logspace(-6, 1, 1500);
for c = 1:3
    cl = closed_loop(sys, ctrl.(tipe{c}), tipe{c});
    ev = eig(cl.A);
    mg = analisis_margin(sys, ctrl.(tipe{c}), tipe{c}, w);
    hasil.(tipe{c}).eig = ev;  hasil.(tipe{c}).mg = mg;
    fprintf('%s: max Re(pole) = %.5f | sigma_min(I+L) = %.3f -> GM [%.2f, %s], PM >= %.1f deg\n', ...
        tipe{c}, max(real(ev)), mg.smin, mg.GMlow, num2str(mg.GMhigh,'%.2f'), mg.PM);
    fprintf('     GM per kanal (loop lain tertutup): k_min = [%.2f %.2f %.2f], k_max = [%.2f %.2f %.2f]\n', mg.kmin, mg.kmax);
end
clG = closed_loop(sys, ctrl.LQG, 'LQG');
eSep = sort(abs([lqrC.E; kal.E])); eCl = sort(abs(eig(clG.A)));
fprintf('Prinsip separasi: max |selisih pole| = %.2e\n', max(abs(eSep - eCl)));

%% 6. Simulasi performansi ------------------------------------------------
fprintf('\n=== 6. PERFORMANSI ===\n');
t = (0:1:7200)'; N = numel(t); t0 = 300;
fnoise = fullfile('data', 'noise_N7201.mat');
if exist(fnoise, 'file'), S = load(fnoise); NZ = S.NZ;
else
    rng(1);
    NZ = randn(N, 4); save(fnoise, 'NZ', '-v7');
end
nz = NZ .* repmat(p.sigma, N, 1);
z3 = zeros(N,3); z1 = zeros(N,1); z4 = zeros(N,4);
rT = z3; rT(t >= t0, 1) = 2;            % S1: setpoint suhu +2 degC
dF = z1; dF(t >= t0) = 1.0;             % S2: feed +1 kg/s (+10 %)
for c = 1:3
    cl = closed_loop(sys, ctrl.(tipe{c}), tipe{c});
    s1 = simulasi(cl, t, rT, z1, z4);  M1 = metrik(s1, 1, 2, t0);
    s2 = simulasi(cl, t, z3, dF, z4);  M2 = metrik(s2, 0, 0, t0);
    s3 = simulasi(cl, t, z3, z1, nz);  M3 = metrik(s3, 0, 0, t0);   % S3: noise saja
    k = t >= 600;
    M3.stdy = std(s3.y(k,:)); M3.stdu = std(s3.u(k,:));
    if strcmp(tipe{c}, 'PI'), M3.rmse = [NaN NaN];
    else, M3.rmse = sqrt(mean((s3.xh(k,1:2) - s3.x(k,1:2)).^2)); end
    sim.(tipe{c}) = struct('s1', s1, 's2', s2, 's3', s3);
    met.(tipe{c}) = struct('M1', M1, 'M2', M2, 'M3', M3);
    fprintf('%s\n', tipe{c});
    fprintf('  S1 setpoint T+2: OS = %.2f %%, tr = %.1f mnt, ts(2%%) = %.1f mnt, IAE_T = %.0f, interaksi max |P| = %.4f bar, |L| = %.4f m, max|u| = [%.1f %.1f %.1f] %%\n', ...
        M1.OS, M1.tr, M1.ts, M1.IAE(1), M1.interaksi, M1.umax);
    fprintf('  S2 feed +10%%  : max|T| = %.3f, max|P| = %.4f, max|L| = %.4f, IAE = [%.0f %.1f %.1f], max|u| = [%.1f %.1f %.1f] %%\n', ...
        M2.ymax, M2.IAE, M2.umax);
    fprintf('  S3 noise      : std y = [%.4f %.4f %.4f], std u = [%.2f %.2f %.2f] %%, RMSE estimasi [Fs T] = [%.4f %.4f]\n', ...
        M3.stdy, M3.stdu, M3.rmse);
end

%% 7. Robustness Monte Carlo ---------------------------------------------
fprintf('\n=== 7. ROBUSTNESS (Monte Carlo, Halton, +-30%%, 200 sampel) ===\n');
RB = robust_mc(p, ctrl, 200, 0.30);
for c = 1:3
    Rc = RB.(tipe{c});
    fprintf('%s: stabil %d/200 | max Re(pole) terburuk = %.5f | IAE_T median %.0f [%.0f - %.0f] | OS_T maks %.1f %%\n', ...
        tipe{c}, sum(Rc.stabil), max(Rc.maxre), median(Rc.IAE_T(Rc.stabil)), ...
        min(Rc.IAE_T(Rc.stabil)), max(Rc.IAE_T(Rc.stabil)), max(Rc.OS_T(Rc.stabil)));
end

%% 8. Simpan hasil --------------------------------------------------------
save(fullfile('results', 'hasil.mat'), 'p', 'sys', 'ctrl', 'hasil', 'met', 'RB', 'optL', 'optK', 'optP', '-v7');
for c = 1:3
    s = sim.(tipe{c});
    dlmwrite(fullfile('results', ['ts_' tipe{c} '.csv']), ...
        [t s.s1.y s.s1.u s.s2.y s.s2.u s.s3.y s.s3.u s.s3.x s.s3.xh], 'precision', 8);
    dlmwrite(fullfile('results', ['sigma_' tipe{c} '.csv']), [w(:) hasil.(tipe{c}).mg.sigma], 'precision', 8);
    dlmwrite(fullfile('results', ['mc_' tipe{c} '.csv']), ...
        [RB.(tipe{c}).stabil RB.(tipe{c}).maxre RB.(tipe{c}).IAE_T RB.(tipe{c}).OS_T], 'precision', 8);
end
diary off;

%% 9. Grafik --------------------------------------------------------------
if doPlot
    plot_hasil(sim, hasil, RB, t, w, tipe, sys, ctrl);
end
disp('Selesai. Hasil di folder results/.');
