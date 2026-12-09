function c = desain_pi(sys, opt)
%DESAIN_PI  Baseline PI desentralisasi (pairing DCS: T-u1, P-u2, L-u3), aturan SIMC.
%   u_i = Kc_i*(e_i + (1/tauI_i)*int e_i),  e = r - y
G0 = sys.C*((-sys.A + 1e-9*eye(sys.n))\sys.B);   % gain DC (level: integrator)
lam = sort(abs(eig(sys.A)));                    % konstanta waktu dominan
% Loop suhu: orde-1 + lag valve (diperlakukan sebagai delay efektif)
k1 = G0(1,1);  tau1 = 1/lam(2);  th1 = opt.tauv;  tc1 = opt.tc(1);
Kc1 = tau1/(k1*(tc1+th1));  ti1 = min(tau1, 4*(tc1+th1));
% Loop tekanan: orde-1 cepat
k2 = G0(2,2);  tau2 = 1/abs(sys.A(3,3));  tc2 = opt.tc(2);
Kc2 = tau2/(k2*tc2);  ti2 = min(tau2, 4*tc2);
% Loop level: integrator murni, slope k3' = B(4,3)
k3 = sys.B(4,3);  tc3 = opt.tc(3);
Kc3 = 1/(k3*tc3);  ti3 = 4*tc3;
c.Kp = diag([Kc1 Kc2 Kc3]);
c.Ki = diag([Kc1/ti1 Kc2/ti2 Kc3/ti3]);
c.tauI = [ti1 ti2 ti3];
end
