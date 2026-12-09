function k = desain_kalman(sys, p, opt)
%DESAIN_KALMAN  Kalman filter kontinu (LQE) untuk estimasi state dari y = [T;P;L].
%   dx/dt = A x + B u + G w,   y = C x + v
%   W = E[w w'] (feed flow, steam header),  V = E[v v'] (noise transmitter)
%   Noise tersampling Ts dengan std sigma -> PSD kontinu ~ sigma^2*Ts.
%   Riccati filter (dual LQR):  A*Pf + Pf*A' - Pf*C'*inv(V)*C*Pf + G*W*G' = 0
%   diselesaikan dengan care(A', C', G*W*G', V)  ->  L = Pf*C'/V
W = diag(opt.w.^2);
V = diag(p.sigma(2:4).^2) * p.Ts * opt.vscale;
Pf = care(sys.A', sys.C', sys.G*W*sys.G', V);
L  = Pf*sys.C'/V;
k.L = L;  k.Pf = Pf;  k.E = eig(sys.A - L*sys.C);  k.W = W;  k.V = V;
k.resRiccati = norm(sys.A*Pf + Pf*sys.A' - Pf*sys.C'*(V\sys.C)*Pf + sys.G*W*sys.G');
end
