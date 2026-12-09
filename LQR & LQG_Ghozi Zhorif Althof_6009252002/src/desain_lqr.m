function c = desain_lqr(sys, opt)
%DESAIN_LQR  LQR dengan aksi integral (LQI) untuk setpoint tracking.
%   State augmentasi: xa = [x; z],  dz/dt = r - y
%   J = int( xa'*Q*xa + u'*R*u ) dt,  u = -Kx*x - Kz*z
%   Q dan R dipilih dengan aturan Bryson: 1/(deviasi maksimum)^2.
A = sys.A; B = sys.B; C = sys.C; n = sys.n; m = sys.m; p = sys.p;
Aa = [A zeros(n,p); -C zeros(p,p)];
Ba = [B; zeros(p,m)];
Q  = diag([1./opt.xmax.^2, 1./opt.zmax.^2]);
R  = eye(m)/opt.umax^2;
[K, P, E] = lqr(Aa, Ba, Q, R);
c.K = K;  c.Kx = K(:,1:n);  c.Kz = K(:,n+1:end);
c.P = P;  c.E = E;  c.Q = Q;  c.R = R;  c.Aa = Aa;  c.Ba = Ba;
c.resARE = norm(Aa'*P + P*Aa - P*Ba*(R\Ba')*P + Q);
end
