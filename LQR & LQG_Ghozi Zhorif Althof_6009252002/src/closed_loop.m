function cl = closed_loop(plant, ctrl, tipe)
%CLOSED_LOOP  Sistem loop tertutup kontinu.
%   plant : model plant "sebenarnya" (boleh beda dari model desain)
%   ctrl  : struct pengendali (Kx, Kz, L, model desain Am/Bm/Cm, Kp, Ki)
%   tipe  : 'LQR' (state penuh terukur), 'LQG' (Kalman + LQR), 'PI'
%   Input  : [r(3); d(1); n(4)]   n = noise sensor [Fs T P L]
%   Output : [y(3); u(3); x(4); xhat(4)]
A = plant.A; B = plant.B; Bd = plant.Bd; C = plant.C;
n = 4; m = 3; p = 3; Z = @(a,b) zeros(a,b);
Cn = [Z(p,1) eye(p)];                 % noise yang masuk ke y terukur
switch upper(tipe)
  case 'LQR'   % u = -Kx*(x+n) - Kz*z,  dz/dt = r - (Cx + Cn n)
    Kx = ctrl.Kx; Kz = ctrl.Kz;
    Acl = [A - B*Kx, -B*Kz; -C, Z(p,p)];
    Bcl = [Z(n,p), Bd, -B*Kx; eye(p), Z(p,1), -Cn];
    Ccl = [C, Z(p,p); -Kx, -Kz; eye(n), Z(n,p); eye(n), Z(n,p)];
    Dcl = [Z(p,p+1+n); Z(m,p+1), -Kx; Z(n,p+1+n); Z(n,p+1), eye(n)];
  case 'LQG'   % dxh/dt = Am xh + Bm u + L(ym - Cm xh),  u = -Kx xh - Kz z
    Kx = ctrl.Kx; Kz = ctrl.Kz; L = ctrl.L;
    Am = ctrl.Am; Bm = ctrl.Bm; Cm = ctrl.Cm;
    Acl = [A,       -B*Kx,                 -B*Kz;
           L*C,     Am - Bm*Kx - L*Cm,     -Bm*Kz;
          -C,        Z(p,n),                Z(p,p)];
    Bcl = [Z(n,p), Bd,     Z(n,n);
           Z(n,p), Z(n,1), L*Cn;
           eye(p), Z(p,1), -Cn];
    Ccl = [C, Z(p,n), Z(p,p); Z(m,n), -Kx, -Kz; eye(n), Z(n,n), Z(n,p); Z(n,n), eye(n), Z(n,p)];
    Dcl = Z(p+m+2*n, p+1+n);
  case 'PI'    % u = Kp*(r - ym) + Ki*z,  dz/dt = r - ym
    Kp = ctrl.Kp; Ki = ctrl.Ki;
    Acl = [A - B*Kp*C, B*Ki; -C, Z(p,p)];
    Bcl = [B*Kp, Bd, -B*Kp*Cn; eye(p), Z(p,1), -Cn];
    Ccl = [C, Z(p,p); -Kp*C, Ki; eye(n), Z(n,p); Z(n,n), Z(n,p)];
    Dcl = [Z(p,p+1+n); Kp, Z(m,1), -Kp*Cn; Z(2*n, p+1+n)];
  otherwise
    error('tipe tidak dikenal');
end
cl.A = Acl; cl.B = Bcl; cl.C = Ccl; cl.D = Dcl; cl.tipe = upper(tipe);
end
