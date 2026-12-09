function lp = loop_input(plant, ctrl, tipe)
%LOOP_INPUT  Transfer loop terbuka di input plant, L(s): u_injeksi -> -u_ctrl.
%   Dipakai untuk analisis margin: sigma_min(I + L(jw)).
A = plant.A; B = plant.B; C = plant.C; n = 4; m = 3; p = 3; Z = @(a,b) zeros(a,b);
switch upper(tipe)
  case 'LQR'
    lp.A = [A Z(n,p); -C Z(p,p)];  lp.B = [B; Z(p,m)];
    lp.C = [ctrl.Kx ctrl.Kz];      lp.D = Z(m,m);
  case 'LQG'
    Am = ctrl.Am; Bm = ctrl.Bm; Cm = ctrl.Cm; L = ctrl.L;
    lp.A = [A, Z(n,n), Z(n,p);
            L*C, Am - Bm*ctrl.Kx - L*Cm, -Bm*ctrl.Kz;
           -C, Z(p,n), Z(p,p)];
    lp.B = [B; Z(n,m); Z(p,m)];
    lp.C = [Z(m,n), ctrl.Kx, ctrl.Kz];  lp.D = Z(m,m);
  case 'PI'   % u_ctrl = -Kp*C*x + Ki*z, dz/dt = -C x  ->  -u_ctrl = Kp*C*x - Ki*z
    lp.A = [A Z(n,p); -C Z(p,p)];  lp.B = [B; Z(p,m)];
    lp.C = [ctrl.Kp*C, -ctrl.Ki];  lp.D = Z(m,m);
end
end
