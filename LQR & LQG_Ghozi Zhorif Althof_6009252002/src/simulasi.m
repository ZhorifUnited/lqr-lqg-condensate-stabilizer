function out = simulasi(cl, t, r, d, nz)
%SIMULASI  Simulasi loop tertutup linear dengan lsim.
%   r : N x 3 setpoint (deviasi),  d : N x 1 feed,  nz : N x 4 noise sensor
U = [r d nz];
sys = ss(cl.A, cl.B, cl.C, cl.D);
Y = lsim(sys, U, t);
out.t = t;  out.y = Y(:,1:3);  out.u = Y(:,4:6);
out.x = Y(:,7:10);  out.xh = Y(:,11:14);  out.r = r;
end
