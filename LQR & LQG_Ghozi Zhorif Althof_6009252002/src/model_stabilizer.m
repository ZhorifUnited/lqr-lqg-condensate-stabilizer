function sys = model_stabilizer(p)
%MODEL_STABILIZER  Model linear (variabel deviasi) bagian bawah stabilizer.
%   x = [Fs; T; P; L]  aliran steam, suhu bottom, tekanan kolom, level sump
%   u = [u1; u2; u3]   bukaan valve steam, valve gas overhead, valve bottom [%]
%   d = Fin            laju feed dari separator [kg/s]
%   y = [T; P; L]      variabel terukur (transmitter)
%
%   Persamaan (deviasi dari titik operasi):
%   tauv*dFs/dt = -Fs + Kv*u1
%   Mb*cp*dT/dt = ls*Fs - Fin*cp*T - lc*V + cp*(Tin-T0)*d
%   Cp*dP/dt    = V - kgP*P - kg2*u2 + af*d
%   rhoA*dL/dt  = (1-af)*d - kB*u3 - V
%   dengan boilup V = kV*(T - beta*P)

MC = p.Mb*p.cp;
A = [ -1/p.tauv            0                               0                              0;
       p.ls/MC  -(p.Fin*p.cp + p.lc*p.kV)/MC        p.lc*p.kV*p.beta/MC               0;
       0         p.kV/p.Cp                         -(p.kgP + p.kV*p.beta)/p.Cp        0;
       0        -p.kV/p.rhoA                        p.kV*p.beta/p.rhoA                0 ];
B = [ p.Kv/p.tauv   0               0;
      0             0               0;
      0            -p.kg2/p.Cp      0;
      0             0              -p.kB/p.rhoA ];
Bd = [ 0; p.cp*(p.Tin - p.T0)/MC; p.af/p.Cp; (1 - p.af)/p.rhoA ];
C  = [ 0 1 0 0;  0 0 1 0;  0 0 0 1 ];

sys.A = A;  sys.B = B;  sys.Bd = Bd;  sys.C = C;
sys.G = [Bd, [1;0;0;0]];        % masukan noise proses: feed dan steam header
sys.n = 4;  sys.m = 3;  sys.p = 3;
sys.xname = {'Fs','T','P','L'};
sys.uname = {'u1 steam','u2 gas','u3 bottom'};
end
