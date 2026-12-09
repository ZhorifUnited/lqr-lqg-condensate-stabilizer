function p = param_stabilizer()
%PARAM_STABILIZER  Parameter representatif condensate stabilizer + reboiler.
%   Nilai di bawah adalah ASUMSI ENGINEERING yang wajar untuk stabilizer
%   tanpa kondensor (non-refluxed) dengan reboiler steam. Bukan data plant.
%   Ganti nilai di sini bila tersedia data desain/historian yang diizinkan.

% --- Titik operasi nominal -------------------------------------------
p.Fin   = 10.0;    % laju feed kondensat               [kg/s]
p.af    = 0.05;    % fraksi uap (flash) pada feed      [-]
p.Tin   = 100;     % suhu feed setelah preheater       [degC]
p.T0    = 170;     % suhu bottom/reboiler              [degC]
p.P0    = 8.5;     % tekanan kolom                     [barg]
p.L0    = 1.5;     % level sump                        [m]
p.V0    = 2.0;     % laju boilup (uap dari reboiler)   [kg/s]

% --- Sifat fisik -------------------------------------------------------
p.cp    = 2.6;     % kalor jenis kondensat             [kJ/(kg.K)]
p.lc    = 300;     % kalor laten penguapan kondensat   [kJ/kg]
p.ls    = 2000;    % kalor laten steam MP              [kJ/kg]
p.rho   = 620;     % densitas cairan bottom            [kg/m^3]

% --- Kapasitas dan sensitivitas ---------------------------------------
p.Mb    = 25000;   % massa termal efektif (cairan+tray+logam) [kg]
p.kV    = 0.10;    % sensitivitas boilup thd superheat [kg/(s.degC)]
p.beta  = 4.0;     % kenaikan titik didih per bar      [degC/bar]
p.Cp    = 30;      % kapasitansi uap kolom (dm/dP)     [kg/bar]
p.Dcol  = 1.6;     % diameter sump kolom               [m]
p.dPv   = 2.0;     % beda tekanan pada valve gas       [bar]
p.tauv  = 15;      % konstanta waktu valve + aliran steam [s]
p.u0    = 50;      % bukaan valve nominal              [%]

% --- Turunan dari kesetimbangan steady state --------------------------
p.Fs0  = (p.Fin*p.cp*(p.T0-p.Tin) + p.lc*p.V0)/p.ls;  % steam [kg/s]
p.Fg0  = p.V0 + p.af*p.Fin;                           % gas overhead [kg/s]
p.FB0  = (1-p.af)*p.Fin - p.V0;                       % bottom product [kg/s]
p.rhoA = p.rho*pi*(p.Dcol/2)^2;                       % [kg/m]
p.Kv   = p.Fs0/p.u0;          % gain valve steam      [kg/s per %]
p.kg2  = p.Fg0/p.u0;          % gain valve gas        [kg/s per %]
p.kgP  = p.Fg0/(2*p.dPv);     % dFg/dP (valve akar)   [kg/s per bar]
p.kB   = p.FB0/p.u0;          % gain valve bottom     [kg/s per %]

% --- Noise sensor (standar deviasi per sampel, Ts = 1 s) --------------
p.Ts    = 1;                        % periode sampling DCS [s]
p.sigma = [0.08 0.15 0.02 0.01];    % [Fs kg/s, T degC, P bar, L m]
end
