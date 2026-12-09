function M = metrik(out, kanal, amp, t0)
%METRIK  Indeks performansi respons.
%   kanal : indeks output yang diberi step setpoint (0 bila uji gangguan)
%   amp   : amplitudo step,  t0 : waktu step [s]
t = out.t; y = out.y; u = out.u; e = out.r - y;
i = t >= t0; tt = t(i) - t0;
M.IAE = trapz(t, abs(e));                 % per output
M.ISE = trapz(t, e.^2);
M.Eu  = trapz(t, u.^2);                   % energi kontrol per input
M.umax = max(abs(u));
M.ymax = max(abs(y));
if kanal > 0
    yk = y(i,kanal);
    M.OS = max(0, (max(yk*sign(amp)) - abs(amp))/abs(amp)*100);
    k10 = find(yk*sign(amp) >= 0.1*abs(amp), 1); k90 = find(yk*sign(amp) >= 0.9*abs(amp), 1);
    M.tr = (tt(k90) - tt(k10))/60;                          % menit
    ko = find(abs(yk - amp) > 0.02*abs(amp));
    if isempty(ko), M.ts = 0; else, M.ts = tt(min(ko(end)+1, numel(tt)))/60; end
    oth = setdiff(1:3, kanal);
    M.interaksi = max(abs(y(:,oth)));                       % deviasi output lain
end
end
