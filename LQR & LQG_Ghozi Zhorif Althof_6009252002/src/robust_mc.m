function R = robust_mc(p, ctrl, Nmc, delta)
%ROBUST_MC  Uji robustness: parameter plant divariasikan +-delta (Halton),
%   pengendali tetap hasil desain nominal. Dicatat: stabil/tidak, pole
%   paling kanan, dan IAE suhu untuk step setpoint T +2 degC.
nama = {'Mb','kV','beta','Cp','rhoA','tauv','Kv','kg2','kB'};
H = halton(Nmc, numel(nama));
fak = 1 + delta*(2*H - 1);                     % faktor pengali 1 +- delta
tipe = {'LQR','LQG','PI'};
t = (0:2:3600)'; N = numel(t);
r = zeros(N,3); r(t >= 60, 1) = 2;
R.fak = fak; R.nama = nama;
for c = 1:3
    R.(tipe{c}).stabil = false(Nmc,1);
    R.(tipe{c}).maxre  = zeros(Nmc,1);
    R.(tipe{c}).IAE_T  = nan(Nmc,1);
    R.(tipe{c}).OS_T   = nan(Nmc,1);
end
for k = 1:Nmc
    pk = p;
    for j = 1:numel(nama)
        pk.(nama{j}) = p.(nama{j})*fak(k,j);
    end
    plant = model_stabilizer(pk);
    for c = 1:3
        cl = closed_loop(plant, ctrl.(tipe{c}), tipe{c});
        mr = max(real(eig(cl.A)));
        R.(tipe{c}).maxre(k) = mr;
        R.(tipe{c}).stabil(k) = mr < -1e-9;
        if mr < -1e-9
            o = simulasi(cl, t, r, zeros(N,1), zeros(N,4));
            M = metrik(o, 1, 2, 60);
            R.(tipe{c}).IAE_T(k) = M.IAE(1);  R.(tipe{c}).OS_T(k) = M.OS;
        end
    end
end
end
