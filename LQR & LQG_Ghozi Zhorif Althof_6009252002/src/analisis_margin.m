function mg = analisis_margin(plant, ctrl, tipe, w)
%ANALISIS_MARGIN  Margin kestabilan MIMO di input plant.
%   (1) smin = min_w sigma_min(I + L(jw))  -> margin simultan terjamin:
%       GM dalam [1/(1+smin), 1/(1-smin)],  PM >= 2*asin(smin/2)
%   (2) GM per kanal (loop lain tertutup) dengan memindai faktor gain k
%       pada kanal input i plant dan memeriksa eigenvalue loop tertutup.
lp = loop_input(plant, ctrl, tipe);
nw = numel(w); s = zeros(nw,1); m = size(lp.B,2);
for i = 1:nw
    Lw = lp.C*((1j*w(i)*eye(size(lp.A)) - lp.A)\lp.B) + lp.D;
    s(i) = min(svd(eye(m) + Lw));
end
[mg.smin, im] = min(s);  mg.wmin = w(im);  mg.sigma = s;
if mg.smin < 1
    mg.GMlow = 1/(1+mg.smin); mg.GMhigh = 1/(1-mg.smin);
else
    mg.GMlow = 1/(1+mg.smin); mg.GMhigh = Inf;
end
mg.PM = 2*asin(min(mg.smin,2)/2)*180/pi;
% GM per kanal
kgrid = logspace(-2, 2, 401);
mg.kmin = zeros(1,3); mg.kmax = zeros(1,3);
for ch = 1:3
    ok = false(size(kgrid));
    for j = 1:numel(kgrid)
        pl = plant; S = eye(3); S(ch,ch) = kgrid(j); pl.B = plant.B*S;
        cl = closed_loop(pl, ctrl, tipe);
        ok(j) = max(real(eig(cl.A))) < -1e-9;
    end
    i1 = find(abs(kgrid-1) == min(abs(kgrid-1)), 1);
    lo = i1; while lo > 1 && ok(lo-1), lo = lo-1; end
    hi = i1; while hi < numel(kgrid) && ok(hi+1), hi = hi+1; end
    mg.kmin(ch) = kgrid(lo);  mg.kmax(ch) = kgrid(hi);
end
end
