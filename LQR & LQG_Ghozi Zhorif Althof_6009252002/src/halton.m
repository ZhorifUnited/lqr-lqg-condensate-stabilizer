function H = halton(N, d)
%HALTON  Barisan Halton (deterministik) di [0,1]^d, N titik.
%   Dipakai agar sampel Monte Carlo selalu sama setiap kali dijalankan.
pr = [2 3 5 7 11 13 17 19 23 29];
H = zeros(N, d);
for j = 1:d
    b = pr(j);
    for i = 1:N
        f = 1; r = 0; k = i;
        while k > 0
            f = f/b; r = r + f*mod(k, b); k = floor(k/b);
        end
        H(i,j) = r;
    end
end
end
