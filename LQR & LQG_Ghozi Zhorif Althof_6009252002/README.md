# Desain LQR dan LQG pada Condensate Stabilizer

Tugas EAS mata kuliah **Kontrol Otomatik Lanjut** (Semester Ganjil 2026/2027), Departemen Teknik Fisika ITS.
Penulis: Ghozi Zhorif Althof (NRP 6009252002). Dosen: Dr. Bambang Lelono Widjiantoro.
Repositori: https://github.com/ZhorifUnited/lqr-lqg-condensate-stabilizer

Repositori ini berisi kode MATLAB untuk merancang dan menganalisis tiga pengendali pada model linear bagian bawah *condensate stabilizer* (kolom + reboiler steam):

| Pengendali | Pengukuran yang dipakai | Keterangan |
|---|---|---|
| **LQR (LQI)** | Fs, T, P, L | umpan balik state penuh + aksi integral |
| **LQG** | T, P, L (bernoise) | Kalman filter (LQE) + gain LQR yang sama |
| **PI** | T, P, L | baseline desentralisasi, tuning SIMC |

## Model

State `x = [Fs; T; P; L]` (aliran steam, suhu bottom, tekanan kolom, level sump), input `u = [u1; u2; u3]` (bukaan valve steam, gas overhead, bottom, dalam %), gangguan `d` = laju feed dari separator.

```
tauv*dFs/dt = -Fs + Kv*u1
Mb*cp*dT/dt = ls*Fs - Fin*cp*T - lc*V + cp*(Tin-T0)*d
Cp*dP/dt    = V - kgP*P - kg2*u2 + af*d
rhoA*dL/dt  = (1-af)*d - kB*u3 - V,      V = kV*(T - beta*P)
```

> **Catatan penting:** parameter di `src/param_stabilizer.m` adalah **nilai representatif (asumsi engineering)**, bukan hasil identifikasi data plant mana pun. Angka hasil simulasi tidak boleh dibaca sebagai prediksi kinerja unit tertentu. Ganti parameter di file tersebut bila tersedia data yang diizinkan.

## Cara menjalankan

1. Buka MATLAB (R2016b atau lebih baru, dengan Control System Toolbox), lalu masuk ke folder repo ini.
2. Jalankan:
   ```matlab
   main
   ```
3. Hasil tersimpan di `results/`:
   - `log_hasil.txt`: seluruh angka (gain, pole, margin, metrik performansi, Monte Carlo)
   - `hasil.mat`: semua variabel desain dan hasil
   - `ts_*.csv`, `sigma_*.csv`, `mc_*.csv`: data mentah untuk grafik
   - `figures/`: grafik respons dan margin

Set `doPlot = false;` sebelum `main` untuk melewati pembuatan grafik.

## Struktur

```
main.m                     alur utama: model -> desain -> kestabilan -> performansi -> robustness
src/param_stabilizer.m     parameter dan titik operasi
src/model_stabilizer.m     matriks A, B, Bd, C, G
src/desain_lqr.m           LQR dengan state integral (LQI), aturan Bryson
src/desain_kalman.m        Kalman filter kontinu (Riccati dual via care)
src/desain_pi.m            baseline PI desentralisasi (SIMC)
src/closed_loop.m          sistem loop tertutup LQR / LQG / PI (plant boleh beda dari model)
src/loop_input.m           transfer loop terbuka di input plant
src/analisis_margin.m      sigma_min(I+L), margin simultan, GM per kanal
src/simulasi.m             simulasi lsim
src/metrik.m               overshoot, rise/settling time, IAE, ISE, energi kontrol
src/robust_mc.m            Monte Carlo +-30% (barisan Halton, deterministik)
src/halton.m               barisan Halton
src/plot_hasil.m           grafik
data/noise_N7201.mat       realisasi noise sensor (agar hasil selalu sama setiap run)
```

## Ringkasan hasil

| Indikator | LQR | LQG | PI |
|---|---|---|---|
| min sigma_min(I+L) / PM minimal | 1,00 / 60° | 0,64 / 37° | 0,96 / 58° |
| Settling step suhu +2 °C (menit) | 10,3 | 10,3 | 23,6 |
| Interaksi ke level (mm) | 1 | 1 | 67 |
| Simpangan suhu maks, feed +10% (°C) | 0,20 | 0,27 | 0,56 |
| Std gerakan valve steam akibat noise (%) | 3,85 | 0,33 | 0,65 |
| Stabil pada Monte Carlo ±30% (200 sampel) | 200/200 | 200/200 | 200/200 |

## Lisensi

MIT, lihat `LICENSE`.
