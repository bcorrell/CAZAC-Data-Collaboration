clear; clc;
close all;

%% Constants
c = physconst('LightSpeed');
Fc = 9.3e9;
lambda = c/Fc;
Tp = 5e-6;

%% Settings
root = 1;
Nzc = 73;
rxFile = "dual_zadoff_towercar.dat";
TX_delay = 0.38e-6;
Nintegrations = -1;
Decim = 2;

%% Hardware Parameters
Fc_rx = 1.85e9;
DAC_Interp = 2;
Fadc = 4e9;
Fdac = 4e9;

%% Read RX File
fid = fopen(rxFile,"rb","ieee-le");
assert(fid >= 0, "Could not open %s",rxFile);
raw_rx = fread(fid,inf,'int16=>double');
fclose(fid);
raw_rx = (raw_rx - mean(raw_rx))/32000;

%% Calculated Parameters
Fdac = Fdac/DAC_Interp;
Fs = Fadc/Decim;
Ts = 1/Fs;
R = Ts*c/2;
Nc = round(Tp*Fs);
PRF = 1/Tp;
Tchip = Tp/Nzc;
BW = 1/Tchip;
BR = ceil(c/(2*BW));
BR_bins = ceil(BR*Fadc/c*2);
LP_BW = ceil(1.1*BW/1e6)*1e6;                                               % Bandwidth for LP filter

N_total = floor(length(raw_rx)/Decim/Nc);
if Nintegrations < 0
    Nintegrations = N_total;
else
    Nintegrations = min(Nintegrations,N_total);
end

%% Generate TX Reference
n = (0:Nzc-1).';
Zc = root*n.*(n+1)/Nzc;
zc1 = exp(-1j*pi*Zc);
zc2 = circshift(zc1,1);
Ns = round(Tp*Fdac);
rep_factor = round(Ns/Nzc);
waveform1 = repelem(zc1,rep_factor);
waveform2 = repelem(zc2,rep_factor);

%% Processing
delay_samples = round(TX_delay*Fadc);
raw_rx = circshift(raw_rx,-delay_samples);
n_raw = (0:length(raw_rx)-1).';
rx_demod = 2*raw_rx .* exp(-1j*2*pi*Fc_rx*n_raw/Fadc);
rx_filtered = lowpass(rx_demod,LP_BW,Fadc);

if Decim > 1
    rx = resample(rx_filtered,1,Decim);
    waveform1 = resample(waveform1,Fs,Fdac);
    waveform2 = resample(waveform2,Fs,Fdac);
end

wf_fft1 = fft(waveform1,Nc);
RPM1 = zeros(Nc,Nintegrations);
for i = 1:Nintegrations
    start_idx = (i-1)*Nc+1;
    stop_idx = start_idx+Nc-1;
    rx_segment = rx(start_idx:stop_idx);
    rx_fft = fft(rx_segment,Nc);
    mf = ifft(rx_fft .* conj(wf_fft1));
    RPM1(:,i) = mf;
end
wf_fft2 = fft(waveform2,Nc);
RPM2 = zeros(Nc,Nintegrations);
for i = 1:Nintegrations
    start_idx = (i-1)*Nc+1;
    stop_idx = start_idx+Nc-1;
    rx_segment = rx(start_idx:stop_idx);
    rx_fft = fft(rx_segment,Nc);
    mf = ifft(rx_fft .* conj(wf_fft2));
    RPM2(:,i) = mf;
end

%% Range-Pulse Map 1
RPM_mag1 = abs(RPM1);
RPM_power1 = RPM_mag1.^2;
RPM_power_db1 = 10*log10(RPM_power1);

%% Range-Doppler Map 1
RDM1 = fftshift(fft(RPM1,[],2),2);
RDM_mag1 = abs(RDM1);
RDM_power1 = RDM_mag1.^2;
RDM_power_db1 = 10*log10(RDM_power1);

%% Range-Pulse Map 2
RPM_mag2 = abs(RPM2);
RPM_power2 = RPM_mag2.^2;
RPM_power_db2 = 10*log10(RPM_power2);

%% Range-Doppler Map 2
RDM2 = fftshift(fft(RPM2,[],2),2);
RDM_mag2 = abs(RDM2);
RDM_power2 = RDM_mag2.^2;
RDM_power_db2 = 10*log10(RDM_power2);

%% Axes
range = (0:Nc-1) * R;
slowtime = (0:Nintegrations-1)*Tp;
doppler = (-floor(Nintegrations/2):ceil(Nintegrations/2)-1)*PRF/Nintegrations;
freq = (-floor(Nc/2):ceil(Nc/2)-1)*Fs/Nc;
velocity = doppler*lambda/2;

%% Plot RPM and RDM 1
figure('Position',[300 300 1000 800]);
subplot(2,2,1);
imagesc(slowtime*1e6,range,RPM_power_db1);
set(gca,"YDir",'normal');
colorbar;
% clim([-20 0]);
ylabel('Range (m)');
xlabel('Slowtime (us)');
title('RPM - Power (dB)');
subplot(2,2,2);
imagesc(velocity,range,RDM_power_db1);
set(gca,"YDir",'normal');
colorbar;
ylabel('Range (m)');
xlabel('Velocity (m/s)');
title('RDM - Power (dB)');
xlim([-100 100]);
% clim([-60 0]);
sgtitle(Tp*1e6 + " us, Nzc = " + Nzc);

subplot(2,2,3);
imagesc(slowtime*1e6,range,RPM_power_db2);
set(gca,"YDir",'normal');
colorbar;
% clim([-20 0]);
ylabel('Range (m)');
xlabel('Slowtime (us)');
title('RPM - Power (dB)');
subplot(2,2,4);
imagesc(velocity,range,RDM_power_db2);
set(gca,"YDir",'normal');
colorbar;
ylabel('Range (m)');
xlabel('Velocity (m/s)');
title('RDM - Power (dB)');
xlim([-100 100]);
sgtitle("Multiplexed Zadoff-Chu (" + Tp*1e6 + " us, Nzc=" + Nzc + ")");

%% Plot Integrated Power
figure('Position',[500 500 2000 500]);
subplot(1,3,1);
plot(range,10*log10(sum(RPM_power1,2)));
xlabel('Range (m)');
ylabel('Integrated Power (dB)');
grid on;
title(Tp*1e6 + " us, Nzc = " + Nzc);
xlim([0 750]);
subplot(1,3,2);
plot(range,10*log10(sum(RPM_power2,2)));
xlabel('Range (m)');
ylabel('Integrated Power (dB)');
grid on;
title(Tp*1e6 + " us, Nzc = " + Nzc);
xlim([0 750]);
subplot(1,3,3);
plot(range,10*log10(sum(RPM_power1,2)));
hold on;
plot(range,10*log10(sum(RPM_power2,2)));
xlabel('Range (m)');
ylabel('Integrated Power (dB)');
grid on;
title("Multiplexed, " + Tp*1e6 + " us, Nzc=" + Nzc);
xlim([0 750]);
sgtitle("Multiplexed Zadoff-Chu Integrated Power");

% %% Plot TX and RX Spectrum
% tx_spectrum1 = abs(fftshift(fft(waveform1,Nc))/Nc).^2;
% tx_spectrum_db1 = 10*log10(tx_spectrum1);
% tx_spectrum2 = abs(fftshift(fft(waveform2,Nc))/Nc).^2;
% tx_spectrum_db2 = 10*log10(tx_spectrum2);
% rx_spectrum_db = 10*log10(rx_spectrum);
% 
% figure;
% subplot(1,2,1);
% plot(freq/1e6,tx_spectrum_db);
% xlabel('Frequency (MHz)');
% ylabel('Power (dB)');
% title('TX Spectrum');
% xlim([-3 3]*BW/1e6);
% grid on;
% 
% subplot(1,2,2);
% plot(freq/1e6,rx_spectrum_db);
% xlabel('Frequency (MHz)');
% ylabel('Power (dB)');
% title('RX Spectrum');
% xlim([-3 3]*BW/1e6);
% grid on;
% sgtitle(Tp*1e6 + " us Zadoff-Chu (Nzc=" + Nzc + "), BW = " + BW/1e6 + " MHz");