clear; clc;
close all;

%% Constants
c = physconst('LightSpeed');
Fc = 9.3e9;
lambda = c/Fc;
Tp = 5e-6;

%% Settings
rxFile = "barker13_towercar.dat";
TX_delay = 0.3e-6;
Nintegrations = -1;
barker = [1 1 1 1 1 -1 -1 1 1 -1 1 -1 1].';
Nchips = length(barker);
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
Tchip = Tp/Nchips;
chipRate = 1/Tchip;
BW = chipRate;
PRF = 1/Tp;

N_total = floor(length(raw_rx)/Decim/Nc);
if Nintegrations < 0
    Nintegrations = N_total;
else
    Nintegrations = min(Nintegrations,N_total);
end

%% Generate TX Reference
Ns = round(Tp*Fdac);
n = (0:Ns-1).';
t = n/Fdac;
chip_idx = floor(n*Nchips/Ns) + 1;
chip_idx(chip_idx > Nchips) = Nchips;
waveform = complex(barker(chip_idx));

if Fs ~= Fdac
    waveform = resample(waveform,Fs,Fdac);
end


%% Processing
delay_samples = round(TX_delay*Fadc);
raw_rx = circshift(raw_rx,-delay_samples);
n_raw = (0:length(raw_rx)-1).';
rx_demod = 2*raw_rx .* exp(-1j*2*pi*Fc_rx*n_raw/Fadc);
rx_filtered = lowpass(rx_demod,BW,Fadc);

if Decim > 1
    rx = resample(rx_filtered,1,Decim);
    waveform = resample(waveform,Fs,Fdac);
end

wf_fft = fft(waveform,Nc);
RPM = zeros(Nc,Nintegrations);
rx_spectrum = zeros(Nc,1);
for i = 1:Nintegrations
    start_idx = (i-1)*Nc+1;
    stop_idx = start_idx+Nc-1;
    rx_segment = rx(start_idx:stop_idx);
    rx_fft = fft(rx_segment,Nc);
    mf = ifft(rx_fft .* conj(wf_fft));
    RPM(:,i) = mf;
    rx_spectrum = rx_spectrum + abs(fftshift(fft(rx_segment,Nc))/Nc).^2;
end

%% Range-Pulse Map
RPM_mag = abs(RPM);
RPM_power = RPM_mag.^2;
RPM_power_db = 10*log10(RPM_power);

%% Range-Doppler Map
RDM = fftshift(fft(RPM,[],2),2);
RDM_mag = abs(RDM);
RDM_power = RDM_mag.^2;
RDM_power_db = 10*log10(RDM_power);

%% Axes
range = (0:Nc-1).' * R;
slowtime = (0:Nintegrations-1)*Tp;
doppler = (-floor(Nintegrations/2):ceil(Nintegrations/2)-1)*PRF/Nintegrations;
freq = (-floor(Nc/2):ceil(Nc/2)-1)*Fs/Nc;
velocity = doppler*lambda/2;

%% Plot RPM and RDM
figure('Position',[500 500 2000 500]);
subplot(1,3,1);
imagesc(slowtime*1e6,range,RPM_power_db);
set(gca,"YDir",'normal');
colorbar;
ylabel('Range (m)');
xlabel('Slowtime (us)');
title('RPM - Power (dB)');
subplot(1,3,2);
imagesc(velocity,range,RDM_power_db);
set(gca,"YDir",'normal');
colorbar;
ylabel('Range (m)');
xlabel('Velocity (m/s)');
title('RDM - Power (dB)');
xlim([-100 100]);
sgtitle("Barker-" + Nchips + " (" + Tp*1e6 + " us, BW = " + chipRate/1e6 + " MHz)");

%% Plot Integrated Power
integratedPower = sum(RPM_power,2);
subplot(1,3,3);
plot(range,10*log10(integratedPower));
xlabel('Range (m)');
ylabel('Integrated Power (dB)');
grid on;
title('Integrated Power (dB)');
xlim([0 750]);

% %% Plot TX and RX Spectrum
% tx_spectrum = abs(fftshift(fft(waveform,Nc))/Nc).^2;
% tx_spectrum_db = 10*log10(tx_spectrum);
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
% sgtitle("Barker-" + Nchips + " (" + Tp*1e6 + " us, BW = " + chipRate/1e6 + " MHz)");
