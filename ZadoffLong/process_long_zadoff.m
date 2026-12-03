clear; clc;
close all;

c = 3e8;
Tp = 5e-6;
PRF = 1/Tp;
fc = 9.3e9;
lambda = c/fc;

fadc = 4e9;
fdac = 4e9;
interp = 4;
decim = 4;
Fs = fadc/decim;
Nintegrations = 100;
Ts = 1/Fs;


BW = 50e6;
Nzc = nearestPrime(round(Tp*BW));

rxFile = "50mhz_towercar1.dat";

fid = fopen(rxFile, "rb", "ieee-le");
assert(fid >= 0, "Could not open %s", rxFile);

raw = fread(fid, inf, "int16=>double");
fclose(fid);

assert(mod(length(raw),2) == 0, ...
    "RX file does not contain complete I/Q pairs.");

I = raw(1:2:end);
Q = raw(2:2:end);
rx = complex(I,Q);

decimator = 1;

b = fir1(160, 60e6/(Fs/2));
% rx = filter(b,1,rx);
rx = decimate(rx,2*decimator);
rx = circshift(rx,-220);

rx_spectrum = 20*log10(abs(fftshift(fft(rx))));

I = real(rx);
Q = imag(rx);

Nadc = length(rx);

f = (-Nadc/2:Nadc/2-1) .* Fs/Nadc/2;
t = (0:Nadc-1) .* 1/Fs;

%% TX Reference
root = 1;
n = (0:Nzc-1).';
waveform = -exp(-1j*pi*root.*n.*(n+1)/Nzc);
N = length(waveform);
t1 = linspace(1,N,N);
t2 = linspace(1,N,2500);
%% Processing

Nc = 2500;
rx_slice = rx(1:Nc);
rx_slice = interp1(t2,rx_slice,t1,'linear');
rx_slice_spectrum = 20*log10(abs(fftshift(fft(rx_slice))));


wf_fft = fft(waveform.');
RPM = zeros(Nzc,Nintegrations);
for i=1:Nintegrations
    start_idx = (i-1)*Nc+1;
    rx_slice = rx(start_idx:start_idx+Nc-1);
    rx_slice = interp1(t2,rx_slice,t1,'linear');
    rx_fft = fft(rx_slice);
    mf = ifft(rx_fft .* conj(wf_fft));
    RPM(:,i) = resample(mf,Nc,Nc);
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
range = (0:Nzc-1) * Tp/Nzc/2*c;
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
sgtitle("Zadoff-Chu, (" + Tp*1e6 + " us, Nzc=73)");

%% Plot Integrated Power
integratedPower = sum(RPM_power,2);
subplot(1,3,3);
plot(range,10*log10(integratedPower));
xlabel('Range (m)');
ylabel('Integrated Power (dB)');
grid on;
title('Integrated Power (dB)');
xlim([0 750]);

%% Plot TX and RX Spectrum
tx_spectrum = abs(fftshift(fft(waveform,Nc))/Nc).^2;
tx_spectrum_db = 10*log10(tx_spectrum);
rx_spectrum_db = 10*log10(rx_spectrum);

figure;
subplot(1,2,1);
plot(freq/1e6,tx_spectrum_db);
xlabel('Frequency (MHz)');
ylabel('Power (dB)');
title('TX Spectrum');
xlim([-3 3]*BW/1e6);
grid on;

% subplot(1,2,2);
% plot(freq/1e6,rx_spectrum_db);
% xlabel('Frequency (MHz)');
% ylabel('Power (dB)');
% title('RX Spectrum');
% xlim([-3 3]*BW/1e6);
% grid on;
% title("RX Spectrum");
% sgtitle("Zadoff-Chu, (" + Tp*1e6 + " us, Nzc=73)");
