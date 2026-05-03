close all;

x = load('Renesas_Radar_Data_Sel_0_fc_765_bw_120.mat');
targetBin = 32;

td = x.data_td;
fd = x.data_fd;
num_rejSamp = 120;
numSamp = size(td)(1);
numChirps = 512;
td_chop = td(num_rejSamp+1:end,1,1,:);
td_win = td_chop.*hamming(numSamp-num_rejSamp);
zeros_pad = zeros(num_rejSamp,1,1,numChirps);
td_pad = [zeros_pad;td_win];
fd_pad = fft(td_pad,size(td_pad)(1),1);
rms_fd_pad = mean(abs(fd_pad).^2,4);
figure(1);
subplot(1,2,1);
plot(real(td(:,1,1,:)));
title("Real part");
grid;
subplot(1,2,2);
plot(imag(td(:,1,1,:)));
title("Imag part");
grid;

figure(2);
plot(10*log10(rms_fd_pad/max(rms_fd_pad)));
title("RME of range spectrum across chirps")
grid;

figure(3);
plot((unwrap(angle(fd_pad(targetBin,1,1,:))))*180/pi);
title("Phase over slow time"); ylabel("Phase (deg)");xlabel("Pulse number");
grid;

figure(4);
plot(20*log10(abs(fd_pad(targetBin,1,1,:))));
title("Power variation over slow time"); ylabel("Power (dB)");xlabel("Pulse number");
grid;





