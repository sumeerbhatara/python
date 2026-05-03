# -*- coding: utf-8 -*-
"""
Created on Mon Nov 30 12:24:03 2020

@author: 91787
"""
import numpy as np
fnbin = "data\\Radar_data_5.bin"

with open(fnbin, "rb") as binaryfile:
    resR = bytearray(binaryfile.read())

a = np.frombuffer(resR, dtype=np.dtype(np.int16).newbyteorder('L'))
x2D_temp = a.reshape(512*4, -1, order='F')  # 2Xrange, NrxXNramp
x2D = (x2D_temp[0::2, :] + 1j*x2D_temp[1::2, :])  # 1024x3036

"""
Compute Range FFT
"""
Nskip = int(0)
ADCmax = 2**15
Npts = 2*512-Nskip  # Nsamps = 512

p2df = np.fft.fft(x2D[Nskip:, :]*np.hanning(Npts)
                  [:, None], 2*512, axis=0)/(ADCmax*Npts)
datrfft = p2df[0:512, :]  # shape(512,3036)

# for j in range(0, 10):
#    for i in range(0, 10):
#        print(i, j, x2D[i, j])


"""
Do binshift
"""
bin_shift_max = np.load('cal\\bin_shift_max.npy')[0]
##bin_shift_max = 0  //array([0,0])
Rmin = np.floor(40.0/0.075).astype('int')  # Rmin = 533
Nvalid = min(512-bin_shift_max, Rmin)  # Nvalid = 512
# shape of the datainp = (512,3036)
datainp = datrfft[0:Nvalid+bin_shift_max, :]
Nsamp = datainp.shape[0]
Nchan = datainp.shape[1]  # Ncahn = 3036
Nsamp = 512
Nsampa = Nsamp-bin_shift_max  # Nsampa = 512

# dataout shape(512,3036) all zeros
dataout = np.zeros_like(datainp)[0:Nsampa, :]
bin_shiftn = np.load('cal\\bin_shiftn.npy')
# np.load(cal_folder+'//cal//bin_shiftn.npy')
NrampperTX = 253//23  # 11

# bins = bin_shiftn.reshape(23, 12)  # sahpe(23,12) all zeros
# binsr = np.repeat(bins, NrampperTX, axis=0)
# bin_shiftne = binsr.flatten()
# for i in range(Nchan):
#     dataout[:, i] = datainp[bin_shiftne[i]:, i][0:Nsampa]


"""
Split Data in half
"""
p3d = p2df.reshape(-1, 253, 12)  # 2d --> 3d, range, rest, Nrx

ddophalf = p3d[0:512, 0:132, 0:8]

ddophalf = ddophalf*np.hamming(132)[None, :, None].astype('float32')

data3d_dfft = np.fft.fft(ddophalf, 132, axis=1)
data3d_dfft_afft = np.fft.fft(data3d_dfft[:, :, 0:8], 16, axis=2)
