# -*- coding: utf-8 -*-
"""
Created on Thu Apr 30 13:53:59 2020

@author: Steradian
"""
import numpy as np
from matplotlib import rcParams
rcParams['font.family'] = 'sans-serif'
rcParams['font.sans-serif'] = 'Arial'
import matplotlib.pyplot as plt

plt.style.use('ggplot')

Nsamp = 1024
Nchirps = 256
Nrx = 4
Ntx = 4

Nrangebins = int(Nsamp/2)
NchirpsPerTx = int(Nchirps/Ntx)
Ndopplerbins = NchirpsPerTx

lamo = 3e8/79e9
bw   = 1800e6
range_resolution    = 3e8/(2*bw)
chirp_period        = 31.6e-6
doppler_resolution  = (lamo/2)*1/(Ntx*chirp_period*Ndopplerbins)   #For interleaved case

#Read samples [Chirps][RX][Samples]
# x = np.load('D:/Users/Sumeer/raw_data/Radar_Data_0.npy')
x = np.load('D:/Users/Sumeer/python/4410_singleChip/Radar_Data_20.npy')
x = np.transpose(x.reshape(Nsamp,Nchirps,Nrx),(1,2,0))#[:,4:8,:]
x = np.conj(x)

rangewin = np.hamming(Nsamp)
doppwin  = np.hamming(NchirpsPerTx)

#Range window
x_win = x*rangewin[None,None,:]

# Range FFT
X = np.fft.fft(x_win, axis=2)[:,:,0:Nrangebins]

X[0,:,12]
X.shape

X_1 = X[0::4,:,:]
X_2 = X[1::4,:,:]
X_3 = X[2::4,:,:]
X_4 = X[3::4,:,:]

X_1.shape


X_ = np.vstack((X_1,X_2,X_3,X_4))
X_.shape

# MIMO demod for interleaved chirps
# Rearrange samples so that chirp axis is innermost. Now shape is [RX][Rangebins][TX][Chirps]
Y = np.transpose(X_,(1,2,0)).reshape(Nrx,Nrangebins,Ntx,NchirpsPerTx)

# Reshape to arrange as [RX][Samples][TX][Chirps]
Y.shape

plt.figure(1)
plt.clf()
plt.plot(np.unwrap(np.angle(Y[0,12,0,:])))
plt.plot(np.unwrap(np.angle(Y[0,24,0,:])))
plt.plot(np.unwrap(np.angle(Y[0,36,0,:])))
plt.plot(np.unwrap(np.angle(Y[0,48,0,:])))

Y[0,12,0,:]

# Doppler window
Y_win = Y*doppwin[None,None,None,:]

# Doppler FFT
Y_win_dfft = np.fft.fft(Y_win, NchirpsPerTx, axis=3)

Y_win_dfft[0,12,0,:]
Y_win_dfft.shape

# Angle FFT across RXs
Z = np.fft.fft(Y_win_dfft,axis=0)
Z[:,12,0,0]

# Angle FFT across TXs
P = np.fft.fft(Z,axis=2)
P[0,12,:,0]

# RD map by taing max across RX angle FFT and TX angle FFT
RDmat = np.amax(np.abs(P)**2,axis=(0,2))
RDmat.shape
RDmat[12,:]

plt.figure(2)
plt.clf()
plt.imshow(10*np.log10(RDmat),aspect='auto')
#plt.close('all')
#plt.imshow(10*np.log10(RDmat[0:64,:]))

