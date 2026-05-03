# -*- coding: utf-8 -*-
"""
Created on Fri Jan  3 15:26:26 2020

@author: gireeshr
"""

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from cycler import cycler

import numpy as np
import os
from scipy.signal import decimate


plt.close('all')

BW = 4
data_root = "C:\\Users\\gireeshr\\Documents\\work\\RFQ\\Bosch\\NiteshWindow"
#data_root = "C:\\Users\\gireeshr\\Documents\\work\\RFQ\\Bosch\\\
#data_jan21_noCamera_ADC16dB_TX3_onlytd"
data_files = [os.path.join(data_root, f) for f in sorted(
                                       os.listdir(data_root)) if (str(BW)) in f]

# Select rx channel ( 0 to 3)
rxChannel = 0

numCases = len(data_files)
numFrames = 20
numChirps = 32
numSamples = 512
sigbin =  167

# Declare IC parameters to be used
adcmaxcode = 2048
adcmaxvin = 1
channelgaindB = 40
fullscaledBm = -61
fullscaleoffsetdB = 10*np.log10(adcmaxvin**2/(2*50) * 1000)-channelgaindB-fullscaledBm


data = np.zeros((numCases, numFrames, numChirps, numSamples)).astype(np.complex64)
datafftr = np.zeros((numCases, numFrames, numChirps, numSamples)).astype(np.complex64)
datafftd = np.zeros((numCases, numFrames, numSamples, numChirps)).astype(np.complex64)
datafftd_avg = np.zeros((numCases, numSamples, numChirps)).astype(np.complex64)
result = np.zeros((numSamples, numCases)).astype(np.complex64)

numzeros = 60
rfftwindow = np.kaiser(numSamples-numzeros, 8)
dfftwindow = np.kaiser(numChirps, 8)

rangenulls = np.hstack((np.zeros(numzeros), np.ones(numSamples-numzeros)))
rfftwindow = np.hstack((np.zeros(numzeros), rfftwindow))

for ii, path in enumerate(data_files):
    for jj in range(numFrames):
        filename = path + "\\raw_data\\Radar_Data_Sel_td_" + str(jj) +".npy"

        x = np.load(filename) / adcmaxcode  # 1024 samples at 40MSPS
        data_input = (x[:,rxChannel,0,:].T).imag + 1j * (x[:,rxChannel,0,:].T).real

        # Decimate by 2 to align with Bosch requirement of 512 samples
        data_output = decimate(data_input, 2, ftype='fir')
                   
        data[ii,jj] = data_output
        data[ii,jj] = data[ii,jj] * rangenulls
        z = data[ii,jj].T - np.average(data[ii,jj].T, axis=0)
        data[ii,jj] = z.T
        datafftr[ii,jj] = np.fft.fft(data[ii,jj] * rfftwindow) / np.sum(rfftwindow)
        datafftd[ii,jj] = np.fft.fft(datafftr[ii,jj].T * dfftwindow) / np.sum(numChirps)
        datafftd_avg[ii] =  datafftd_avg[ii] + datafftd[ii,jj]
    datafftd_avg[ii] = datafftd_avg[ii] / (numFrames-1)
    result[:,ii] = (datafftd_avg[ii][:,0].T) * 10**(fullscaleoffsetdB/20)

dnr = np.zeros(numCases)

for ii in range(numCases):
    sig = np.sum(np.abs(result[sigbin-2:sigbin+2,ii])**2)
    noise = np.average(np.abs(result[180:220,ii])**2)
    dnr[ii] = sig / noise
    print("sig = ", np.round(10*np.log10(sig),1),
          ": noise = ", np.round(10*np.log10(noise),1),
          ": snr/bin = ", np.round(10*np.log10(dnr[ii]),1))

# =============================================================================
# Plot section
# =============================================================================
fontP = FontProperties()
fontP.set_size('small')
colors=plt.cm.gist_rainbow(np.linspace(0,1,len(data_files)))
mpl.rcParams['axes.prop_cycle'] = mpl.cycler(color=colors)

plt.close('all')
plt.figure(1)
chirpsel = 1
framesel = 0
legendlist = list()
for ii, file in enumerate(data_files):
    plt.plot((data[ii, framesel, chirpsel, :]).real)
    legendlist.append(file.split("\\")[-1])
plt.legend(legendlist)    
plt.grid()   

plt.figure(2)
legendlist = list()
for file in data_files:
    legendlist.append(file.split("\\")[-1])
plt.title("Bandwidth mode = " + str(BW)+"GHz")
plt.plot(20*np.log10(np.abs(result)))
plt.legend(legendlist, loc='best')
plt.grid()
plt.axis([1, int(numSamples/2)-1, -100 , 0])

plt.figure(3)
legendlist = list()
for file in data_files:
    legendlist.append(file.split("\\")[-1])
plt.title("Bandwidth mode = " + str(BW)+"GHz")
plt.plot(20*np.log10(np.abs(result)))
plt.legend(legendlist, loc='best')
plt.grid()
plt.axis([162, 172, -55 , -13])


plt.figure(4)
legendlist = list()
for ii, file in enumerate(data_files):
    legendlist.append(file.split("\\")[-1])
    plt.plot(ii+1, 20*np.log10(np.abs(result))[166,ii] - 20*np.log10(np.abs(result))[168,ii], 'o')
plt.title("Adjacent bin amplitude delta (dB)")
plt.legend(legendlist, loc='best')
plt.grid()
plt.axis([0, 13, -1.0 , 1.0])

# =============================================================================
# Bin accuracy vs adjacent bin amplitude mismatch
# =============================================================================

t = np.arange(numSamples * 2)
cases = 3
binerror = np.arange(0, 0.04, 0.04/cases)
vin_fft = np.zeros((cases, numSamples)).astype(np.complex64)
errordB = np.zeros(cases)
for ii, error in enumerate(binerror):
    freq = (167 + error)/(numSamples * 2)
    vin = np.sin(2*np.pi*freq*t) - 1j*np.cos(np.sin(2*np.pi*freq*t))
    vin_dec = decimate(vin, 2, ftype='fir')
    vin_fft[ii, :] = np.fft.fft(vin_dec * rfftwindow) / np.sum(rfftwindow)
    errordB[ii] = 20*np.log10(np.abs(vin_fft[ii]))[168] - 20*np.log10(np.abs(vin_fft[ii]))[166]

plt.figure(5)
plt.title("Ideal single tone - adjacent bin mismatch with Kaiser window vs bin shift")
legendlist = list()
plt.plot(binerror+167, errordB, 'o')
#plt.legend(legendlist, loc='best')
plt.grid()
plt.axis([167, np.max(binerror)+167, 0 , 0.5])


plt.figure(6)
plt.title("Single tone spectrum with Kaiser window")
legendlist = list()
for ii, error in enumerate(binerror):
    legendlist.append("Bin error = " + str(error))
    plt.plot(20*np.log10(np.abs(vin_fft[ii])))
plt.legend(legendlist, loc='best')
plt.grid()
plt.axis([164, 170, -35 , -5])