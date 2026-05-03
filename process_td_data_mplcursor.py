# -*- coding: utf-8 -*-
"""
Created on Thu Aug 11 23:20:27 2022

@author: sumeerb
"""
import numpy as np
import matplotlib.pyplot as plt

import matplotlib as mpl
import mplcursors

mpl.rcParams['font.serif']=['cm']

plt.rc('text', usetex=True)

plt.style.use('seaborn')

x = np.load('C:/Users/sumeerb/Downloads/raw_data_1024_samples_448ramps/Radar_Data_5.npy')

plt.close('all')
fig, axs = plt.subplots(4, 2, num=1)

for k in np.arange(4):
    for m in np.arange(2):
        if (np.mod(m, 2) == 0):
            plt0 = axs[k,m].plot(np.real(x[:,k,0,:]))
            axs[k,m].set_title('RX{}_I'.format(k), fontfamily='Times New Roman')
        else:
            plt1 = axs[k,m].plot(np.imag(x[:,k,0,:]))
            axs[k,m].set_title('RX{}_Q'.format(k), fontfamily='Times New Roman')

def show_annotation1(sel):
    xi, yi = sel.target
    sel.annotation.set_text(f"x = {xi:.3f}\ny = {yi:.3f}\n")

c1 = mplcursors.cursor(plt0)
c1.connect('add', show_annotation1)

fig.tight_layout()

N = x.shape[0]

win = np.hanning(x.shape[0])

x_win = x * win[:, None, None, None]

X = np.fft.fft(x_win/32768, axis=0)/N

X0_mean = np.mean(np.abs(X[:,0,0,:])**2, axis=1)
X1_mean = np.mean(np.abs(X[:,1,0,:])**2, axis=1)
X2_mean = np.mean(np.abs(X[:,2,0,:])**2, axis=1)
X3_mean = np.mean(np.abs(X[:,3,0,:])**2, axis=1)
X4_mean = np.mean(np.abs(X[:,4,0,:])**2, axis=1)
X5_mean = np.mean(np.abs(X[:,5,0,:])**2, axis=1)
X6_mean = np.mean(np.abs(X[:,6,0,:])**2, axis=1)
X7_mean = np.mean(np.abs(X[:,7,0,:])**2, axis=1)

def show_annotation2(sel):
    xi, yi = sel.target
    xi = int(xi)
    freq = (xi * 56.25/2048)
    sel.annotation.set_text(f"bin = {xi:3d}, f = {freq:.1f} MHz\nPower = {yi:.1f} dBm\n")

fig, axs = plt.subplots(4, 2, num=2)
axs[0,0].plot(10*np.log10(np.abs(X0_mean[:N//2])) + 10)
axs[1,0].plot(10*np.log10(np.abs(X1_mean[:N//2])) + 10)
axs[2,0].plot(10*np.log10(np.abs(X2_mean[:N//2])) + 10)
axs[3,0].plot(10*np.log10(np.abs(X3_mean[:N//2])) + 10)

axs[0,1].plot(10*np.log10(np.abs(X4_mean[:N//2])) + 10)
axs[1,1].plot(10*np.log10(np.abs(X5_mean[:N//2])) + 10)
axs[2,1].plot(10*np.log10(np.abs(X6_mean[:N//2])) + 10)
axs[3,1].plot(10*np.log10(np.abs(X7_mean[:N//2])) + 10)

# c2 = mplcursors.cursor(plt0, hover=True)
# c2.connect('add', show_annotation2)
axs[0,0].set_title('Range FFT of TD data (averaged across 8 ramps)')