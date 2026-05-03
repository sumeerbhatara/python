# -*- coding: utf-8 -*-
"""
Created on Mon Aug  1 16:00:28 2022

@author: sumeerb
"""

import numpy as np
import matplotlib.pyplot as plt

plt.rcParams.update({'font.size': 14})
plt.rcParams.update({
    "text.usetex": False,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "mathtext.fontset": 'cm'})

plt.style.use('ggplot')

x = np.load('C:/Users/sumeerb/Downloads/Radar_Data_Sel_td_4.npy')

x_sep = np.zeros((x.shape[0], 8, 1, x.shape[3]))


x_sep[:,0,0,:] = np.real(x[:,0,0,:])
x_sep[:,1,0,:] = np.imag(x[:,0,0,:])
x_sep[:,2,0,:] = np.real(x[:,1,0,:])
x_sep[:,3,0,:] = np.imag(x[:,1,0,:])
x_sep[:,4,0,:] = np.real(x[:,2,0,:])
x_sep[:,5,0,:] = np.imag(x[:,2,0,:])
x_sep[:,6,0,:] = np.real(x[:,3,0,:])
x_sep[:,7,0,:] = np.imag(x[:,3,0,:])

win = np.hanning(2048)

x_win = x_sep * win[:, None, None, None]

X = np.fft.fft(x_win, axis=0)

N = X.shape[0]

fig, axs = plt.subplots(4, 2, num=1)

for k in np.arange(4):
    axs[k,0].plot(20*np.log10(np.abs(X[0:N//2,k,0,0])))
    axs[k,1].plot(20*np.log10(np.abs(X[0:N//2,k,0,0])))