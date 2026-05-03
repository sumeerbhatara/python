# -*- coding: utf-8 -*-
"""
Created on Wed May 18 13:56:08 2022

@author: sumeerb
"""

import numpy as np
import matplotlib.pyplot as plt

plt.rcParams.update({
    "text.usetex": False,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "mathtext.fontset": 'cm'})

plt.style.use('ggplot')

x = np.load('Radar_Data_TD_8_Tx3_PhaseCode_60.npy')
nsamples = x.shape[0]

win = np.blackman(nsamples)

x_win = x * win[:,None,None]
x_fft = np.fft.fft(x_win, axis=0)/(32768 * nsamples)

sigbin = 41

plt.close('all')

fig, axs = plt.subplots(2, 2, num=1)

scale = 10 + 20*np.log10(np.sum(win)/nsamples)

for k in np.arange(4):
    axs[k//2, k % 2].clear()
    #axs[k//2, k % 2].axis("off")
    #axs[k//2, k % 2].set_visible(False)
    #axs[k//2, k % 2].remove()
    axs[k//2, k % 2].plot(20*np.log10(np.abs(x_fft[0:nsamples//2,k,:])) + scale)
    axs[k//2, k % 2].legend(['TX3', 'TX2', 'TX1', 'TX0'])
    axs[k//2, k % 2].set_ylabel('Magnitude in dBm')
    axs[k//2, k % 2].set_xlabel('Range bin')
    axs[k//2, k % 2].set_title('RX{}'.format(k), fontsize=12)


fig, axs = plt.subplots(2, 2, num=2)

for k in np.arange(4):
    axs[k//2, k % 2].clear()
    axs[k//2, k % 2].plot(np.unwrap(np.angle(x_fft[sigbin, k, :])) * 180/np.pi, 'o-')

    # axs[k//2, k % 2].plot(20*np.log10(np.abs(x_fft[sigbin, k, :])) + scale, 'o-')
    axs[k//2, k % 2].set_ylabel('Phase in degrees')
    axs[k//2, k % 2].set_xlabel('Ramp number')
    axs[k//2, k % 2].set_title('RX{}'.format(k), fontsize=12)

fig.suptitle('Phase of the signal bin {} across ramps and across receivers'.format(sigbin), fontsize=14)