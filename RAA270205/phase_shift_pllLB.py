# -*- coding: utf-8 -*-
"""
Created on Thu Sep 29 12:47:30 2022

@author: Admin
"""

import numpy as np
import matplotlib.pyplot as plt

plt.style.use('ggplot')

plt.rcParams.update({
    "text.usetex": False,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "mathtext.fontset":'cm'})


x = np.load('D:/Users/Sumeer/python/RAA270205/pll_loop_back/Radar_Data_TD_ph_shift_40_ramps_22_5MHz_offset.npy')
X = np.fft.fft(x, axis=0)
plt.figure(1)
plt.plot(20*np.log10(np.abs(X[:,:,0])))

ang = np.unwrap(np.angle(X[409, :, :]))

plt.figure(2)
plt.plot(ang.T*180/np.pi, '-o')
plt.legend(['RX0', 'RX1', 'RX2', 'RX3'])
