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

x = np.load('Radar_Data_FD_8_90degC.npy')

fig, axs = plt.subplots(2, 2, num=1)

axs[0,0].clear()
axs[0,1].clear()
axs[1,0].clear()
axs[1,1].clear()

axs[0,0].plot(20*np.log10(np.abs(x[:,0,0])))
axs[0,1].plot(20*np.log10(np.abs(x[:,1,0])))
axs[1,0].plot(20*np.log10(np.abs(x[:,2,0])))
axs[1,1].plot(20*np.log10(np.abs(x[:,3,0])))