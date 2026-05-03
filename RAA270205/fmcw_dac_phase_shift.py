# -*- coding: utf-8 -*-
"""
Created on Tue Oct 11 12:45:07 2022

@author: Steradian
"""

# -*- coding: utf-8 -*-
"""
Created on Tue Oct 11 11:38:02 2022

@author: Steradian
"""

import numpy as np
import matplotlib.pyplot as plt
import os
import os

plt.style.use('ggplot')

plt.rcParams.update({
    "text.usetex": False,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "mathtext.fontset":'cm'})

plt.clf()

fdir = r"C:/sts/Radar_RAA270205/0.8.0/visualizer/RAA270205_logs/fmcw_dac_ookdis/"

sigbin = 27
rx = 2

win = np.hanning(2048)
k = 0

phase_fmcw_var = np.zeros((4, 40))
phase_dac_var = np.zeros((4, 40))

for f in os.listdir(fdir):
    x = np.load(fdir + f)
    x_win = x * win[:,None,None]
    
    X = np.fft.fft(x_win, axis=0)
    
    X_dop = np.fft.fft(X, axis=2)
    
    phase = np.angle(X_dop[sigbin, :, 0])
    
    phase_fmcw_var[:,k] = phase
    
    phase = np.angle(X_dop[512, :, 0])
    
    phase_dac_var[:,k] = phase
    
    k = k + 1

phase_fmcw_var = phase_fmcw_var - phase_fmcw_var[:,0][:,None]
phase_dac_var = phase_dac_var - phase_dac_var[:,0][:,None]

fig, axs = plt.subplots(2, 2, num=100)

for m in np.arange(2):
    for k in np.arange(2):
        axs[m,k].plot(np.unwrap(phase_fmcw_var[m*2 + k,:])*180/np.pi, 'go-')
        axs[m,k].plot(np.unwrap(phase_dac_var[m*2 + k,:])*180/np.pi, 'ro-')

axs[0,0].set_title('RX0')
axs[0,1].set_title('RX1')
axs[1,0].set_title('RX2')
axs[1,1].set_title('RX3')
            
            
            
    
    
    
    
    
    
    
    
    
    
    
