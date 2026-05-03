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

fdir = r"C:/sts/Radar_RAA270205/0.8.0/visualizer/RAA270205_logs/fmcw/"

sigbin = 27
rx = 2

win = np.hanning(2048)
k = 0

phase_var = np.zeros((4, 40, 40))

for f in os.listdir(fdir):
    x = np.load(fdir + f)
    x_win = x * win[:,None,None]
    
    X = np.fft.fft(x_win, axis=0)
    
    phase = np.unwrap(np.angle(X[sigbin, :, :]))
    
    phase = phase - phase[:,0][:,None]
    
    phase_var[:,:,k] = phase
    
    k = k + 1

fig, axs = plt.subplots(2, 2, num=100)

for frame in np.arange(40):
    for m in np.arange(2):
        for k in np.arange(2):
            axs[m,k].plot(phase_var[m*2 + k,:,frame]*180/np.pi, 'go-')

axs[0,0].set_title('RX0')
axs[0,1].set_title('RX1')
axs[1,0].set_title('RX2')
axs[1,1].set_title('RX3')
            
            
            
    
    
    
    
    
    
    
    
    
    
    
