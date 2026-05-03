# -*- coding: utf-8 -*-
"""
Created on Fri Nov  8 17:05:00 2019

@author: Steradian
"""
import numpy as np
x = np.load('Radar_Data_Sel_fd_0.npy')
y = 10*np.log10(np.mean(np.abs(x[:, 0, 0, 0:512])**2, axis=1))
