# -*- coding: utf-8 -*-
"""
Created on Mon Sep  6 01:06:32 2021

@author: METAS
"""


import matplotlib.pyplot as plt
import numpy as np

n = 4096  # Number of samples
t = np.arange(n)  # Generate samples from 0 to n-1
signal_bin = 8
fm = signal_bin / n  # Signal frequency
imag_offset = int((n/signal_bin)/4)
vm = 0.5  # Signal amplitude
vdc = 0.0
v = vdc + vm*np.cos(2*np.pi*fm*t)    # Signal time samples
inbits = 14  # input bit width
osr = 132  # 10MHz BW at 450MHz input
bin_spread = 4
signal_bin_start = signal_bin - int(bin_spread/2)
signal_bin_end   = signal_bin + int(bin_spread/2)

plt.plot(10*np.log10(np.abs(np.fft.fft(v))**2))