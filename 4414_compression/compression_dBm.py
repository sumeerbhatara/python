# -*- coding: utf-8 -*-
"""
Created on Sun May  8 15:14:00 2022

@author: sumeerb
"""

import numpy as np
import matplotlib.pyplot as plt
import compress_8bit

plt.style.use('ggplot')

nsamples = 1024

x_re = np.round(32113 * np.cos(2*np.pi*np.arange(nsamples)/8))
x_im = np.round(32113 * np.sin(2*np.pi*np.arange(nsamples)/8))
plt.plot(np.real(x_re))
x_dat = x_re + 1j*x_im

plt.figure(1)
plt.plot(np.real(x_dat))

win = 65536*(0.42 - 0.5 * np.cos(2*np.pi*np.arange(nsamples)/nsamples) + 0.08*np.cos(4*np.pi*np.arange(nsamples)/nsamples))
#plt.plot(win)
x_win = x_dat * win
x_fft_py = np.fft.fft(x_win)/nsamples

eps=1e-20

plt.figure(2)
plt.plot(20*np.log10(np.abs(x_fft_py+eps)))

x_fft_scaled = x_fft_py

x_fft_scaled_8bit = np.zeros(nsamples) + 1j*np.zeros(nsamples)
x_fft_mode1 = np.zeros(nsamples) + 1j*np.zeros(nsamples)

for i in np.arange(nsamples):
    x_fft_scaled_re_int = int(np.real(x_fft_scaled[i]))
    x_fft_scaled_im_int = int(np.imag(x_fft_scaled[i]))
    x_fft_scaled_8bit[i] = x_fft_scaled_re_int + 1j * x_fft_scaled_im_int
    re_val1, im_val1  = compress_8bit.compress_8bit_fn(x_fft_scaled_re_int, x_fft_scaled_im_int)
    x_fft_mode1[i] = re_val1 +1j*im_val1