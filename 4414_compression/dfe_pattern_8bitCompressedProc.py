# -*- coding: utf-8 -*-
"""
Created on Thu Jul 29 23:31:07 2021

@author: sumeerb
"""
import numpy as np
import matplotlib.pyplot as plt
import antilog_decompress
import inverse_cordic

plt.style.use('seaborn')

magMantissaLut = np.array([0.        , 0.09050773, 0.18920712, 0.29683955, 0.41421356,
                           0.54221083, 0.68179283, 0.83400809])

#magMantissaLut2 = np.array([1.        , 1.09050773, 1.18920712, 1.29683955, 1.41421356,
#                           1.54221083, 1.68179283, 1.83400809])

magMantissaLut2 = 2**(np.arange(8)/8 - 1)

def decompress_8bit_fn(decompress_in_mag, decompress_in_phase):

    decompress_in_mag29 = antilog_decompress.antilog_fn(decompress_in_mag)
    Real_out, Img_out = inverse_cordic.inv_cordic_fn(decompress_in_mag29, decompress_in_phase)

    return Real_out, Img_out

def decompress_8bit_fn_C(decompress_in_mag, decompress_in_phase):

    shift = decompress_in_mag >> 3
    mantissa = decompress_in_mag & 7

    sfactinit = 1/(2**31-1)

    decompress_in_mag29 = (((1 + magMantissaLut[mantissa]) * (2**shift)) + 14)*sfactinit

    Real_out = np.real(decompress_in_mag29*np.exp(1j*2*decompress_in_phase*np.pi/255 - 1j*np.pi))
    Img_out = np.imag(decompress_in_mag29*np.exp(1j*2*decompress_in_phase*np.pi/255 - 1j*np.pi))

    return Real_out, Img_out

def decompress_8bit_fn_C2(decompress_in_mag, decompress_in_phase):

    shift = decompress_in_mag >> 3
    mantissa = decompress_in_mag & 7

    sfactinit = 1/(2**31-1)

    decompress_in_mag29 = (2**((mantissa/8) + shift) + 14)*sfactinit

    Real_out = np.real(decompress_in_mag29*np.exp(1j*2*decompress_in_phase*np.pi/255 - 1j*np.pi))
    Img_out = np.imag(decompress_in_mag29*np.exp(1j*2*decompress_in_phase*np.pi/255 - 1j*np.pi))

    return Real_out, Img_out

data = np.loadtxt('samples_512_dfepatternmode_compression4.txt', dtype='int')

pha = (data >> 8) & 0xFF
mag = data & 0xFF

nsamples = data.shape[0]

cmplxData = np.zeros(nsamples) + 1j*np.zeros(nsamples)
cmplxData_C = np.zeros(nsamples) + 1j*np.zeros(nsamples)
cmplxData_C2 = np.zeros(nsamples) + 1j*np.zeros(nsamples)

for k in np.arange(nsamples):
    re_data, im_data = decompress_8bit_fn(mag[k], pha[k])
    cmplxData[k] = re_data + 1j*im_data

    re_data, im_data = decompress_8bit_fn_C(mag[k], pha[k])
    cmplxData_C[k] = re_data + 1j*im_data

    re_data, im_data = decompress_8bit_fn_C2(mag[k], pha[k])
    cmplxData_C2[k] = re_data + 1j*im_data

plt.figure(1)
plt.clf()
plt.plot(20*np.log10(np.abs(cmplxData)) - 20*np.log10(32768) - 20*np.log10(65536) + 10 + 7.55)
#plt.plot(20*np.log10(np.abs(cmplxData_C)))
plt.grid(True)

plt.figure(2)
plt.clf()
plt.plot(np.angle(cmplxData))
plt.plot(np.angle(cmplxData_C))
plt.grid(True)

plt.figure(3)
plt.clf()
plt.title('Error magnitude (dB)')
plt.plot(20*np.log10(np.abs(cmplxData)) - 20*np.log10(np.abs(cmplxData_C)))
plt.grid(True)

plt.figure(4)
plt.clf()
plt.title('Error angle (degree)')
plt.plot(180*(np.angle(cmplxData) - np.angle(cmplxData_C))/np.pi)
plt.grid(True)
