# -*- coding: utf-8 -*-
"""
Created on Wed Dec 11 14:30:05 2019

@author: Ranjithkumar
"""
import numpy as np
from matplotlib import pyplot as plt

def capture_reim_testcase(IN_REIM,ip,bit_Size):
  for i in range(len(ip)):
    IN_REIM.write("%s%s\n"%(np.binary_repr(int(np.imag(ip[i])),bit_Size),np.binary_repr(int(np.real(ip[i])),bit_Size)))

def quantize_int(x,I,F,S):
    '''
    Wrapper to quantize a real world value x to an integer representation
    of <I.F,S>
    '''



    # number of bits and clip values for asymetric quantizer
    bits = I+F-S
    peak = 2**(I-S)

    q = 2**bits

    #round off to nearest integer
    xreal = my_round(q*np.real(x)/peak)
    ximag = my_round(q*np.imag(x)/peak)

    #clip real part
    xreal[xreal > (q-1)] = q-1
    if S:
        xreal[xreal < -q] = -q
    else:
        xreal[xreal < -q] = 0

    # clip imag part
    ximag[ximag > (q-1)] = q-1
    if S:
        ximag[ximag < -q] = -q
    else:
        ximag[ximag < -q] = 0

    return xreal+1j*ximag

def my_round(x):
    y = np.floor(x+0.5)
    return y

FFT_SIZE = 4096
window_resolution = 17
twiddle_resolution = 32
coeff_scale = 0.9999999995343387 #int((0xFFFFFFFF*1.0/0x100000000)**0xFFFFFFFF)/(0xFFFFFFFF)

FOLDER_COMMON  = ("fft_top")
FD_FFT_COREIM1 = open(("./test_cases/%s/golden_coeff_reim_firstquarter_bin.txt"%(FOLDER_COMMON)), "w")
FD_FFT_COREIM2 = open(("./test_cases/%s/golden_coeff_reim_firstquarter_even_bin.txt"%(FOLDER_COMMON)), "w")
FILE_WINDOW_R  = open(("./test_cases/%s/golden_fft_window.txt"%(FOLDER_COMMON)), "w")


#Window Quantize
blackman_w = np.blackman(FFT_SIZE)
I = 1
F = window_resolution-1
S = 1
blackman_w_qt = quantize_int(blackman_w,I,F,S)/(2**F)
blackman_w_qt_int = quantize_int(blackman_w,I,F,S)

for j in range(len(blackman_w_qt_int[0:2048])):
    FILE_WINDOW_R.write("%s\n"%(np.binary_repr(int(np.real(blackman_w_qt_int[j])),window_resolution)[1:]))

#COEFF for FFT
coeff = [0 for i in range(4096)]
i = np.arange(0,4096,1)
tmp_coeff = coeff_scale*(np.cos(2*np.pi*i/4096) - 1j*np.sin(2*np.pi*i/4096))
I=1
F = twiddle_resolution-I
S=1
coeff1 = quantize_int(tmp_coeff,I,F,S)
coeff = coeff1

capture_reim_testcase(FD_FFT_COREIM1, coeff[0:528],twiddle_resolution)
capture_reim_testcase(FD_FFT_COREIM2, coeff[0:544:2],twiddle_resolution)

FD_FFT_COREIM1.close()
FD_FFT_COREIM2.close()
FILE_WINDOW_R.close()

window = np.loadtxt('.\\test_cases\\fft_top\\golden_fft_window.txt', delimiter=',', skiprows=0, dtype=str)
twiddle0 = np.loadtxt('.\\test_cases\\fft_top\\golden_coeff_reim_firstquarter_bin.txt', delimiter=',', skiprows=0, dtype=str)
twiddle1 = np.loadtxt('.\\test_cases\\fft_top\\golden_coeff_reim_firstquarter_even_bin.txt', delimiter=',', skiprows=0, dtype=str)

if(FFT_SIZE==4096):
    FFT_SIZE = 2048
win_dec = np.zeros(FFT_SIZE)
twi0_dec = np.zeros(528*4)
twi1_dec = np.zeros(272*4)

FILE = open("window_ram_coeff.txt","w")

for i in range(len(win_dec)):
    win_dec[i] = FILE.write("0x%04x\n"%(int(window[i],2)))

FILE.close()

FILE = open("twiddle_ram0_coeff.txt","w")
idx = 0;
for i in range(0, len(twi0_dec), 4):
    twi0_dec[i]   =  FILE.write("0x%04x\n"%(int(twiddle0[idx][48:64],2)))
    twi0_dec[i+1] =  FILE.write("0x%04x\n"%(int(twiddle0[idx][32:48],2)))
    twi0_dec[i+2] =  FILE.write("0x%04x\n"%(int(twiddle0[idx][16:32],2)))
    twi0_dec[i+3] =  FILE.write("0x%04x\n"%(int(twiddle0[idx][0 :16],2)))
    idx=idx+1
FILE.close()

FILE = open("twiddle_ram1_coeff.txt","w")
idx = 0;
for i in range(0,len(twi1_dec),4):
    twi1_dec[i]   =  FILE.write("0x%04x\n"%(int(twiddle1[idx][48:64],2)))
    twi1_dec[i+1] =  FILE.write("0x%04x\n"%(int(twiddle1[idx][32:48],2)))
    twi1_dec[i+2] =  FILE.write("0x%04x\n"%(int(twiddle1[idx][16:32],2)))
    twi1_dec[i+3] =  FILE.write("0x%04x\n"%(int(twiddle1[idx][0 :16],2)))
    idx=idx+1
FILE.close()
