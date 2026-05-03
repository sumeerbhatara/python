# -*- coding: utf-8 -*-
"""
Created on Sun Sep  5 16:14:16 2021

@author: ashish
"""

import numpy as np
import scipy
from scipy import signal
#import steradian as st
import math
import matplotlib.pyplot as plt
#from scipy.interpolate import interp1d
import control
from control.matlab import *

plt.close("all")

print("\n*******************************************")
print("BBF Analysis Begin")
print("*******************************************")


pA = 1e-12;
nA = 1e-9;
uA = 1e-6;
mA = 1e-3;
mS = 1e-3;
nF = 1e-9;
uF = 1e-6;
pF = 1e-12;
fF = 1e-15;
ps = 1e-12;
GHz = 1e9;
MHz = 1e6;
kHz = 1e3;
KOhm = 1e3;
ms = 1e-3;
us = 1e-6;
k = 1.38e-23;
T = 273.15 + 27;
NoiseCase = 'worst';

n_10M = 4000 #10M freq spot
R_fact = 1 #R-corner
C_fact = 1 #C-corner

fstart=1000;
fstop = 10e9;
gm_fe = 20*mS; #LNA and Mixer Gm - Front End

reg74 = '8807'; #<15:8> has relevant RCs for IFA1
                #Parallel R-trim for Rfb. <7:4>
                #<7>: 0.511K, <6>: 1.02K, <5>: 2.04K, <4>: 4.09K
                #Parallel C-trim for Cfb. <3:0> (288f is constant cap)
                #<3>: 1.128p, <2>: 564f, <1>: 288f, <0>:141f

reg77 = '34F1'; #<3:0> has relevant input RCs for IFA2 input
                #Input C from Amp1 out to Amp2 In with 155Ohm in series with constant 5.72pF and trimmable C
                #<3:2>: NU, <1>: 1.5pF and <0>: 0.75pF
                #<15:8> has relevant feedback RCs for IFA1
                #<15> : NU
                #<14>: 400K , <13>: 200K , <12>: 100K
                #Constant 2.8pF and trimmable C
                #<11:10>: NU
                #<9>: 1pF and <8>: 0.25pF
                #

reg79 = '7113'; #<15:8> has relevant input RCs for IFA3 input
                #Input C from Amp1 out to Amp2 In with 1pF in series with trimmable R
                #<11>: NU, <10>: 380Ohms, <9>:190Ohms and <8>: 118Ohm

reg7A = '1BFB'; #<7:0> has relevant feedack RCs for IFA3
                #<7> : NU
                #<6>: 400K , <5>: 200K , <4>: 100K
                #Constant 2.8pF and trimmable C
                #<3:2>: NU
                #<1>: 1pF and <0>: 0.25pF

def reverse(string):
    string = string[::-1]
    return string


reg74b = reverse(str(bin(int(reg74, 16)))[2:].zfill(16))
reg77b = reverse(str(bin(int(reg77, 16)))[2:].zfill(16))
reg79b = reverse(str(bin(int(reg79, 16)))[2:].zfill(16))
reg7Ab = reverse(str(bin(int(reg7A, 16)))[2:].zfill(16))


R1 = R_fact*(1/(int(reg74b[15])/(0.51*KOhm)+int(reg74b[14])/(1.02*KOhm)+int(reg74b[13])/(2.04*KOhm)+int(reg74b[12])/(4.09*KOhm)))
C1 = C_fact*(141.76*fF+(int(reg74b[8])*1.13*pF+int(reg74b[9])*567.04*fF+int(reg74b[10])*283.52*fF+int(reg74b[11])*283.52*fF))

#Gain IFA1 : gm*R1
#Pole : 1/(2*pi*R1*C1)

#R2 = R_fact*160
#C2 = C_fact*4*1.44*pF+(int(reg77b[0])*0.75*pF+int(reg77b[1])*1.5*pF)
#R3 = R_fact*(1/(int(reg77b[12])/(100*KOhm)+int(reg77b[13])/(200*KOhm)+int(reg77b[14])/(400*KOhm)))
#C3 = C_fact*3*0.94*pF+(int(reg77b[8])*250*fF+int(reg77b[9])*1*pF)

R2 = R_fact*120
C2 = C_fact*3*1.34392*pF+(int(reg77b[1])*2.25913*pF+int(reg77b[0])*1.75415*pF)
R3 = R_fact*(1/(int(reg77b[15])/(817.9*KOhm)+int(reg77b[14])/(666*KOhm)+int(reg77b[13])/(565*KOhm)+int(reg77b[12])/(458*KOhm)+int(reg77b[11])/(405*KOhm)+int(reg77b[10])/(100*KOhm)))
C3 = C_fact*2.8155*pF+(int(reg77b[11])*1*pF+int(reg77b[10])*250*fF)
#Gain IFA2 : C2/C3
#Zero :1/(2*pi*R3*C3)
#Pole : 1/(2*pi*R2*C2)


C4 = C_fact*4*1.04*pF
#R4 = R_fact*(1/(int(reg79b[8])/(118)+int(reg79b[9])/(190)+int(reg79b[10])/(380)))
#R5 = R_fact*(1/(int(reg7Ab[4])/(100*KOhm)+int(reg7Ab[5])/(200*KOhm)+int(reg7Ab[6])/(400*KOhm)))
#C5 = C_fact*3*0.94*pF+(int(reg7Ab[0])*250*fF+int(reg7Ab[1])*1*pF)

R4 = R_fact*(1/(int(reg79b[0])/(92)+int(reg79b[1])/(148)+int(reg79b[2])/(296)))
R5 = R_fact*(1/(int(reg7Ab[7])/(817.9*KOhm)+int(reg7Ab[6])/(666*KOhm)+int(reg7Ab[5])/(565*KOhm)+int(reg7Ab[4])/(458*KOhm)+int(reg7Ab[3])/(405*KOhm)+int(reg7Ab[2])/(100*KOhm)))
C5 = C_fact*3*0.94*pF+(int(reg7Ab[1])*1*pF+int(reg7Ab[0])*250*fF)
#Gain IFA2 : C4/C5
#Zero :1/(2*pi*R5*C5)
#Pole : 1/(2*pi*R4*C4)

num_pt_per_dec = int(100*10*np.log10(fstop/fstart))
f = np.logspace(math.log10(fstart), math.log10(fstop), num=num_pt_per_dec)


s = control.tf([1,0],1);

#IFA1
H1 = 1/(s*R1*C1+1)
H1_mag,H1_phase,h1_omega=control.freqresp(H1,2*np.pi*f)
H1 = np.squeeze(H1_mag)*np.exp(1j*np.squeeze(H1_phase))
H1_magn = np.abs(H1)
H1_dB = 20*np.log10(H1_magn)
plt.semilogx(f,H1_dB,'r')
plt.grid(True)

for i in range(0,H1_magn.size):
    if(H1_magn[i] < (10**(-3/20))*H1_magn[0]):
        f1_3db = i;
        break;

Gain_IFA1 =  20*np.log10(gm_fe*R1)
print("Gain of IFA1 and 3dB BW = %d dB and %d MHz" % (Gain_IFA1, f[f1_3db]/MHz))

#IFA2
H2 = s*C2*R3/((1+s*R3*C3)*(1+s*R2*C2))
H2_mag,H2_phase,H2_omega=control.freqresp(H2,2*np.pi*f)
H2 = np.squeeze(H2_mag)*np.exp(1j*np.squeeze(H2_phase))
H2_magn = np.abs(H2)
H2_dB = 20*np.log10(H2_magn)
plt.semilogx(f,H2_dB,'b')
plt.grid(True)

for i in range(0,H2_magn.size):
    if(H2_magn[i] > (10**(-3/20))*H2_magn[n_10M]) :
        f2h_3db = i;
        break;

for i in range(n_10M,H2_magn.size):
    if(H2_magn[i] < (10**(-3/20))*H2_magn[n_10M]) :
        f2l_3db = i;
        break;

Gain_IFA2 = H2_dB[n_10M]
freq_hpf1 = f[f2h_3db]
freq_lpf2 = f[f2l_3db]
print("Gain of IFA2 and 3dB BW HPF and LPF = %2.2f dB and  %d KHz, %d MHz" % (Gain_IFA2, freq_hpf1/kHz, freq_lpf2/MHz))


#IFA3
H3 = s*C4*R5/((1+s*R5*C5)*(1+s*R4*C4))
H3_mag,H3_phase,H3_omega=control.freqresp(H3,2*np.pi*f)
H3 = np.squeeze(H3_mag)*np.exp(1j*np.squeeze(H3_phase))
H3_magn = np.abs(H3)
H3_dB = 20*np.log10(H3_magn)
plt.semilogx(f,H3_dB,'k')
plt.grid(True)

for i in range(0,H3_magn.size):
    if(H3_magn[i] > (10**(-3/20))*H3_magn[n_10M]):
        f3h_3db = i;
        break;

for i in range(n_10M,H3_magn.size):
    if(H3_magn[i] < (10**(-3/20))*H3_magn[n_10M]):
        f3l_3db = i;
        break;

Gain_IFA3 = H3_dB[n_10M]
freq_hpf2 = f[f3h_3db]
freq_lpf3 = f[f3l_3db]
print("Gain of IFA3 and 3dB BW HPF and LPF = %2.2f dB and  %d KHz, %d MHz" % (Gain_IFA3, freq_hpf2/kHz, freq_lpf3/MHz))

#Overall response
H_total_dB = H1_dB + H2_dB + H3_dB

print("Droop at 50MHz = %2.2f dB" % (H_total_dB[n_10M]-H_total_dB[4700]))

plt.semilogx(f,H_total_dB,'g')
plt.grid(True)
plt.legend(['IFA1/LPF1', 'IFA2', 'IFA3', 'Overall response'])
