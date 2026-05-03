# -*- coding: utf-8 -*-
"""
Created on Mon Mar  7 10:09:52 2022

@author: sumeerb
"""

import numpy as np
import matplotlib.pyplot as plt
from matplotlib import rcParams

plt.rcParams.update({
    "text.usetex": False,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"]})

plt.style.use('ggplot')

plt.close('all')

colx= ['r','b']

fpath2= r'' # 1ghz

#fpath2= r'E:\FT_test_data\FFT_data_448ramps_IP87_144V2_3p0_floordiff_spurs\raw_data'

#fpath2= r'E:\FT_test_data\FFT_448ramps_ip85_4GHz_BW\raw_data' # 4Gzhz

#fpath1= r'D:\sts\UI1p0RC5\datalog\SRIR144V2\Mon_Feb_14_14_41_02_2022_0x21_3_3_1\raw_data' # 1g, sheet
#fpath1 = r'D:\sts\UI1p0RC5\datalog\SRIR144V2\Mon_Feb_14_17_03_29_2022_RFOFF\raw_data'
#fpath1 = r'D:\sts\UI1p0RC5\datalog\SRIR144V2\Mon_Feb_14_17_32_17_2022_bw0\raw_data'
#fpath1 = r'D:\sts\UI1p0RC5\datalog\SRIR144V2\Mon_Feb_14_19_00_26_2022_slave2TxAbf\raw_data'
#fpath1 = r'D:\sts\UI1p0RC5\datalog\SRIR144V2\Mon_Feb_14_19_26_32_2022_TXOFF\raw_data'
#fpath1 = r'D:\sts\UI1p0RC5\datalog\SRIR144V2\Tue_Feb_15_13_16_27_2022_LOOUTDIS\raw_data'
#fpath1 = r'D:\sts\UI1p0RC5\datalog\SRIR144V2\Tue_Feb_15_13_38_43_2022_TXOFFLOOUTDIS\raw_data'
#fpath1 = r'D:\sts\UI1p0RC5\datalog\SRIR144V2\Tue_Feb_15_15_12_22_2022_slaveABF45\raw_data'
#fpath1 = r'D:\sts\UI1p0RC5\datalog\SRIR144V2\Tue_Feb_15_15_16_23_2022_slave_ABF56\raw_data'
#fpath1 = r'D:\sts\UI1p0RC5\datalog\SRIR144V2\Tue_Feb_15_15_22_47_2022_slaveABF67\raw_data'
#fpath1 = r'D:\sts\UI1p0RC5\datalog\SRIR144V2\Tue_Feb_15_16_06_50_2022_LRRABF0123\raw_data'
#fpath1 = r'D:\sts\UI1p0RC5\datalog\SRIR144V2\Tue_Feb_15_18_58_49_2022_TXON\raw_data'
#fpath1 = r'D:\sts\UI1p0RC5\datalog\SRIR144V2\Wed_Feb_16_14_19_55_2022_MRRABF01\raw_data'
#fpath1 = r'D:\sts\UI1p0RC5\datalog\SRIR144V2\Wed_Feb_16_15_38_03_2022_MRRABF45\raw_data'
#fpath1 = r'D:\sts\UI1p0RC5\datalog\SRIR144V2\Wed_Feb_16_15_50_03_2022_LRRABF4567\raw_data'
fpath1 = r'D:\sts\UI1p0RC5_18022022\UI1p0RC5\datalog\SRIR144V2\Wed_Feb_23_18_50_19_2022\raw_data'

sigsampling1= np.array([12,13,14,15,16])
sigsampling2= np.array([7,8,9])

bothfolders= [fpath1,fpath2]
samp = [sigsampling1,sigsampling2]

startRamp = 0
endRamp = 336
sigBin = 8
spurBin = 341

fig0, ax0 = plt.subplots(num=10)
fig1, ax1 = plt.subplots(num=11)
ax0.clear()
ax1.clear()

powerScale = 10 + 20*np.log10(2**31) - 20*np.log10(32768) - 20*np.log10(65536) + 7.54

for i in range(1):
    fpathx= bothfolders[i]
    x= np.load(fpathx+r'\Radar_Data_4.npy')
    x1 = x.reshape(-1,448,8)
    x2 = x1.transpose((0,2,1))
    sig= 10*np.log10(np.mean(np.abs(x)**2,axis=1))+ powerScale
    #plt.plot(sig)
    ax0.plot(10*np.log10(np.mean(np.abs(x2[:,0,startRamp:endRamp])**2, axis=1)) + powerScale, label='RX0')
    ax0.plot(10*np.log10(np.mean(np.abs(x2[:,1,startRamp:endRamp])**2, axis=1)) + powerScale, label='RX1')
    ax0.plot(10*np.log10(np.mean(np.abs(x2[:,2,startRamp:endRamp])**2, axis=1)) + powerScale, label='RX2')
    ax0.plot(10*np.log10(np.mean(np.abs(x2[:,3,startRamp:endRamp])**2, axis=1)) + powerScale, label='RX3')
    ax0.plot(10*np.log10(np.mean(np.abs(x2[:,4,startRamp:endRamp])**2, axis=1)) + powerScale, label='RX4')
    ax0.plot(10*np.log10(np.mean(np.abs(x2[:,5,startRamp:endRamp])**2, axis=1)) + powerScale, label='RX5')
    ax0.plot(10*np.log10(np.mean(np.abs(x2[:,6,startRamp:endRamp])**2, axis=1)) + powerScale, label='RX6')
    ax0.plot(10*np.log10(np.mean(np.abs(x2[:,7,startRamp:endRamp])**2, axis=1)) + powerScale, label='RX7')
    ax0.set_xlabel('Range bin')
    ax0.set_ylabel('Power in dBm')
    ax0.set_title('Range spectrum for ramps {}:{}'.format(startRamp, endRamp))

    sigPow = 10*np.log10(np.mean(np.abs(x2[sigBin,:, startRamp:endRamp])**2, axis=1)) + powerScale
    spurPow = 10*np.log10(np.mean(np.abs(x2[spurBin,:, startRamp:endRamp])**2, axis=1)) + powerScale

    y= np.abs(x2)[200:800,:, startRamp:endRamp]

    spurSamples1 = x2[spurBin,:,168:336]
    spurSamples2 = x2[spurBin,:,0:168]

    spurSamples1_fft = np.fft.fft(spurSamples1, axis=1)/168
    spurSamples2_fft = np.fft.fft(spurSamples2, axis=1)/168

    ax2[0].plot(10*np.log10(np.abs(spurSamples1_fft)**2).T)
    ax2[1].plot(10*np.log10(np.abs(spurSamples2_fft)**2).T)
    ax2[0].set_title('Doppler spectrum of spur bin {} for fs1 segment'.format(spurBin))
    ax2[1].set_title('Doppler spectrum of spur bin {} for fs2 segment'.format(spurBin))

    fig2.tight_layout()

    y2 = np.mean(y**2, axis=0)

    y3 = 10*np.log10(np.mean(y2, axis=1)) + powerScale

    print('Noise power, Signal Power, Spur Power')
    print('{:.2f}, {:.2f}, {:.2f}'.format(y3[0], sigPow[0], spurPow[0]))
    print('{:.2f}, {:.2f}, {:.2f}'.format(y3[1], sigPow[1], spurPow[1]))
    print('{:.2f}, {:.2f}, {:.2f}'.format(y3[2], sigPow[2], spurPow[2]))
    print('{:.2f}, {:.2f}, {:.2f}'.format(y3[3], sigPow[3], spurPow[3]))
    print('{:.2f}, {:.2f}, {:.2f}'.format(y3[4], sigPow[4], spurPow[4]))
    print('{:.2f}, {:.2f}, {:.2f}'.format(y3[5], sigPow[5], spurPow[5]))
    print('{:.2f}, {:.2f}, {:.2f}'.format(y3[6], sigPow[6], spurPow[6]))
    print('{:.2f}, {:.2f}, {:.2f}'.format(y3[7], sigPow[7], spurPow[7]))

    ax0.legend()

    x3 = x2[:,:,0:336]

    ax1.plot(10*np.log10(np.mean(np.abs(x3[:,0:8,:])**2, axis=2)) + powerScale)
    ax1.set_ylabel('Power in dBm')
    ax1.set_ylabel('Range bin')
    ax1.legend(['RX0', 'RX1', 'RX2', 'RX3', 'RX4', 'RX5', 'RX6', 'RX7'])
    ax1.set_title('Average power across first 336 ramps')


fig, ax = plt.subplots(2,2)
ax[0,0].clear()
ax[0,1].clear()
ax[1,0].clear()
ax[1,1].clear()

for i in range(1):
    fpathx= bothfolders[i]
    x= np.load(fpathx+r'\Radar_Data_6.npy')

    sig= 10*np.log10(np.abs(x)**2) + powerScale

    sigpower= 10*np.log10(np.sum(np.abs(x[samp[i],:])**2,axis=0)) + powerScale

    y= np.abs(x)[200:800,:]

    floor= 10*np.log10(np.mean(y**2,axis=0)) + powerScale

    floor3d= floor.reshape(-1,8).swapaxes(1,0).reshape(8,-1,14)

    sig3d= sigpower.reshape(-1,8).swapaxes(1,0).reshape(8,-1,14)

    # plt.figure(1)
    # plt.plot(sig)
    # plt.grid(True)


    #plt.subplot(2,2,1)
    ax[0,0].plot(floor3d[:,0:24,1], c=colx[i], lw=2)
    ax[0,0].set_title('Detection section, ramp1', fontsize=12)
    #plt.plot(sig3d[:,0:24,1],c='g',lw=2)
    ax[0,0].grid(True)
    ax[0,0].axis([0,7,-85,-65])
    #plt.subplot(2,2,3)
    ax[1,0].plot(floor3d[:,24:,1],c=colx[i],lw=2)
    ax[1,0].set_title('MIMO section, ramp1', fontsize=12)
    #plt.plot(sig3d[:,24:,1],c='g',lw=2)
    ax[1,0].grid(True)
    ax[1,0].axis([0,7,-85,-65])

    #plt.subplot(2,2,2)
    ax[0,1].plot(floor3d[:,0:24,2],c=colx[i],lw=2)
    ax[0,1].set_title('Detection section, ramp2', fontsize=12)
    #plt.plot(sig3d[:,0:24,2],c='g',lw=2)
    ax[0,1].grid(True)
    ax[0,1].axis([0,7,-85,-65])
    #plt.subplot(2,2,4)
    ax[1,1].plot(floor3d[:,24:,2],c=colx[i],lw=2)
    ax[1,1].set_title('MIMO section, ramp2', fontsize=12)
    #plt.plot(sig3d[:,24:,2],c='g',lw=2)
    ax[1,1].grid(True)
    ax[1,1].axis([0,7,-85,-65])

fig.tight_layout()
plt.show()