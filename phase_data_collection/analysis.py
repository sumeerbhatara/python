# -*- coding: utf-8 -*-
"""
Created on Thu Jun  2 18:56:38 2022

@author: sumeerb
"""
import ntpath
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats

plt.rcParams.update({
    "text.usetex": False,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial"],
    "mathtext.fontset": 'cm'})

plt.style.use('ggplot')

td_mode = True
data_flag = 'int16'
header_enable = True
NBytesheaderSkip = 128

if (header_enable == True):
    mipiHdrSize = 8
else:
    mipiHdrSize = 0

mipiPktSize =  4088
extraBytes = 8
bytesPerSample = 2

BW = 4e6
Nsamp = 2048
Ntx = 2
Nrx = 8
Nramps = 8
sfact = 1

if (data_flag=='full'):  # Altera does FFT, data received is fft flat32
    dt = np.dtype(np.float32)
    dt = dt.newbyteorder('L')
elif (data_flag=='hw_pc_fft'): # PC does FFT, data received is time series int
    dt = np.dtype(np.int16)
    dt = dt.newbyteorder('L')
elif (data_flag=='half'): # FPGA does range FFT, saves it in half precision
    dt = np.dtype(np.float16)
    dt = dt.newbyteorder('L')
elif (data_flag=='compr'): # compressed range FFT data. Mag=8b, Phase=8b (21/06)
    dt = np.dtype(np.uint8)
    dt = dt.newbyteorder('L')
elif (data_flag=='compx'): # compressed range FFT data. Mag=8b, Phase=8b (21/06)
    dt = np.dtype(np.uint8)
    dt = dt.newbyteorder('L')
elif (data_flag=='int16'): # In 4414, when we are using internal ADC, time domain data is always in integer mode
    dt = np.dtype(np.int16)
    dt = dt.newbyteorder('L')

def gen_mag_phase_lut():
    UInt = np.arange(256,dtype='float32')
    #MagLin = (2**(UInt*(29/255.0)-29.0)).astype('float32')

    PhaLin = UInt*(2*np.pi/255.0)-np.pi
    PhxLin = np.exp(-1j*PhaLin).astype('complex64')

    # decompress LUT for 3.0 HW compression

    Intl = np.arange(256,dtype='int32')

    shift = Intl >> 3
    mantissa = Intl & 7
    magMantissaLut = np.array([0.0, 0.09050773, 0.18920712, 0.29683955, 0.41421356,0.54221083, 0.68179283, 0.83400809])

    sfactinit = 1/(2**31-1)
    MagLUTx = (((1 + magMantissaLut[mantissa]) * (2**shift)) + 14)*sfactinit

    MagLUT = (MagLUTx).astype('float32')

    return MagLUT, PhxLin

def bytedata_to_npy(resR,nsamp,Nrx,Nramp,sfact):

    a = np.frombuffer(resR, dtype=dt)
    x2D_temp = a.reshape(nsamp*2,-1,order='F') # 2Xrange, NrxXNramp
    x2D = (x2D_temp[0::2,:] + 1j*x2D_temp[1::2,:])*sfact # range,NrxXNramp
    x3D= x2D.reshape(-1,Nrx,Nramp,order='F') # Npts, Nrx, Nramps (Ntx X NrampsperTX)

    return x2D,x3D

def bytedata_to_npy_wrapper(resRf,nsamp,Nrx,Nramp,sfact, MagLUT, PhxLin):
    # 'SRIR256_1p7','SRIR144','SRIR16','SRIR16_legacy_fw35'

    resR = resRf[NBytesheaderSkip:]

    if (data_flag =='compx'): # 3.0 4414 hw de-compression
        x2D,x3D = bytedata_to_npy_compressed_hw(resR,nsamp,Nrx,Nramp,sfact, MagLUT, PhxLin) # uses LUT for de-compression
    else:
        x2D,x3D = bytedata_to_npy(resR,nsamp,Nrx,Nramp,sfact)

    return x2D, x3D # 3D is (Npts,Nrx,Nramps), 2D is (Npts,NrxXNramps)

def bytedata_to_npy_compressed_hw(resR,nsamp,Nrx,Nramp,sfact, MagLUT, PhxLin):
# 4441 3.0 de-compression (hw based)

    a = np.frombuffer(resR, dtype=dt)
    x2D_temp = a.reshape(nsamp*2,-1,order='F') # 2Xrange, NrxXNramp
    PhaInt = x2D_temp[1::2,:]
    MagInt = x2D_temp[0::2,:]

    # addition to support 3.0 4414 HW based de-compression

    x2D = MagLUT[MagInt]*PhxLin[PhaInt]#*sfact
    #x3D = x2D.reshape(-1,Nrx,Nramp,order='F') # Npts, Nrx, Nramps (Ntx X NrampsperTX)
    x3D = x2D.reshape(-1,Nramp,Nrx).transpose((0,2,1))

    return x2D,x3D

def expand_binshift(cal_folder,Ntx,Nrx,Nramp): #tested

    bin_shiftn= np.load(cal_folder+'\\cal\\bin_shiftn.npy')
    bin_shift_max= np.load(cal_folder+'\\cal\\bin_shift_max.npy')[0]
    NrampperTX= int(Nramp)//Ntx

    bins= bin_shiftn.reshape(int(Ntx),int(Nrx))
    binsr= np.repeat(bins,int(NrampperTX),axis=0)
    bin_shiftne= binsr.flatten()

    return bin_shiftne,bin_shift_max

def extend_bin_shift(binshiftFolder, Ntx, Nrx, Nramps):

    bin_shiftne, bin_shift_max = expand_binshift(binshiftFolder, Ntx, Nrx, Nramps)

    return bin_shiftne, bin_shift_max

def do_binshift(datainp,bin_shiftn,bin_shift_max): #tested

    Nsamp= datainp.shape[0]
    Nchan= datainp.shape[1]
    Nsampa= Nsamp-bin_shift_max

    dataout= np.zeros_like(datainp)[0:Nsampa,:]

    for i in range(Nchan):

        if i == 336:
            count = 1

        dataout[:,i]= datainp[bin_shiftn[i]:,i][0:Nsampa]


    return dataout

def apply_bin_shift(x2D, bin_shiftne, bin_shift_max):

    # if (self.entry_defaults['pApplyBinshift']=='1'):
    xff_uoxs = do_binshift(x2D, bin_shiftne, bin_shift_max)
    # else:
    #     self.xff_uoxs= np.copy(self.xff_uox)

    return xff_uoxs

if __name__ == "__main__":

    MagLUT, PhxLin = gen_mag_phase_lut()
    powerScale = 20*np.log10(2**31) - 20*np.log10(32768) - 20*np.log10(65536) + 10 + 7.54

    cal_folder = r'C:/Users/sumeerb/Downloads/Thu_Jun_2_17_18_16_2022_IP100_4GHz_Quick_Binshift'

    #bin_shiftne, bin_shift_max = extend_bin_shift(cal_folder, Ntx, Nrx, Nramps)

    #folder = 'C:/Users/sumeerb/Downloads/Phase_Shifter_data/02Jun2022_18_02_23_IP100_4GHz_MRR/'
    folder = 'C:/Users/sumeerb/Downloads/'
    for inx in np.arange(1):
        fname = folder + f'Radar_Data_fd_{inx}.bin'
        fh = open(fname, "rb")
        resR = bytearray(fh.read())
        fh.close()

        x2D, x3D = bytedata_to_npy_wrapper(resR, Nsamp, Nrx, Nramps, sfact, MagLUT, PhxLin)

        np.save(folder + f'Radar_Data_{inx}.npy', x2D)

    data = apply_bin_shift(x2D, bin_shiftne, bin_shift_max)
    data2 = data.reshape(-1,Nramps,Nrx)
    data3 = data2.transpose((0,2,1))

    fig, axs = plt.subplots(4, 2, num=1)

    mag = 20*np.log10(np.abs(data3[:,:,:])) + powerScale

    peakBin = np.argmax(mag[5:,:,:], axis=0) + 5

    ang = np.zeros((Nrx, Nramps))

    for m in np.arange(Nrx):
        for k in np.arange(Nramps):
            ang[m, k] = np.angle(data3[peakBin[m, k], m, k])

    axs[0,0].plot(np.unwrap(ang[0,:])*180/np.pi)
    axs[1,0].plot(np.unwrap(ang[1,:])*180/np.pi)
    axs[2,0].plot(np.unwrap(ang[2,:])*180/np.pi)
    axs[3,0].plot(np.unwrap(ang[3,:])*180/np.pi)
    axs[0,1].plot(np.unwrap(ang[4,:])*180/np.pi)
    axs[1,1].plot(np.unwrap(ang[5,:])*180/np.pi)
    axs[2,1].plot(np.unwrap(ang[6,:])*180/np.pi)
    axs[3,1].plot(np.unwrap(ang[7,:])*180/np.pi)

    axs[0,0].set_title('RX0', fontsize=12)
    axs[1,0].set_title('RX1', fontsize=12)
    axs[2,0].set_title('RX2', fontsize=12)
    axs[3,0].set_title('RX3', fontsize=12)
    axs[0,1].set_title('RX4', fontsize=12)
    axs[1,1].set_title('RX5', fontsize=12)
    axs[2,1].set_title('RX6', fontsize=12)
    axs[3,1].set_title('RX7', fontsize=12)

    fig.tight_layout()