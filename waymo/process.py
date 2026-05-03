# -*- coding: utf-8 -*-
"""
Created on Fri Dec 13 11:48:36 2019

@author: User
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy.io import loadmat

plt.close('all')

##########################################################
# Input parameters
##########################################################

toneloc= 2.38 #7.142 # in meter
BW= [120e6,630e6,1800e6]
Nrbins= 512 # No of ranges
Ndbins= 512 # No of ramps

Nrbins_plot= Nrbins#//2

file_path= 'D:\\sts\\Radar_UI\\0.97\\datalog\\SRIR256_1p7\\'

#filelist= [
#'Wed_Dec_18_15_31_33_2019_120MHz',
#'Wed_Dec_18_15_28_17_2019_630MHz']
#'Wed_Dec_18_15_33_04_2019_1800MHz']

#filelist= [
#'Fri_Dec_20_11_38_41_2019_120MHz',
#'Fri_Dec_20_11_37_32_2019_630MHz']

filelist= [
'Fri_Dec_20_11_38_41_2019_120MHz',
#'Fri_Dec_20_19_01_47_2019']
'Fri_Dec_20_19_18_49_2019']

N= len(filelist)

plt.figure(1,figsize=(16,9))

for i in range(N):
    
    fdatao= np.load(file_path+filelist[i]+'\\raw_data\\Radar_Data_Sel_fd_10.npy')
    
    fdata= np.squeeze(fdatao[:,0,:,:])

    fzpad= np.pad(fdata[:,1:],((0,0),(0,1)),'constant')
    
    fzpad_dfft= np.fft.fft(fzpad,axis=1)/(Ndbins-1)
    
    RRes= 3e8/(2*BW[i])
        
    Rangex= np.arange(Nrbins)*RRes
    
    fdata_dB= 10*np.log10(np.mean(np.abs(fdata)**2,axis=1))+10
    fdata_dfft_dB= 10*np.log10(np.abs(fzpad_dfft[:,0])**2)+10
    
    plt.subplot(1,2,i+1)       
    plt.plot(Rangex[0:Nrbins_plot],fdata_dB[0:Nrbins_plot],lw=3)
    plt.plot(Rangex[0:Nrbins_plot],fdata_dfft_dB[0:Nrbins_plot],lw=3)
    plt.grid(True)

    plt.legend([filelist[i]+'_range_fft',filelist[i]+'_range_doppler_fft'])
    plt.axvline(toneloc,lw=3,c='m',alpha=0.5)
    
    plt.axis([0,Rangex[min(Nrbins_plot,Nrbins-1)],-100,-20])

    plt.xlabel('Range (m)')
    plt.ylabel('dBm')

#plt.savefig('waymo_processed_rd.png',dpi=600)

#plt.figure(2,figsize=(16,9))

for i in range(N):
    
    plt.figure(2 + i,figsize=(16,9))
    tdatao= np.load(file_path+filelist[i]+'\\raw_data\\Radar_Data_Sel_td_10.npy')
    
    tdata= np.squeeze(tdatao[:,:,:,:])

    fig, axs = plt.subplots(4,4)
    axs[0, 0].plot(tdata[:,:,0].real)
    axs[0, 1].plot(tdata[:,:,0].imag)
    axs[0, 2].plot(tdata[:,:,1].real)
    axs[0, 3].plot(tdata[:,:,1].imag)
    axs[1, 0].plot(tdata[:,:,2].real)
    axs[1, 1].plot(tdata[:,:,2].imag)
    axs[1, 2].plot(tdata[:,:,3].real)
    axs[1, 3].plot(tdata[:,:,3].imag)
    axs[2, 0].plot(tdata[:,:,4].real)
    axs[2, 1].plot(tdata[:,:,4].imag)
    axs[2, 2].plot(tdata[:,:,5].real)
    axs[2, 3].plot(tdata[:,:,5].imag)
    axs[3, 0].plot(tdata[:,:,6].real)
    axs[3, 1].plot(tdata[:,:,6].imag)
    axs[3, 2].plot(tdata[:,:,7].real)
    axs[3, 3].plot(tdata[:,:,7].imag)
    #plt.axis([0,Nrbins,-2048,2048])
    #plt.grid(True)
    #plt.legend([filelist[i]+'_ADCvsTime'])    



