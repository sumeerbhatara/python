# -*- coding: utf-8 -*-
"""
Created on Wed Jan 24 16:36:03 2018

@author: Apu
"""
################################################################

#from sts_class_viz_tf import sts_class_viz_2d_plot
import numpy as np
from matplotlib import rcParams
rcParams['font.family'] = 'sans-serif'
rcParams['font.sans-serif'] = 'Arial'
import matplotlib.pyplot as plt
from sts_class_serial_data import get_data_tcp
import sys

################################################################
plt.style.use('ggplot')

save_data='on'
data_store = 'D:\\Users\\Sumeer\\raw_data\\1024samp_td_fullprecision\\'

#if not os.path.exists(data_store):
#    os.makedirs(data_store)

################################################################


Nrx = 4 # complex channels
Nramp = 256

fft_bypass = 1
data_compress = 0

if (fft_bypass):
    nfft = 1024
else:
    nfft = 1024

clight=3e8
fs=40e6

T= nfft/fs
fdelta= 1/T
faxis= np.arange(nfft)

RRes = 0.08333

raxis= faxis*RRes

  
#sfact=1/(2*nfft*2048)
if (fft_bypass==1):
    sfact=1 # 1/2048
elif (data_compress==1):
    sfact=1
else:
    sfact=1
#sfact= 1

xff_plt= np.zeros((nfft,5),dtype='complex64')
xff_dB=  np.zeros((nfft,5))

################################################################
# tcs setting
################################################################

if (data_compress==1):
  data_flag= 'compr'
else:
  data_flag= 'half'

data_flag = 'full'
#data_flag= 'hw_pc_fft'

ipno= '192.168.1.117'


mytcp= get_data_tcp(ipno,data_flag) # tcp object
################################################################

count = 0
#SaveData = np.zeros((100,72,1024),dtype='complex64') # Added by Sai 
y = np.zeros((128))
while (count<=20000): # 100000
    count +=1
        
    resR= mytcp.get_frame_module_byes() # tcp receive

    
    xff_uo,x2d= mytcp.fft_bytes_to_data_Ccode(resR,nfft,Nrx,Nramp,sfact) # [Nsamp,Nramp,Nrx]
    #raw_data = mytcp.fft_bytes_to_data_v1(resR)
   
    #SaveData[count,:,:] = xff_uo.T # Added by Sai
    if (save_data == 'on'):
        np.save(data_store + "Radar_Data_" + str(count), xff_uo)
        #np.save(data_store + "RAMP_wowin_data_" + str(count), xff_uo)
        #np.save(data_store + "Full_Doppler_RAW_RAMP_SP_" + str(count), raw_data)
        
    if (fft_bypass == 0):
        if (data_compress == 1):
            xff_dB = np.imag(xff_uo)  
        else:
            xff_dB = 20*np.log10(np.abs(xff_uo))  
            #xff_dB = np.floor((((np.log2(np.abs(xff_uo)))+29)*(255/29))+0.5)
            #xff_dB = (np.arctan2(np.real(xff_uo),np.imag(xff_uo))+3.141)*((256*0.5)/(3.141))
    else:
        xff_dB = np.real(xff_uo)
    plt.clf()

    fig = plt.gcf();
    plt.tight_layout();
    
    ax1 = fig.add_subplot(2, 2, 1)
    ax2 = fig.add_subplot(2, 2, 2, sharey = ax1)
    ax3 = fig.add_subplot(2, 2, 3, sharey = ax1)
    ax4 = fig.add_subplot(2, 2, 4, sharey = ax1)
    
    ax1.set_title('RX 0-3');
    ax2.set_title('RX 4-7');
    ax3.set_title('RX 8-11');
    ax4.set_title('RX 12-15');
    
#    if(fft_bypass==0):
#        ax1.set_xlim(0,100)
#        ax2.set_xlim(0,100)
#        ax3.set_xlim(0,100)
#        ax4.set_xlim(0,100)
#        
#        ax1.set_ylim(-120,-30)
#        ax2.set_ylim(-120,-30)
#        ax3.set_ylim(-120,-30)
#        ax4.set_ylim(-120,-30)
    
    ax1.legend(["1","2","3","4"])
    ax2.legend(["1","2","3","4"])
    ax3.legend(["1","2","3","4"])
    ax4.legend(["1","2","3","4"])


#    ax1.plot(xff_dB[:, 0:4])
#    ax1.plot(xff_dB[:, 16:20])
#    ax1.plot(xff_dB[:, 32:36])
#    ax1.plot(xff_dB[:, 48:52])
#    ax1.plot(xff_dB[:, 64 : 68])
#    ax1.plot(xff_dB[:,80 : 84])
#    ax1.plot(xff_dB[:,96 : 100])
#    ax1.plot(xff_dB[:,112 : 116])
#
#    ax2.plot(xff_dB[: ,4:8])
#    ax2.plot(xff_dB[: ,20 : 24])
#    ax2.plot(xff_dB[: ,36 : 40])
#    ax2.plot(xff_dB[: ,52 : 56])
#    ax2.plot(xff_dB[: ,68 : 72])
#    ax2.plot(xff_dB[: ,84 : 88])
#    ax2.plot(xff_dB[: ,100 : 104])
#    ax2.plot(xff_dB[: ,116 : 120])
##
#    ax3.plot(xff_dB[: ,8:12])
#    ax3.plot(xff_dB[: ,24 : 28])
#    ax3.plot(xff_dB[: ,40 : 44])
#    ax3.plot(xff_dB[: ,56 : 60])
#    ax3.plot(xff_dB[: ,72 : 76])
#    ax3.plot(xff_dB[: ,88 : 92])
#    ax3.plot(xff_dB[: ,104 : 108])
#    ax3.plot(xff_dB[: ,120 : 124])
#   
#    ax4.plot(xff_dB[: ,12 : 16])
#    ax4.plot(xff_dB[: ,28 : 32])
#    ax4.plot(xff_dB[: ,44 : 48])
#    ax4.plot(xff_dB[: ,60 : 64])
#    ax4.plot(xff_dB[: ,76 : 80])
#    ax4.plot(xff_dB[: ,92 : 96])
#    ax4.plot(xff_dB[: ,108 : 112])
#    ax4.plot(xff_dB[: ,124 : 128])
    
#    ax1.plot(xff_dB[:, 0:16])
#    ax2.plot(xff_dB[:, 512:528])
#    ax3.plot(xff_dB[:, 1024:1040])
#    ax4.plot(xff_dB[:, 1536:1552])
#    ax1.plot(xff_dB[26, 0:512])
#    ax2.plot(xff_dB[26, 512:1024])
#    ax3.plot(xff_dB[26, 1024:1536])
#    ax4.plot(xff_dB[26, 1536:2048])
#    ax1.plot(xff_dB[:60, 0:512])
#    ax2.plot(xff_dB[:60, 512:1024])
#    ax3.plot(xff_dB[:60, 1024:1536])
#    ax4.plot(xff_dB[:60, 1536:2048])
#    ax1.plot(xff_dB[15:35, 0:512])
#    ax2.plot(xff_dB[15:35, 512:1024])
#    ax3.plot(xff_dB[15:35, 1024:1536])
#    ax4.plot(xff_dB[15:35, 1536:2048])
    #ax1.plot(xff_dB[:, 0:4])
    #ax2.plot(xff_dB[:,4:8])
    #ax3.plot(xff_dB[:, 8:12])
    #ax4.plot(xff_dB[:, 12:16])
    
    ax1.plot(xff_dB[:, 0:4])
    ax2.plot(xff_dB[:, 4:8])
    ax3.plot(xff_dB[:, 8:12])
    ax4.plot(xff_dB[:, 12:16])
#    ax1.plot(xff_dB[:,12])
#    ax2.plot(xff_dB[:,13])
#    ax3.plot(xff_dB[:,14])
#    ax4.plot(xff_dB[:,15])   
    #ax4.plot(xff_dB[:, (16*(Nramp-1-32))+12:(16*(Nramp-1-32))+16])    

#    ax1.plot(20*np.log10(y[0:32]))
#    ax2.plot(20*np.log10(y[32:64]))
#    ax3.plot(20*np.log10(y[64:96]))
#    ax4.plot(20*np.log10(y[96:128]))
    ax1.grid()
    plt.grid();
    plt.pause(0.001)  
    
    print(count)
    if (count==2500):
        sys.exit()
             
