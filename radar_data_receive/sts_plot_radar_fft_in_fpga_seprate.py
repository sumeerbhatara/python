# -*- coding: utf-8 -*-
"""
Created on Wed Jan 24 16:36:03 2018

@author: Apu
"""
################################################################

#from sts_class_viz_tf import sts_class_viz_2d_plot
import numpy as np
from matplotlib import pyplot as plt
from sts_class_serial_data import get_data_tcp
import sys

################################################################
save_data='off'
data_store = 'D:\\STS_Project\\16chrealtime\\data_collection\\'

#if not os.path.exists(data_store):
#    os.makedirs(data_store)

################################################################


Nrx=16 # complex channels
Nramp=16

fft_bypass = 0
data_compress = 0

if(fft_bypass):
    nfft= 1024
else:
    nfft= 512

clight=3e8
fs=40e6

T= nfft/fs
fdelta= 1/T
faxis= np.arange(nfft)

RRes= 0.075

raxis= faxis*RRes

  
#sfact=1/(2*nfft*2048)
if(fft_bypass==1):
    sfact=1
elif(data_compress==1):
    sfact=1
else:
    sfact=1/2048   
#sfact= 1

xff_plt= np.zeros((nfft,5),dtype='complex64')
xff_dB=  np.zeros((nfft,5))

################################################################
# tcs setting
################################################################

data_flag= 'hw_fpga_fft'
#data_flag= 'hw_pc_fft'

ipno= '192.168.1.133'


mytcp= get_data_tcp(ipno,data_flag) # tcp object
################################################################

count=0
#SaveData = np.zeros((100,72,1024),dtype='complex64') # Added by Sai 
y = np.zeros((128))
while (count<=20000): # 100000
    count +=1
        
    resR= mytcp.get_frame_module_byes() # tcp receive


    
    xff_uo,x2d= mytcp.fft_bytes_to_data_Ccode(resR[4096:],nfft,Nrx,Nramp,sfact) # [Nsamp,Nramp,Nrx]
    timestamp = np.frombuffer(resR[0:8], dtype=np.uint32);

    print('Received {} bytes at {}:{}'.format(len(resR), timestamp[0], timestamp[1]));    
    
    #raw_data = mytcp.fft_bytes_to_data_v1(resR)
    
    #SaveData[count,:,:] = xff_uo.T # Added by Sai
    if (save_data=='on'):
        #np.save(data_store + "Radar_Data_Time" + str(count), xdata)
        np.save(data_store + "RAMP_BP_Bishift_data_" + str(count), xff_uo)
        #np.save(data_store + "Full_Doppler_RAW_RAMP_SP_" + str(count), raw_data)
        
    if(fft_bypass==0):
        if(data_compress==1):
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
    
    ax1.set_title('Plot1');
    ax2.set_title('Plot2');
    ax3.set_title('Plot3');
    ax4.set_title('Plot4');
    
    if(fft_bypass==0):
        ax1.set_xlim(0,100)
        ax2.set_xlim(0,100)
        ax3.set_xlim(0,100)
        ax4.set_xlim(0,100)
        
        ax1.set_ylim(-90,-30)
        ax2.set_ylim(-90,-30)
        ax3.set_ylim(-90,-30)
        ax4.set_ylim(-90,-30)
    
    ax1.legend(["1","2","3","4"])
    ax2.legend(["1","2","3","4"])
    ax3.legend(["1","2","3","4"])
    ax4.legend(["1","2","3","4"])

    ax1.plot(xff_dB[:, 0:4])
    ax2.plot(xff_dB[:, 4:8])
    ax3.plot(xff_dB[:, 8:12])
    ax4.plot(xff_dB[:, 12:16])

    ax1.grid()
    plt.grid();
    plt.pause(0.001)  
    
    print(count)
#    if(count==3):
#        sys.exit()
	
                
