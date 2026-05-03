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
#plt.rcParams['axes.grid'] = True

from sts_class_serial_data import get_data_tcp
import sys

################################################################
plt.style.use('ggplot')

save_data='off'
data_store = 'D:\\Users\\Sumeer\\raw_data\\1024samp_td_fullprecision\\'

#if not os.path.exists(data_store):
#    os.makedirs(data_store)

################################################################


Nrx = 16 # complex channels
Nramp = 32

chirpNum = 1

fft_bypass = 1
data_compress = 3

data_flag = 'int16'

ipno= '192.168.1.173'
persistentTcp = 0

if (fft_bypass):
    nfft = 1024
else:
    nfft = 512

clight=3e8
fs=70e6

plot_freq_domain = 1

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

xff_plt = np.zeros((nfft,5),dtype='complex64')
xff_dB  = np.zeros((nfft,5))

Nsamples = nfft

frameSize = Nrx * Nramp * Nsamples

if (data_flag == 'int16'):
    frameSize = frameSize * 4
elif (data_flag == 'half'):
    frameSize = frameSize * 4
elif (data_flag == 'full'):
    frameSize = frameSize * 8
elif (data_flag == 'compr'):
    frameSize = frameSize * 2

################################################################
# tcs setting
################################################################

mytcp= get_data_tcp(ipno,data_flag) # tcp object

if (persistentTcp == 1):
    mytcp.set_persistent_tcp()

################################################################

count = 0
#SaveData = np.zeros((100,72,1024),dtype='complex64') # Added by Sai 
y = np.zeros((128))
while (count<=20000): # 100000
    count +=1
    
    if (mytcp.persistentTcp == 1):
        resR = mytcp.get_frame_module_byes_size(frameSize) # tcp receive
    else:
        resR = mytcp.get_frame_module_byes()
    
    #xff_uo,x2d= mytcp.fft_bytes_to_data_Ccode(resR,nfft,Nrx,Nramp,sfact) # [Nsamp,Nramp,Nrx]
    xff_uo,x2d= mytcp.bytedata_to_npy_wrapper(resR,nfft,Nrx,Nramp,sfact)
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
        xff_dBRe = np.real(xff_uo)
        xff_dBIm = np.imag(xff_uo)
    plt.clf()

    fig = plt.gcf();
    plt.tight_layout();
    
    if fft_bypass == 0:
        ax1 = fig.add_subplot(2, 2, 1)
        ax2 = fig.add_subplot(2, 2, 2, sharey = ax1)
        ax3 = fig.add_subplot(2, 2, 3, sharey = ax1)
        ax4 = fig.add_subplot(2, 2, 4, sharey = ax1)   

        ax1.set_title('RX 0-3');
        ax2.set_title('RX 4-7');
        ax3.set_title('RX 8-11');
        ax4.set_title('RX 12-15');

        ax1.plot(xff_dB[:, chirpNum*Nrx+0:chirpNum*Nrx+4])
        ax2.plot(xff_dB[:, chirpNum*Nrx+4:chirpNum*Nrx+8])
        ax3.plot(xff_dB[:, chirpNum*Nrx+8:chirpNum*Nrx+12])
        ax4.plot(xff_dB[:, chirpNum*Nrx+12:chirpNum*Nrx+16])

        ax1.grid(True)
        ax2.grid(True)
        ax3.grid(True)
        ax4.grid(True)

        ax1.legend(['0', '1', '2', '3'], loc="upper right")
        ax2.legend(['4', '5', '6', '7'], loc="upper right")
        ax3.legend(['8', '9', '10', '11'], loc="upper right")
        ax4.legend(['12', '13', '14', '15'], loc="upper right")
        
        # plt.minorticks_on()
        # plt.grid(which='major')
        # plt.grid(which='minor', linestyle = ':')
    
        # for row in axes: 
        #     for ax in row: 
        #         ax.grid(b=True, which='major', color='#666666', linestyle='-')
        #         ax.minorticks_on()  
        #         ax.grid(b=True, which='minor', color='#999999', linestyle='-',alpha=0.2)  
    else:
        
        if (plot_freq_domain == 1):
            td_data = xff_dBRe + 1j*xff_dBIm
        
            win_data = np.hanning(nfft)
        
            td_data1 = td_data * win_data[:,None]
        
            fd_data = np.fft.fft(td_data1, axis=0)

            ax1 = fig.add_subplot(1, 4, 1)
            ax2 = fig.add_subplot(1, 4, 2, sharey = ax1)
            ax3 = fig.add_subplot(1, 4, 3, sharey = ax1)
            ax4 = fig.add_subplot(1, 4, 4, sharey = ax1)

            ax1.plot(20*np.log10(np.abs(fd_data[0:512, chirpNum*Nrx+0:chirpNum*Nrx+4])))
            ax2.plot(20*np.log10(np.abs(fd_data[0:512, chirpNum*Nrx+4:chirpNum*Nrx+8])))
            ax3.plot(20*np.log10(np.abs(fd_data[0:512, chirpNum*Nrx+8:chirpNum*Nrx+12])))
            ax4.plot(20*np.log10(np.abs(fd_data[0:512, chirpNum*Nrx+12:chirpNum*Nrx+16])))

            ax1.set_axisbelow(True)
            ax1.minorticks_on()
            ax2.set_axisbelow(True)
            ax2.minorticks_on()
            ax3.set_axisbelow(True)
            ax3.minorticks_on()
            ax4.set_axisbelow(True)
            ax4.minorticks_on()
            
            ax1.grid(which='major', linestyle='-', linewidth=0.5, color='darkorange')
            ax1.grid(which='minor', linestyle='-', linewidth=0.5, color='silver')
            ax2.grid(which='major', linestyle='-', linewidth=0.5, color='darkorange')
            ax2.grid(which='minor', linestyle='-', linewidth=0.5, color='silver')
            ax3.grid(which='major', linestyle='-', linewidth=0.5, color='darkorange')
            ax3.grid(which='minor', linestyle='-', linewidth=0.5, color='silver')
            ax4.grid(which='major', linestyle='-', linewidth=0.5, color='darkorange')
            ax4.grid(which='minor', linestyle='-', linewidth=0.5, color='silver')

            plt.axis([0, 512, 30, 100])

        else:
        
            ax1 = fig.add_subplot(4, 2, 1)
            ax2 = fig.add_subplot(4, 2, 2, sharey = ax1)
            ax3 = fig.add_subplot(4, 2, 3, sharey = ax1)
            ax4 = fig.add_subplot(4, 2, 4, sharey = ax1)
            ax5 = fig.add_subplot(4, 2, 5, sharey = ax1)
            ax6 = fig.add_subplot(4, 2, 6, sharey = ax1)
            ax7 = fig.add_subplot(4, 2, 7, sharey = ax1)
            ax8 = fig.add_subplot(4, 2, 8, sharey = ax1)
        
            ax1.set_title('RX 0-3 Re');
            ax2.set_title('RX 0-3 Im');
            ax3.set_title('RX 4-7 Re');
            ax4.set_title('RX 4-7 Im');
            ax5.set_title('RX 8-11 Re');
            ax6.set_title('RX 8-11 Im');
            ax7.set_title('RX 12-15 Re');
            ax8.set_title('RX 12-15 Im');
   
            #if Nrx = 4, these corespond to different chirps
            ax1.plot(xff_dBRe[:, chirpNum*Nrx+0:chirpNum*Nrx+4])
            ax2.plot(xff_dBIm[:, chirpNum*Nrx+0:chirpNum*Nrx+4])
            ax3.plot(xff_dBRe[:, chirpNum*Nrx+4:chirpNum*Nrx+8])
            ax4.plot(xff_dBIm[:, chirpNum*Nrx+4:chirpNum*Nrx+8])
            ax5.plot(xff_dBRe[:, chirpNum*Nrx+8:chirpNum*Nrx+12])
            ax6.plot(xff_dBIm[:, chirpNum*Nrx+8:chirpNum*Nrx+12])
            ax7.plot(xff_dBRe[:, chirpNum*Nrx+12:chirpNum*Nrx+16])
            ax8.plot(xff_dBIm[:, chirpNum*Nrx+12:chirpNum*Nrx+16])
      
            ax1.set_axisbelow(True)
            ax1.minorticks_on()
            ax2.set_axisbelow(True)
            ax2.minorticks_on()
            ax3.set_axisbelow(True)
            ax3.minorticks_on()
            ax4.set_axisbelow(True)
            ax4.minorticks_on()
            ax5.set_axisbelow(True)
            ax5.minorticks_on()
            ax6.set_axisbelow(True)
            ax6.minorticks_on()
            ax7.set_axisbelow(True)
            ax7.minorticks_on()
            ax8.set_axisbelow(True)
            ax8.minorticks_on()
    
            ax1.legend(["0","1","2","3"])
            ax2.legend(["0","1","2","3"])
            ax3.legend(["4","5","6","7"])
            ax4.legend(["4","5","6","7"])
            ax5.legend(["8","9","10","11"])
            ax6.legend(["8","9","10","11"])
            ax7.legend(["12","13","14","15"])
            ax8.legend(["12","13","14","15"])
            
            ax1.grid(which='major', linestyle='-', linewidth=0.5, color='darkorange')
            ax1.grid(which='minor', linestyle='-', linewidth=0.5, color='silver')
            ax2.grid(which='major', linestyle='-', linewidth=0.5, color='darkorange')
            ax2.grid(which='minor', linestyle='-', linewidth=0.5, color='silver')
            ax3.grid(which='major', linestyle='-', linewidth=0.5, color='darkorange')
            ax3.grid(which='minor', linestyle='-', linewidth=0.5, color='silver')
            ax4.grid(which='major', linestyle='-', linewidth=0.5, color='darkorange')
            ax4.grid(which='minor', linestyle='-', linewidth=0.5, color='silver')
            ax5.grid(which='major', linestyle='-', linewidth=0.5, color='darkorange')
            ax5.grid(which='minor', linestyle='-', linewidth=0.5, color='silver')
            ax6.grid(which='major', linestyle='-', linewidth=0.5, color='darkorange')
            ax6.grid(which='minor', linestyle='-', linewidth=0.5, color='silver')
            ax7.grid(which='major', linestyle='-', linewidth=0.5, color='darkorange')
            ax7.grid(which='minor', linestyle='-', linewidth=0.5, color='silver')
            ax8.grid(which='major', linestyle='-', linewidth=0.5, color='darkorange')
            ax8.grid(which='minor', linestyle='-', linewidth=0.5, color='silver')
        
    plt.pause(0.000000001)  
    
    print(count)
    if (count==5):
        sys.exit()
             
