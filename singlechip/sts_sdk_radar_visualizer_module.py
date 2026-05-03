# -*- coding: utf-8 -*-
"""
Created on Fri Apr 13 15:57:28 2018

@author: Apu
"""
# sts visualizer:

import numpy as np
from matplotlib import pyplot as plt
from sts_class_viz_tdviewer import viz_basic_viewer as viz_basic_tdviewer
from sts_class_serial_data import get_data_tcp

def sts_tdomain_viewer_beta(cal_folder,Max_Range,data_save,entry_defaults):  
    
    plt.close('all')    

#   assign dictionary variables
    
    Ntx= entry_defaults['Ntx']
    Nchan= entry_defaults['Nrx'] 
    Nramp= entry_defaults['Nramp']     
    selPre= entry_defaults['pPrecision']
    Nfft= entry_defaults['Nsamp']
    RRes= entry_defaults['RRes']
    ipno= entry_defaults['pipno']
    Nframes= entry_defaults['Nframes']
    refbin= entry_defaults['refbin']
    rxsel= np.array(entry_defaults['rxsel'])
    txsel= np.array(entry_defaults['txsel'])
    fwkey= entry_defaults['pFWSelection']
    fold_name= entry_defaults['pRAWdatapath']
    roffset = int(entry_defaults['pRangeOffset'])    
            
########################################
# Bin shift related:
########################################
            
########################################
# Modulation setting:
########################################
    
    if ('SRIR16' in fwkey):                
        sfact=1/(2048*2*Nfft) # for FFT & 2048 for ADC 
    else:
        sfact=1/(2048) #2048 for ADC
           
########################################
# PC Viz setting:
########################################
    
    if (Max_Range==1):
        Nvalid= Nfft
        maxZ= Nvalid*RRes # displays +/-4m along x. 0-2*maxL in z
    else:
        maxZ= 15 # displays +/-4m along x. 0-2*maxL in z
        Nvalid= np.floor(maxZ/RRes).astype('int')
            
########################################
# TCP object creation: 
########################################
    
    mytcp= get_data_tcp(ipno,entry_defaults['pdutPort'],selPre,entry_defaults['pNoOfHeaderBytes']) # tcp object
        
########################################
# waveform viz setting:
########################################
    
    taxis= np.arange(Nframes) # time axis in us
    rbaxis= np.arange(Nvalid)
    raxis= (rbaxis+roffset)*RRes
    Nc1= 2 # No of time series displayed
    Nc2= rxsel.size*txsel.size

    ml= viz_basic_tdviewer(taxis,rbaxis,raxis,Nfft*2,Nc1,Nc2,refbin,entry_defaults['txrxsel_iterlist'],Nframes)
 
########################################
# Main computing:
########################################
    
    count=0

    nrej= int(entry_defaults['pRangeSkipNpts'])
    rwin= np.append(np.zeros(nrej),np.hanning(2*Nfft-nrej))
        
    xff_dB=np.zeros((Nvalid,Nc2))
    
    rminmax= np.zeros((0,3))
    
    while (count<Nframes):
        resR= mytcp.get_frame_module_bytes() # tcp receive
        xft_uox,xft_uond= mytcp.bytedata_to_npy_timedomain(resR,entry_defaults['Nsamp'],entry_defaults['Nrx'],Nramp,sfact)

        xft4D= xft_uox.reshape(-1,Nramp,Nchan).swapaxes(2,1).reshape(-1,Nchan,Ntx,Nramp//Ntx)  # time, RX, TX, No of ramps/TX
        xft4Dsel= xft4D[:,rxsel,:,:][:,:,txsel,:]                  
        xft4Dsel_rfft= np.fft.fft(xft4Dsel.conj()*rwin[:,None,None,None],axis=0)/(2*Nfft)*sfact

        if (data_save==1):        
            np.save(fold_name+'Radar_Data_Sel_td_'+str(count)+'.npy',xft4Dsel)
            np.save(fold_name+'Radar_Data_Sel_fd_'+str(count)+'.npy',xft4Dsel_rfft)
            
        xtdsel= xft4Dsel[:,:,:,0].swapaxes(2,1).reshape(-1,Nc2)

        xff_uox_full= np.transpose(xft4Dsel_rfft,(0,2,3,1)).reshape(-1,Nchan*Nramp)
        xff_uox= xff_uox_full[0:Nfft,:]                                               
        xff_dB_ri= xff_uox[0:Nvalid,:]
        
        xff_dB= 20*np.log10(np.abs(xff_dB_ri))+10

        data_sliced_dBm= 20*np.log10(np.abs(xff_dB_ri[refbin,:]))+10
        
        minmax= np.array([count,np.amax(data_sliced_dBm),np.amin(data_sliced_dBm)])

        rminmax= np.vstack((rminmax,minmax))
        	        
        ml.run(rminmax,xff_dB,xtdsel)
        plt.pause(0.000000000001)
        print(count, ' of ', Nframes) 
        
        count +=1
        
    mytcp.s.close()
    del mytcp
    del ml

    return
