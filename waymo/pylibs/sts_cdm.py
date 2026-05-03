# -*- coding: utf-8 -*-
"""
Created on Tue Mar  5 12:34:57 2019

@author: Sai Gunaranjan Pelluri
"""

import numpy as np
from scipy.signal import max_len_seq
from scipy.linalg import hadamard

def demux_coded_data(data_flatten,code):
    num_chirps_tdm = 128
    num_chirps_cdm = 127
    num_rx = 4
    num_tx = 4
    data_flatten = data_flatten.T #[num_rx*num_chirps_tdm, range]
    data_cube_rfft = data_flatten.reshape(num_chirps_tdm, num_rx, -1).astype('complex64') # [num_chirps_tdm, num_rx, num_range]
    num_range = data_cube_rfft.shape[2]

    if code=='mls':
        data_cube_rfft = data_cube_rfft[0:num_chirps_cdm,:,:]
        mindex=7
        seq_0_1 = max_len_seq(mindex)[0]
        seq_complex= np.exp(-1j*np.pi*seq_0_1)
        num_mls_code_seqs = 4
        nativecode_val= np.zeros((num_mls_code_seqs,num_chirps_cdm),dtype='complex64')
        for i in range(num_mls_code_seqs):
            nativecode_val[i,:]= np.roll(seq_complex,i)
    elif code=='walsh':   
        nativecode_ideal_val = hadamard(num_chirps_tdm)
        seq_0_pi = (1-nativecode_ideal_val)*np.pi/2
        seq_complex = np.exp(-1j*seq_0_pi)
        nativecode_val = seq_complex[0:num_tx,:]
    
    tx0_cconj = data_cube_rfft*(nativecode_val[0,:][:,None,None])
    tx1_cconj = data_cube_rfft*(nativecode_val[1,:][:,None,None])
    tx2_cconj = data_cube_rfft*(nativecode_val[2,:][:,None,None])
    tx3_cconj = data_cube_rfft*(nativecode_val[3,:][:,None,None])
    
    if code == 'mls':
        tx0_cconj = np.pad(tx0_cconj, ((0, 1), (0, 0), (0, 0)), 'constant')
        tx1_cconj = np.pad(tx1_cconj, ((0, 1), (0, 0), (0, 0)), 'constant')
        tx2_cconj = np.pad(tx2_cconj, ((0, 1), (0, 0), (0, 0)), 'constant')
        tx3_cconj = np.pad(tx3_cconj, ((0, 1), (0, 0), (0, 0)), 'constant')

    
	# FFT along the doppler dimension to separate out the data
    tx0_sep = np.fft.fft(tx0_cconj,axis=0) # [num_chirps_tdm, num_rx, num_range]
    tx1_sep = np.fft.fft(tx1_cconj,axis=0) # [num_chirps_tdm, num_rx, num_range]
    tx2_sep = np.fft.fft(tx2_cconj,axis=0) # [num_chirps_tdm, num_rx, num_range]
    tx3_sep = np.fft.fft(tx3_cconj,axis=0) # [num_chirps_tdm, num_rx, num_range]

    temp1 = np.concatenate((tx0_sep,tx1_sep,tx2_sep,tx3_sep),axis=1) #[num_chirps_tdm, num_rx*num_tx, num_range]
    temp2 = np.transpose(temp1, (0,2,1))  #[num_chirps_tdm, num_range, num_rx*num_tx]
    temp3 = temp2.reshape(num_chirps_tdm, num_range, num_rx, num_tx) #[num_chirps_tdm, num_range, num_tx, num_rx]
    data_reorder = np.transpose(temp3, (1,3,2,0)) #[num_range, num_rx, num_tx, num_chirps_tdm]
    
    return data_reorder
	
	
	
	
def demux_coded_data_3d_input(raw_data_cube,code):
    num_chirps_tdm = 128
    num_chirps_cdm = 127
    num_rx = 4
    num_tx = 4
    data_cube_rfft = np.transpose(raw_data_cube, (2,1,0)) # [num_chirps_tdm, num_rx, num_range]
    num_range = data_cube_rfft.shape[2]

    if code=='mls':
        data_cube_rfft = data_cube_rfft[0:num_chirps_cdm,:,:]
        mindex=7
        seq_0_1 = max_len_seq(mindex)[0]
        seq_complex= np.exp(-1j*np.pi*seq_0_1)
        num_mls_code_seqs = 4
        nativecode_val= np.zeros((num_mls_code_seqs,num_chirps_cdm),dtype='complex64')
        for i in range(num_mls_code_seqs):
            nativecode_val[i,:]= np.roll(seq_complex,i)
    elif code=='walsh':   
        nativecode_ideal_val = hadamard(num_chirps_tdm)
        seq_0_pi = (1-nativecode_ideal_val)*np.pi/2
        seq_complex = np.exp(-1j*seq_0_pi)
        nativecode_val = seq_complex[0:num_tx,:]
    
    tx0_cconj = data_cube_rfft*(nativecode_val[0,:][:,None,None])
    tx1_cconj = data_cube_rfft*(nativecode_val[1,:][:,None,None])
    tx2_cconj = data_cube_rfft*(nativecode_val[2,:][:,None,None])
    tx3_cconj = data_cube_rfft*(nativecode_val[3,:][:,None,None])
    
    if code == 'mls':
        tx0_cconj = np.pad(tx0_cconj, ((0, 1), (0, 0), (0, 0)), 'constant')
        tx1_cconj = np.pad(tx1_cconj, ((0, 1), (0, 0), (0, 0)), 'constant')
        tx2_cconj = np.pad(tx2_cconj, ((0, 1), (0, 0), (0, 0)), 'constant')
        tx3_cconj = np.pad(tx3_cconj, ((0, 1), (0, 0), (0, 0)), 'constant')
    
	# FFT along the doppler dimension to separate out the data
    tx0_sep = np.fft.fft(tx0_cconj,axis=0) # [num_chirps_tdm, num_rx, num_range]
    tx1_sep = np.fft.fft(tx1_cconj,axis=0) # [num_chirps_tdm, num_rx, num_range]
    tx2_sep = np.fft.fft(tx2_cconj,axis=0) # [num_chirps_tdm, num_rx, num_range]
    tx3_sep = np.fft.fft(tx3_cconj,axis=0) # [num_chirps_tdm, num_rx, num_range]

    temp1 = np.concatenate((tx0_sep,tx1_sep,tx2_sep,tx3_sep),axis=1) #[num_chirps_tdm, num_rx*num_tx, num_range]
    temp2 = np.transpose(temp1, (0,2,1))  #[num_chirps_tdm, num_range, num_rx*num_tx]
    temp3 = temp2.reshape(num_chirps_tdm, num_range, num_rx, num_tx) #[num_chirps_tdm, num_range, num_tx, num_rx]
    data_reorder = np.transpose(temp3, (1,3,2,0)) #[num_range, num_rx, num_tx, num_chirps_tdm]
    
    return data_reorder









def dump_A_cdm(fold_name,cal_session_name,Naz,Nel,Nframes,fwkey):

    foldname= fold_name+cal_session_name+'\\'

    count=0
    Amat= np.zeros((Naz,Nel,16),dtype='complex64')
    
    for i in range(Naz):
        zdata= np.zeros((Nel,16),dtype='complex64')
        for j in range(Nel):
            xdat= np.zeros((Nframes,5,4,4),dtype='complex64')
            for k in range(Nframes):
                xff= np.load(foldname+'Radar_Data_'+str(count)+'_'+str(k)+'.npy')
                
#                if (fwkey=='fw035'):            
#                    xpp= xff.reshape(-1,32,4).swapaxes(2,1).reshape(-1,4,4,8) #range, rx, tx, ramp
#                elif (fwkey=='fw046'): 
#                    xpp= xff.reshape(-1,128,4).swapaxes(2,1).reshape(-1,4,4,32) #range, rx, tx, ramp            
                
                data_reorder= demux_coded_data(xff)  #[num_range, num_rx, num_tx, num_chirps_tdm]
    
                xdat[k,:,:,:]= data_reorder[:,:,:,0]
            
            xdata= np.fft.fft(xdat,axis=0)[0,:,:,:]
            ydata= xdata.swapaxes(2,1).reshape(-1,16)
            en= np.linalg.norm(ydata,axis=1)
            maxinx= np.argmax(en)
            zdata[j,:]= ydata[maxinx,:]
            print(count,)              
            count +=1
        
        if (np.mod(i,2)==0):
            Amat[i,:,:]= zdata        
        elif (np.mod(i,2)==1):
            Amat[i,:,:]= np.flipud(zdata)
    
    # fixing the bore sight cal
    
    calpha= np.exp(-1j*np.angle(Amat[(Naz-1)//2,(Nel-1)//2,:]))
    
    Amatc= calpha[None,None,:]*Amat  
          
    np.save(foldname+cal_session_name+'_A.npy', Amatc)
    np.save(foldname+cal_session_name+'_bscal_A.npy', calpha)
        
    return Amatc