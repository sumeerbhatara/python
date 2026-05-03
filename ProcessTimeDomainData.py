# -*- coding: utf-8 -*-
"""
Created on Wed Oct 16 10:02:20 2019

@author: Steradian
"""
import numpy as np

def bytedata_to_npy(resR,nsamp,Nrx,Nramp,sfact, dataFormat):
    
    if (dataFormat == 'full'):
        dt = np.dtype(np.float32)
    elif (dataFormat == 'half'):
        dt = np.dtype(np.float16)
    elif (dataFormat == 'compr'):
        dt = np.dtype(np.uint8)
        
    a = np.frombuffer(resR, dtype=dt)
    x2D_temp = a.reshape(nsamp*2,-1,order='F') # 2Xrange, NrxXNramp       
    x2D = (x2D_temp[0::2,:] + 1j*x2D_temp[1::2,:])*sfact # range,NrxXNramp         
    x3D= x2D.reshape(-1,Nrx,Nramp,order='F') # Npts, Nrx, Nramps (Ntx X NrampsperTX)

    return x2D,x3D
    
def Convert_Binary_Recording(starting_count,ntotal,foldname,portx):
    dataFormat = 'half'
    Nsamp = 1024
    Nchan = 16
    Nramp = 247
    
    raw_data_path= foldname+'raw_data\\'
        
    fnamer = 'Radar_Data_'

    fullnamer = raw_data_path+fnamer
      
    if (dataFormat == 'half'):
        spsize = Nsamp*Nchan*Nramp*4
    elif (dataFormat == 'full'):
        spsize = Nsamp*Nchan*Nramp*8
    elif (dataFormat == 'compr'):
        spsize = Nsamp*Nchan*Nramp*2

    if (dataFormat == 'half'):                
        sfact=1/(2048) #2048 for ADC
    else:
        sfact=1/(2048) #1/(2*Nfft) for FFT & 2048 for ADC

    count = starting_count
    
    try:
        while (True):
            try:
                with open(raw_data_path+fnamer+str(count)+'.bin', "rb") as binaryfile :
                    myArr = bytearray(binaryfile.read())
            except:
                with open(raw_data_path+fnamer+str(count)+'.bin', "rb") as binaryfile :
                    myArr = bytearray(binaryfile.read())
            
            xff_uox,xff_uond = bytedata_to_npy(myArr,Nsamp,Nchan,Nramp, sfact, dataFormat)
            np.save(fullnamer+str(i+count)+'.npy',xff_uox)
                
            print('Processed main frame: ',count,' of ',ntotal,': % completed: ',str(np.round((count-starting_count+1)/ntotal*100,2)))
            count+=1
    except:
        print()
        print('>>>>>>>> Converted all frames')
        print()

    return

