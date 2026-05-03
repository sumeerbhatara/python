# -*- coding: utf-8 -*-
"""
Created on Wed Sep 25 18:09:00 2019

@author: ravi
"""

import numpy as np

from matplotlib import pyplot as plt

plt.close('all')

#data = np.loadtxt('C:\\Users\\stsuser\\Desktop\\Ravi\\New_4414\\dfe0_dump.txt',delimiter=',',skiprows=0,dtype=np.int16)

#plt.plot(20*np.log10(np.abs(rfft_data_2d_T[:,0:28])))
plt.figure()
count=1
for fname in ('dfe0_dump.txt', 'dfe1_dump.txt', 'dfe2_dump.txt', 'dfe3_dump.txt'):
    data = np.loadtxt(fname , delimiter=',',skiprows=0, dtype=np.int16)
    di=data[0::2]
    dq=data[1::2]
    
    di = di.copy(order='C')
    dq = dq.copy(order='C')
    
    di_float16 = np.frombuffer(di,dtype=np.float16)
    dq_float16 = np.frombuffer(dq,dtype=np.float16)
    
    d = di + (1j*dq)
    
    
    d_float16 = di_float16 + (1j*dq_float16)
    
    num_chirps = 16 
    num_samples = 2048
    
    rfft_data_2d = d_float16.reshape(num_chirps, num_samples)
    
   
    rfft_data_2d_T =  rfft_data_2d.T
    plt.subplot(2,2,count)    
    plt.plot(20*np.log10(np.abs(rfft_data_2d_T[:,0:28])))
    plt.title('channel 0')
   
#    anarr = plt.subplot(2,2,count)
#    anarr[0,0]= plt.plot(20*np.log10(np.abs(rfft_data_2d_T[:,0:28])))
#    anarr[0,0] = plt.title('channel 0')
#    anarr[0,1] = plt.plot(20*np.log10(np.abs(rfft_data_2d_T[:,0:28])))
#    anarr[0,1] = plt.title('channel 1')
#    anarr[1,0] = plt.plot(20*np.log10(np.abs(rfft_data_2d_T[:,0:28])))
#    anarr[1,0] = plt.title('channel 2')
#    anarr[1,1] = plt.plot(20*np.log10(np.abs(rfft_data_2d_T[:,0:28])))
#    anarr[1,1] = plt.title('channel 3')
#    plt.show()
    #plt.plot(num_chirps, num_samples, label='First Line')
#    plt.plot(x2, y2, label='Second Line')
    plt.legend()
    count+=1

