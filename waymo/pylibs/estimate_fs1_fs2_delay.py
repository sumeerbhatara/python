# -*- coding: utf-8 -*-
"""
Created on Thu Jan  3 08:04:50 2019

@author: apuap
"""

import numpy as np
from scipy import interpolate

def zcal_fs1_fs2(Ts1,Ts2,Nramp,Ncount):
    
    ###############################################
    # Set the 2 rates
    ###############################################
    
#    Ts1= 129.5e-6	
#    Ts2= 137.7222222e-6
    
    ###############################################
    # Set the 2 rates
    ###############################################
    
#    Nramp= 8
    
    Tchirp_accum= np.cumsum(np.append(np.ones(Nramp)*Ts1,np.ones(Nramp)*Ts2))
    
#    Ncount= 100000
    
    fdlist= np.zeros(2*Ncount)
    lut = np.zeros(2*Ncount,dtype='complex64')
        
    for i in range(-Ncount,Ncount,1):
    
        fd= i*1.0 # 1Hz steps
    
        f= np.exp(1j*2*np.pi*fd*Tchirp_accum)
        
        f1sp= np.fft.fft(f[0:8]*np.hamming(Nramp))
        f2sp= np.fft.fft(f[8: ]*np.hamming(Nramp))
        
        i1max= np.argmax(np.abs(f1sp))
        i2max= np.argmax(np.abs(f2sp))
        
        zactual= f2sp[i2max].conj()*f1sp[i1max]
             
        fdlist[i]= fd    
        lut[i]= np.exp(1j*np.angle(zactual))
    
    fzcalc = interpolate.interp1d(fdlist,lut,kind='nearest',bounds_error=False,fill_value=1)

    return fzcalc,fdlist,lut
