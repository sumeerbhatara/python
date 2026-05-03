# -*- coding: utf-8 -*-
"""
Created on Mon Jul 22 16:37:12 2019

@author: User
"""

import sys
sys.path.append("..")
import numpy as np
from pylibs.sts_class_spest import spest

Nfft= 2048 # No of FFT / fine points
Nsen1= 32 # No of sensors    
Nite= 20 # No of iterations for IAA
dlambda=Tslow
fs= 1/dlambda


faxisn= (np.linspace(0,1,Nfft))*fs
        
spobj16= spest(Nsen1,Nfft,Nite,dlambda) # spectral estimator object creation
spectra_iaa= spobj16.iaa_method_dev4_unshifted(datain)
 
        
    