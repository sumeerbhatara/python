# -*- coding: utf-8 -*-
"""
Created on Tue Aug 20 11:36:03 2019

@author: User
"""

import sys

sys.path.append("..")

import numpy as np
import matplotlib.pyplot as plt
import cv2 as cv
from scipy.signal import argrelextrema
from pylibs import sts_beamformer


def binshift_related(foldname,dict_parametric):
        
    json_fname= foldname+'ui_defaults.json'
    entry_defaults= sts_beamformer.load_json_setting_with_inputfile(json_fname)

    data = np.load(foldname+'\\cal\\bin_shift_max.npy')

    dict_parametric['BinShiftMax']= data[0]
    
    return

def compute_range_related(foldname,dict_parametric):
        
    json_fname= foldname+'ui_defaults.json'
    entry_defaults= sts_beamformer.load_json_setting_with_inputfile(json_fname)
        
    Nframes = entry_defaults['Nframes']
        
    datasliced= np.zeros((Nframes,entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX']),dtype='complex64')
    
    Nnonrange= entry_defaults['Nramp']*entry_defaults['Nrx']
            
    for i in range(1):
        data = np.load(foldname+'\\raw_data\\Radar_data_'+str(i)+'.npy')
        p3d= data.reshape(-1,Nnonrange//entry_defaults['Nrx'],entry_defaults['Nrx']) # 2d --> 3d, range, rest, Nrx  
        p4d= p3d.swapaxes(2,1).reshape(-1,entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX'])# 4d, range, Nrx, Ntx, NrampsperTX        
        datasliced[i,:,:,:]= p4d[entry_defaults['refbin'],:,:,:]
        print('Loading Data ',i, ' of ', Nframes)

# above code needs modification
# [range, Nrx, Ntx, NrampsperTX] --> convert complex to abs**2
# mean across axis=3
# search for max along axis=0: refbin-2:refbin+3
# log the peak index for each frame , Nrx, Ntx
# save into integer array
# BinSpreadMinMax= Max-Min
# BinSpreadMinMax50p = median       
            
    dict_parametric['BinSpreadMinMax']= 10
    
    return

        