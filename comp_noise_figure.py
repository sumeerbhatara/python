# -*- coding: utf-8 -*-
"""
Created on Mon Nov 11 14:30:30 2019

@author: User
"""

import sys

sys.path.append("..")

import numpy as np
import matplotlib.pyplot as plt

def load_json_setting_with_inputfile(fname):

    f = open(fname,'r')
    data= f.read()
    f.close()
    
    entry_defaults= eval(data)

    return entry_defaults

##############################################################
# User setting
##############################################################

#fpath= 'D:\\PythonUI\\1111\\datalog\\SRIR256_1p7\\'
fpath= 'D:\\git_projects\\ui\\datalog\\SRIR256_1p7\\'
#foldname= ['Mon_Nov_11_15_55_57_2019_cw_cold\\','Mon_Nov_11_15_59_06_2019_cw_hot\\']
#foldname=['Mon_Nov_11_16_05_54_2019_9_cw_cold\\', 'Mon_Nov_11_16_03_29_2019_9_cw_hot\\']
#foldname=['Mon_Nov_11_16_09_10_2019_11_cw_cold\\', 'Mon_Nov_11_16_11_14_2019_11_cw_hot\\']
#foldname=['Mon_Nov_11_16_22_45_2019_10_cw_cold\\', 'Mon_Nov_11_16_20_44_2019_10_cw_hot\\']
#foldname=['Mon_Nov_11_17_49_02_2019_76_RX10_cw_cold\\', 'Mon_Nov_11_17_31_47_2019_76_RX10_cw_hot\\']
#foldname=['Tue_Nov_12_11_32_57_2019_76_RX10_cw_cold\\', 'Tue_Nov_12_11_24_53_2019_76_RX10_cw_hot\\', 'Tue_Nov_12_11_51_46_2019_76_ADC_floor\\']
#foldname= ['Mon_Nov_11_12_52_05_2019_cold\\','Mon_Nov_11_12_56_24_2019_hot\\']
foldname=['Thu_Nov_14_10_36_49_2019\\']
##############################################################
##############################################################
##############################################################
##############################################################
##############################################################
##############################################################
##############################################################
##############################################################
##############################################################
##############################################################
##############################################################
##############################################################

Ncases= len(foldname)

mylegend= [x.split('\\')[0].split('_')[-1] for x in foldname]

json_fname= fpath+foldname[0]+'ui_defaults.json'
entry_defaults= load_json_setting_with_inputfile(json_fname)

Rbinaxis= np.arange(2*entry_defaults['Nsamp'])-entry_defaults['Nsamp']
Ntxsel= len(entry_defaults['txsel'])
Nrxsel= len(entry_defaults['rxsel'])

ch_floor= np.zeros((Ncases,2*entry_defaults['Nsamp']),dtype='float32')

for i in range(Ncases):
    data_acc= np.zeros(2*entry_defaults['Nsamp'],dtype='float32')
    for iframe in range(entry_defaults['Nframes']):
        data= np.load(fpath+foldname[i]+'raw_data\\Radar_Data_Sel_fd_'+str(iframe)+'.npy') # samples, RX, TX, Ramps/TX)
        data_acc= data_acc + np.mean(np.abs(data)**2,axis=(1,2,3)).astype('float32')
    data_mean_across_frames= data_acc/entry_defaults['Nframes']
    ch_floor[i,:]= data_mean_across_frames

ch_floor_ffts= np.fft.fftshift(ch_floor,axes=1)

ch_floor_ffts_dBm= 10*np.log10(ch_floor_ffts)+10

plt.figure(1)
plt.plot(Rbinaxis,ch_floor_ffts_dBm.T)
plt.legend(mylegend)
plt.axis([-entry_defaults['Nsamp'],+entry_defaults['Nsamp'],-110,-30])
plt.grid(True)
plt.show()
