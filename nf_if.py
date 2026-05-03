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
fpath= 'D:\\sts\\Radar_UI\\0.97\\datalog\\SRIR256_1p7\\'
#foldname=['Wed_Nov_13_2019_81_G2_hot\\', 'Wed_Nov_13_2019_81_G2_cold\\', 'Tue_Nov_12_11_51_46_2019_76_ADC_floor\\']
foldname=['Thu_Jan_9_17_52_34_2020_hot\\','Thu_Jan_9_17_55_40_2020_cold\\', 'Wed_Jan_8_18_28_34_2020_adc_floor\\']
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
hot_cal = ch_floor_ffts[0,:] - ch_floor_ffts[2,:]
#hot_cal = ch_floor_ffts[0,:]
cold_cal = ch_floor_ffts[1,:] - ch_floor_ffts[2,:]
#cold_cal = ch_floor_ffts[1,:]
Y = (hot_cal/cold_cal) - 1
Y[np.where(Y<0)] = 0.1
NF = 10*np.log10(10**(1.29)/(Y)) - 3.5
plt.figure(1)
plt.plot(Rbinaxis,ch_floor_ffts_dBm.T)
plt.legend(mylegend)
plt.axis([-entry_defaults['Nsamp'],+entry_defaults['Nsamp'],-90,-70])
plt.grid(True)
plt.show()

plt.figure(2)
plt.plot(Rbinaxis,NF)
plt.legend(['Noise figure'])
plt.grid(True)
plt.show()


