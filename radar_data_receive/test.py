# -*- coding: utf-8 -*-
"""
Created on Tue Aug 27 17:23:34 2019

@author: User
"""
import sys

sys.path.append("..")
import numpy as np
import matplotlib.pyplot as plt
from pylibs import sts_beamformer


myweight= np.ones(21)
myweight[0]=0
myweight[-1]

#######################################################
# with window starting
#######################################################

raw_dpath= 'D:\\Users\\Sumeer\\python\\radar_data_receive\\'

json_fname= raw_dpath+'ui_defaults.json'
entry_defaults= sts_beamformer.load_json_setting_with_inputfile(json_fname)

raw_data_path= raw_dpath+'raw_data\\'

fnameR= 'Radar_Data_'
fnameC= 'Camera_Data_'
    
iframe=0
cal_folder=''

Nnonrange= entry_defaults['Nramp']*entry_defaults['Nrx']
    
while (iframe<10):

#    imgc= cv2.imread(raw_data_path+fnameC+str(iframe)+'.bmp') # load image data in bmp
    p2d= np.load(raw_data_path+fnameR+str(iframe)+'.npy') # load radar data
    
    p2ds= np.copy(p2d)

    p3d= p2ds.reshape(-1,Nnonrange//entry_defaults['Nrx'],entry_defaults['Nrx']) # 2d --> 3d, range, rest, Nrx  
    p4d= p3d.swapaxes(2,1).reshape(-1,entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX'])# 4d, range, Nrx, Ntx, NrampsperTX
    
    if (0):
        p4dcalwin= p4d*windop[None,None,None,:]

#    p4dwz= np.pad(p4dcalwin,((0,0),(0,0),(0,0),(0,dzpadlen)),'constant')
#    p4dwz_dffft= np.fft.fftshift(np.fft.fft(p4dwz,axis=3),axes=3)
    print(iframe)
    iframe +=1

dzpadlen= 128-19

p4dcalwin= p4d[29,10,0,:]
p4dwz= np.pad(p4dcalwin,((0,dzpadlen)),'constant')
p4dwz_dffft= np.fft.fftshift(np.fft.fft(p4dwz))
        
mydop_dB20_wwin= 20*np.log10(np.abs(p4dwz_dffft))

#######################################################
# without starting
#######################################################

raw_dpath= 'D:\\STS_Project\\doppler_win_check\\raw_data_wowin\\'

json_fname= raw_dpath+'ui_defaults.json'
entry_defaults= sts_beamformer.load_json_setting_with_inputfile(json_fname)

raw_data_path= raw_dpath+'raw_data\\'

fnameR= 'Radar_Data_'
fnameC= 'Camera_Data_'
    
iframe=0
cal_folder=''

Nnonrange= entry_defaults['Nramp']*entry_defaults['Nrx']
    
while (iframe<10):

#    imgc= cv2.imread(raw_data_path+fnameC+str(iframe)+'.bmp') # load image data in bmp
    p2d= np.load(raw_data_path+fnameR+str(iframe)+'.npy') # load radar data
    
    p2ds= np.copy(p2d)

    p3d= p2ds.reshape(-1,Nnonrange//entry_defaults['Nrx'],entry_defaults['Nrx']) # 2d --> 3d, range, rest, Nrx  
    p4d= p3d.swapaxes(2,1).reshape(-1,entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX'])# 4d, range, Nrx, Ntx, NrampsperTX
    

#    p4dwz= np.pad(p4dcalwin,((0,0),(0,0),(0,0),(0,dzpadlen)),'constant')
#    p4dwz_dffft= np.fft.fftshift(np.fft.fft(p4dwz,axis=3),axes=3)
    print(iframe)
    iframe +=1

dzpadlen= 128-19

p4dcalwin= p4d[29,10,0,:]
p4dwz= np.pad(p4dcalwin*np.hanning(21)[1:-1],((0,dzpadlen)),'constant')
p4dwz_wowin= np.pad(p4dcalwin,((0,dzpadlen)),'constant')
p4dwz_dffft= np.fft.fftshift(np.fft.fft(p4dwz))
p4dwz_wowin_dffft= np.fft.fftshift(np.fft.fft(p4dwz_wowin))

mydop_dB20_nowin= 20*np.log10(np.abs(p4dwz_dffft))
mydop_dB20_nowin_tmp= 20*np.log10(np.abs(p4dwz_wowin_dffft))

p4dcalwin= p4d[29,10,0,:]
p4dwz= np.pad(p4dcalwin*np.hanning(19),((0,dzpadlen)),'constant')
p4dwz_dffft= np.fft.fftshift(np.fft.fft(p4dwz))

mydop_dB20_nowin19= 20*np.log10(np.abs(p4dwz_dffft))



plt.plot(mydop_dB20_wwin,'-r',lw=3)
plt.plot(mydop_dB20_nowin,'-g',lw=3,alpha=0.5)
plt.plot(mydop_dB20_nowin_tmp,'-k',lw=3,alpha=0.5)
#plt.plot(mydop_dB20_nowin19,'-k',lw=3,alpha=0.5)
plt.grid(True)

