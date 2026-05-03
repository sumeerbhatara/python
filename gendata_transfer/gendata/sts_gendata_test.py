# -*- coding: utf-8 -*-
"""
Created on Thu Sep 26 20:03:56 2019

@author: User
"""

import sys
sys.path.append("..")
import numpy as np
import matplotlib.pyplot as plt
import os

from pylibs.sts_gendata_lite import sts_gendata_obj
from pylibs import sts_beamformer
from pylibs import sts_vector

############################################
# SNR: -7, -2, 3, 8, 13
# distances: 5,  15, 25, 35 --> non 0 Doppler
# distances: 10, 20, 30, 40 --> 0 Doppler
# 40m is bore sight target (ref)
# angles: non 0 Doppler: -20, 10, 30, 45
# angles: 0 Doppler: 10, -25, -30, -40
# doppler: non 0 Doppler: -5*sqrt(3), 4*sqrt(2), 5*e, -3*pi
############################################
# SNR cases:
############################################
# -7  Sat_Apr_25_17_19_31_2020 (20) done
# -2  Sat_Apr_25_21_54_21_2020 (25) done
# +3  Sat_Apr_25_22_59_33_2020 (30) done
# +8  Sun_Apr_26_07_38_20_2020 (35) done
# +13 Sun_Apr_26_08_49_02_2020 (40) done
# +18 Sun_Apr_26_09_57_40_2020 (45) done
# +23 Sun_Apr_26_11_08_46_2020 (50) done 

def gen_snr_test_cases():
    
#    Rloc= np.array([5,10,15,20,25,30,35,40])
#    AzAn= np.array([-20,25,-10,30,-20,40,10,0])
#    Dopl= np.array([-5*np.sqrt(3),0.65,4*np.sqrt(2),0,5*np.exp(1),0,-3*np.pi,0])
    Rloc = np.array([1,2,3,4])
    AzAn= np.array([-20,0,-10,30])
    Dopl= np.array([-1.4,0.9,0.5,0])
    
    AzAnD= np.deg2rad(AzAn)
    
    x= np.sin(AzAnD)*Rloc
    y= np.array([0,0,0,0])
    z= np.cos(AzAnD)*Rloc
    
    TLoc= np.vstack((x,y,z)).T
    TDop= TLoc*0
    
    TDop[:,2]= Dopl
         
    return TLoc,TDop


def gen_zig_zag_azimuth():

    iframe= np.arange(256)
    
    x= 4.0*np.sin(2*np.pi/8*(iframe/4))
    z= 40-(iframe/8.5333)
    
    
    P= np.zeros((256,3))
    
    P[:,0]= x
    P[:,1]= -1.2
    P[:,2]= z
    
    Prot= sts_vector.rotate_around_vector(np.array([0,1,0]),-20,P)

    return Prot


def create_ula(data,entry_defaults):
    
    irx_reorder= np.tile(np.flipud(np.arange(4)),4)+np.repeat(np.arange(4),4)*4
    
    if (entry_defaults['pFWSelection']=='SRIR256_1p7'):
        tx_order= np.array([0,2,4,5,6,7,8,9,10,11,12])
        Nsen1= 44 # No of sensors
        Nsen2= 74 # No of sensors
    elif (entry_defaults['pFWSelection']=='SRIR144'):
        tx_order= np.array([6,5,4,3,2,1,0])
        Nsen1= 28 # No of sensors
        Nsen2= 42 # No of sensors
    else:
        print('Demo not suported for '+entry_defaults['pFWSelection']+'\n')
        return

    psenula= data[:,irx_reorder,:][:,:,tx_order]
    
    if (entry_defaults['pFWSelection']=='SRIR256_1p7'):        
        ula2= np.transpose(psenula[:,4:8,:],(0,2,1)).reshape(2,-1) 
        ula1= np.transpose(psenula[:,12:,:],(0,2,1)).reshape(2,-1) 
        ulax= np.hstack((ula1,ula2[:,-30:]))

    return ulax,Nsen1,Nsen2

plt.close('all')
###################################################
# Input settings
###################################################

TLoc,TDop= gen_snr_test_cases()

foldname='.\\'
json_fname= foldname+'config_256.json'
entry_defaults= sts_beamformer.load_json_setting_with_inputfile(json_fname)

#entry_defaults['TxSelSeq']=np.array([11,11,11,11,11,11,11,11,11,11,11,11,11,12,9,15,8,7,6,5,4,3,2,1,0])
entry_defaults['TxSelSeq'] = np.tile(np.array([0,1,2,3]),64)

myparams={}

myparams['ApplyMeasPattern']=0
#myparams['fpath']= '..\\datalog\\gen_data\\'
myparams['fpath']= '..\\datalog\\gen_data\\'

myparams['Ntxfw']= 256 # No of frames or MC runs

myparams['txdophalf']= np.array([0,13])
myparams['txaoahalf']= np.array([12,25])

###################################################
# User can change section Start
###################################################

myparams['Nframes']= 5#1024 # No of frames or MC runs
myparams['Tframe']= 0.1 # Time per Frame

myparams['AntRot']= 0 # Rotation around x axis in degrees


myparams['fc']= 79e9 # Carrier frequency
#myparams['BW']= 1800e6 # BW
myparams['BW']= 1800e6 #250e6 # BW

###################################################
# User can change section End
###################################################


myparams['Npts']= 128 # No of points
myparams['Nskip']= 0 # No of initial skips points in range
myparams['fs']= 40e6 # ADC fs
myparams['Nramp2ramp']= 5200 # No of fs cycles for ramp to ramp
myparams['IQMMm']= -0.1 # dB20
myparams['IQMMp']= -1 # degree
myparams['Txfft']= 64 # degree
myparams['Dopfft']= 32 # degree
myparams['CNF']= 14 # degree
myparams['GBB']= 44 # degree

###################################################
# User can change section Start
###################################################

#myparams['LocInit']= np.array([[-8,0,305],[+6,0,2.63]])
#myparams['LocInit']= np.array([[-6,-1.2,40],[+5,0.8,5]])
#myparams['LocInit']= np.array([[-10,0,40],[+15,1,25],[+5,-1,15]])

myparams['LocInit']= np.copy(TLoc)

# SNR

#myparams['SNR']= np.array([-12,-12,-12])
myparams['SNR']= np.zeros(4) - 7 + 5 + 5 + 5 + 5 + 5 + 5# --> Sat_Apr_25_12_10_42_2020

###################################################
# User can change section End
###################################################


#myparams['Nrx']= 4 # No of RX elements
#myparams['Ntx']= 11 # No of RX elements

#myparams['dtx']= 8e-3 # TX element spacing
#myparams['drx']= 2e-3 # RX element spacing

myparams['txsworder']= np.array([0,2,3,4,5,6,7,8,9,10,11,10,9,8,7,6,5,4,3,2,0,12,15]) # TX sequencing
myparams['rxsworder']= np.array([7,6,5,4, 11,10,9,8, 12,13,14,15, 3,2,1,0]) # RX seqencing
myparams['NrampsperTX']= 1
myparams['NoofRamps1TX']= np.diff(myparams['txdophalf'])[0]*myparams['NrampsperTX']
myparams['NoofRamps1TXwOSR']= 256

myparams['pFWSelection']= 'SRIR256_1p7'

myparams['NtargetPerRangeList']= np.array([1,1,1]) # No of targets per range bin
myparams['RangeList']= np.array([20,30,35]) # List of ranges. RangeList[k] has NtargetPerRangeList[k] targets
myparams['MaxDeviation']= np.array([10,0,2]) # the x,y variation - actual number will be slightly diferent since range gets normalized.
myparams['MaxAngleDeviation']= np.array([-5,8,13]) # the x,y variation - actual number will be slightly diferent since range gets normalized.
myparams['StartingAngle']= np.array([10,0,-8]) # the x,y variation - actual number will be slightly diferent since range gets normalized.

Azmax,Elmax,AzCstep,ElCstep,AzFstep,ElFstep,en_plot= 65,15,1,1,1,1,0

gdatobj= sts_gendata_obj(myparams,entry_defaults)

myparams['MeanVelPerRange']= np.array([15.0,-1.5,-6.25])*gdatobj.dbinmpsnew # target in the same range bin gets small perturbations around this after AoA is removedmyparams['MaxVelSpread']= np.array([0.57,0.68,0.48])
myparams['MaxVelSpread']= np.array([2.3*gdatobj.dbinmpsnew,2.5*gdatobj.dbinmpsnew,2.2*gdatobj.dbinmpsnew])


#myparams['LocInit']= np.array([[-3,0,40],[+2,0,10]])

accel= 2*30/((myparams['Nframes']-1)*myparams['Tframe'])**2
#accel= 0.93

accel3d= np.zeros((2,3))
accel3d[0,-1]= -accel
accel3d[1,-1]= accel

gdatobj.Lobj= myparams['LocInit']

vz=  35/(255*0.1)
vx=  6/(255*0.1)
vz2= 35/(255*0.1)

gdatobj.Lvel= np.array([[vx,0,-vz],[0,0,vz2],[0,0,vz2]])*0

gdatobj.Lvel= np.copy(TDop)

Prot= gen_zig_zag_azimuth()

myloc= []

for iframe in range(0,myparams['Nframes'],1):
    
    tframe= gdatobj.modify_objects(iframe)

    if (0):
        gdatobj.Lvel= accel3d*tframe
        gdatobj.Lobj= myparams['LocInit']+0.5*accel3d*tframe**2

    if (0):
#        gdatobj.Lvel= accel3d*tframe
        gdatobj.Lobj= myparams['LocInit']+gdatobj.Lvel*tframe
        #gdatobj.Lobj[0,:]= Prot[iframe,:]
#        gdatobj.Lobj[1,1]= +0.8-0.5*np.cos(2*np.pi/8*(iframe/4))
#        gdatobj.Lobj[0,1]= -1.2-0.6*np.sin(2*np.pi/8*(iframe/4))

    if (1):
#        gdatobj.Lvel= accel3d*tframe
        gdatobj.Lobj= myparams['LocInit']+gdatobj.Lvel*tframe
        #gdatobj.Lobj[0,:]= Prot[iframe,:]
#        gdatobj.Lobj[1,1]= +0.8-0.5*np.cos(2*np.pi/8*(iframe/4))
#        gdatobj.Lobj[0,1]= -1.2-0.6*np.sin(2*np.pi/8*(iframe/4))

    myloc.append(gdatobj.Lobj)

    
#    gdatobj.get_projected_doppler()
       
    data= gdatobj.get_frame_data(iframe,tframe)

    print(iframe+1, ' of ',myparams['Nframes'])


if not os.path.exists(gdatobj.fpath+'\\gt\\'):
    os.makedirs(gdatobj.fpath+'\\gt\\')
    
            
np.save(gdatobj.fpath+'\\gt\\myloc.npy',np.array(myloc))
        
for i in [0,128,255]:
    iframe=i
    data= np.load(gdatobj.fpath+'\\raw_data\\Radar_Data_'+str(iframe)+'.npy')
    plt.plot(10*np.log10(np.mean(np.abs(data)**2,axis=1))+10)
    plt.grid(True)


