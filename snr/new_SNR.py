# -*- coding: utf-8 -*-
"""
Created on Wed Nov 13 18:03:44 2019

@author: User
"""
import sys

#sys.path.append("..")

import numpy as np
import matplotlib.pyplot as plt
#from pylibs import sts_beamformer
import pandas as pd
from scipy.signal import argrelextrema
from skimage.morphology import extrema
import os

def load_json_setting_with_inputfile(fname):

    f = open(fname,'r')
    data= f.read()
    f.close()
    
    entry_defaults= eval(data)

    return entry_defaults


def get_2d_spurs_from_float_image(fimage,vth,Spur_SNR):

    nimage= np.round(fimage).astype('int') # convert float image to integer
        
    NPint= np.round(vth).astype('int')
    
    nimage[nimage<NPint]= NPint
    nimage= nimage-NPint
    
    h_maxima = extrema.h_maxima(nimage,Spur_SNR)
    loc=np.where(h_maxima>0)    
    myspurlist= set(map(lambda x, y:(x,y), loc[0], loc[1]))

    return myspurlist,nimage


def Check_SNR_Range_Spurs(foldname):
    
    plt.close('all')

    Spur_SNR= 10
    signal_span= 2 # mean 2Xsignal_span+1 bins around refbin are averaged for power
    plot_starting_no= 193085032
    
    json_fname= foldname+'ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)
        
    Nframes = entry_defaults['Nframes']
    Nnonrange= entry_defaults['Nramp']*entry_defaults['Nrx']
    dwin= np.hanning(entry_defaults['NrampperTX']).astype('float32')/entry_defaults['NrampperTX']

    try:                
        data = np.load(foldname+'\\raw_data\\Radar_data_'+str(0)+'.npy')        
        Psig= np.zeros((Nframes,entry_defaults['Ntx']*entry_defaults['Nrx']),dtype='float32')
    except:
        data = np.load(foldname+'\\raw_data\\Radar_data_Sel_fd_'+str(0)+'.npy')
        Psig= np.zeros((Nframes,np.prod(data.shape[1:3])),dtype='float32')        
        
    Pnfl= np.zeros(Nframes,dtype='float32')
    
    Doppler_SNR_factor= 10*np.log10(entry_defaults['NrampperTX'])
        
    for i in range(Nframes):

        print('Loading Data ',i, ' of ', Nframes)

        try:                
            data = np.load(foldname+'\\raw_data\\Radar_data_'+str(i)+'.npy')
            p3d= data.reshape(-1,Nnonrange//entry_defaults['Nrx'],entry_defaults['Nrx']) # 2d --> 3d, range, rest, Nrx  
            p4d= p3d.swapaxes(2,1).reshape(-1,entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX'])# 4d, range, Nrx, Ntx, NrampsperTX 
            data_type=0
        except:
            p4d = np.load(foldname+'\\raw_data\\Radar_data_Sel_fd_'+str(i)+'.npy')[0:entry_defaults['Nsamp'],:,:,:]
            data_type=1
            
        data_dfft= np.fft.fft(p4d*dwin[None,None,None,:],axis=3)

        if (i==0):
            if (data_type==0):
                RangeSpectrum= np.zeros(data.shape[0],dtype='float32')
            elif(data_type==1):
                RangeSpectrum= np.zeros(p4d.shape[0],dtype='float32')                
        else:
            RangeSpectrum= RangeSpectrum+np.mean(np.abs(data_dfft[:,:,:,0])**2,axis=(1,2))
        
        sig_slice= data_dfft[entry_defaults['refbin']-signal_span:entry_defaults['refbin']+signal_span+1,:,:,0]
        noi_slice= data_dfft[-50:,:,:,:]
        
        Psig[i,:]= np.sum(np.abs(sig_slice)**2,axis=0).flatten(order='F')
        Pnfl[i]= np.median(np.abs(noi_slice)**2)

        fimage= 10*np.log10(np.mean(np.abs(data_dfft)**2,axis=(1,2)))+10
        fimages= np.fft.fftshift(fimage,axes=1)
        vth= 10*np.log10(Pnfl[i])+10
        
        if (i==0):
            myspurlist,nimage= get_2d_spurs_from_float_image(fimages,vth,Spur_SNR)
        else:
            spurset,nimage= get_2d_spurs_from_float_image(fimages,vth,Spur_SNR)
            myspurlist.intersection(spurset)
                
    ##################################################
    #    SNR calculations:
    ##################################################

    Psig_dBm= 10*np.log10(np.median(Psig,axis=0))+10
    Pnoi_dBm= 10*np.log10(np.median(Pnfl))+10

    MAXsig= np.amax(Psig_dBm)
    SNRframe= MAXsig-Pnoi_dBm
    SNRramp= SNRframe-Doppler_SNR_factor
    
    ##################################################
    #    Spurs Calculations:
    ##################################################

    RangeSpectrum_dBm= 10*np.log10(RangeSpectrum/Nframes)+10
        
    inx= argrelextrema(RangeSpectrum_dBm,comparator=np.greater)[0]
    inxf= np.where(RangeSpectrum_dBm[inx]>(Pnoi_dBm+Spur_SNR))
    inxfinal= inx[inxf]
    
    Range_spurs_snr_data= np.vstack((inxfinal,RangeSpectrum_dBm[inxfinal]-Pnoi_dBm)).T
    
    np.savetxt(foldname+'cal\\SNR_Range_Spurs.txt',Range_spurs_snr_data,fmt='%d %6.2f')
    
    ##################################################
    # Plotting Range Spurs:
    ##################################################
    
    fig1= plt.figure(plot_starting_no,figsize=(16,9))
    plt.plot(RangeSpectrum_dBm,'-m',lw=2)
    plt.title('Max Signal Level: '+str(MAXsig.round(1))+'dBm , Noise Floor: '+str(Pnoi_dBm.round(1))+'dBm , SNR: Frame= '+str((SNRframe).round(1))+'dBc'+': SNR: Ramp= '+str((SNRramp).round(1))+'dBc' )
    for i in range(inxfinal.size):
        plt.text(inxfinal[i],RangeSpectrum_dBm[inxfinal[i]],str(inxfinal[i]))
        plt.axvline(inxfinal[i],alpha=0.3)
    plt.axhline(Pnoi_dBm,lw=3,color='y')
    plt.axvline(entry_defaults['refbin'],lw=3,color='g')
    plt.axhline(RangeSpectrum_dBm[entry_defaults['refbin']],lw=3,color='y')
    plt.grid(True)    
    plt.xlabel('Range Index')
    plt.ylabel('dBm')
    
    fig1.savefig(foldname+'cal\\SNR_Range_Spurs.png',dpi=200)
    plt.show(block=False)

    ##################################################
    # Plotting Range Doppler:
    ##################################################

    myspurlistnd= np.array(list(myspurlist))

    fig2= plt.figure(plot_starting_no+1,figsize=(16,9))

    plt.subplot(2,1,1)
    plt.plot(RangeSpectrum_dBm)
    plt.axis([0,RangeSpectrum_dBm.size,np.amin(RangeSpectrum_dBm),np.amax(RangeSpectrum_dBm)])
    plt.grid(True)
    plt.subplot(2,1,2)
    plt.imshow(nimage.T,vmin=Spur_SNR,vmax=Spur_SNR+20,cmap='gist_heat_r',aspect='auto')
    plt.plot(myspurlistnd[:,0],myspurlistnd[:,1],'gs',ms=14,markerfacecolor='None')        
    plt.grid(True)

    fig2.savefig(foldname+'cal\\Range_Doppler_Image.png',dpi=200)
    plt.show(block=False)
                
    return Psig,Pnfl,Doppler_SNR_factor,RangeSpectrum,myspurlistnd,myspurlist,fimages,nimage




################################################################################
# Main
################################################################################
#foldname= 'D:\\SNR_Stability_IP94_without_radome_diff_fc\\SNR_Stability_80_IP94\\'
foldname= 'D:\\git_projects\\ui\\dist\\datalog\\SRIR256_1p7\\Thu_Nov_14_14_40_07_2019_CR\\'

pMasterxls= '.\\mytest.xlsx'
################################################################################

Psig,Pnfl,Doppler_SNR_factor,RangeSpectrum,myspurlistnd,myspurlist,fimages,nimage= Check_SNR_Range_Spurs(foldname)

rd_spurs= np.hstack((myspurlistnd,nimage[(myspurlistnd[:,0],myspurlistnd[:,1])][:,None]))
print()
print('range','doppler','SNR')
print(rd_spurs)


Psig_dBm= 10*np.log10(np.median(Psig,axis=0))+10
Pnoi_dBm= 10*np.log10(np.median(Pnfl))+10
    
dataset= pd.DataFrame(Psig_dBm, columns = ['Channel Power (dBm)'])

with pd.ExcelWriter(pMasterxls, mode='a',engine="openpyxl") as writer:
    dataset.to_excel(writer, sheet_name='SigChan', index=True)

MAXsig= np.amax(Psig_dBm)
SNRframe= MAXsig-Pnoi_dBm
SNRramp= SNRframe-Doppler_SNR_factor

snrstats= np.array([MAXsig,Pnoi_dBm,SNRframe,SNRramp])

dataset= pd.DataFrame(snrstats[None,:], columns = ['MAX signal (dBm)','Noise floor (dBm)','Frame SNR (dBm)','Ramp SNR'])
with pd.ExcelWriter(pMasterxls, mode='a',engine="openpyxl") as writer:
    dataset.to_excel(writer, sheet_name='SNRsummary', index=False)

