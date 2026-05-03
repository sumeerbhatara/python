# -*- coding: utf-8 -*-
"""
Created on Sun Jan 21 19:15:45 2018

@author: Apu
"""
import sys

sys.path.append("..")

import numpy as np
from pylibs import sts_spectral_estimation as sts_spectral_estimation
from scipy import stats
from pylibs import sts_vector
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from scipy import interpolate
from pylibs.sts_class_spest import spest
#from pylibs import sts_omp_module as sts_omp
from pylibs.sts_class_serial_data import get_data_tcp
import cv2 as cv
from scipy.signal import argrelextrema
from pylibs import sts_matplotlib
#import json
import re
import os
import pandas as pd
from pylibs import sts_master_data
from skimage.morphology import extrema

#from pylibs import sts_omp_module as sts_omp

def sts_get_minimal_sensors(FW_key):

    if (FW_key== 'SRIR256_1p7'):    
        txlist= np.array([0,2,4,5,6,7,8,9,10,11,12]) # az list
        rxlist1= np.array([15,14,13,12])
        rxlist2= np.array([7,6,5,4])
        
        Nrx= 16
        
        ########################################
        # creating relevant maximum az array
        ########################################
        
        mimoaz1= np.zeros(0,dtype='int')
        mimoaz2= np.zeros(0,dtype='int')
        
        for p in txlist:
            mimo1= p*Nrx+rxlist1
            mimo2= p*Nrx+rxlist2
            mimoaz1= np.hstack((mimoaz1,mimo1))
            mimoaz2= np.hstack((mimoaz2,mimo2))
        
        mimo_list_az= np.hstack((mimoaz1,mimoaz2[-30:])) # total az array
        
        ########################################
        # creating relevant maximum tilted array
        ########################################
        
        txlist= np.array([3,1,0]) # az list
        rxlist1= np.array([11,10,9,8])
        rxlist2= np.array([3,2,1,0])
        
        mimoel1= np.zeros(0,dtype='int')
        mimoel2= np.zeros(0,dtype='int')
        
        for p in txlist:
            mimo1= p*Nrx+rxlist1
            mimo2= p*Nrx+rxlist2
            mimoel1= np.hstack((mimoel1,mimo1))
            mimoel2= np.hstack((mimoel2,mimo2))
        
        ########################################
        # complete list
        ########################################
        
        array_index_full= np.hstack((mimo_list_az,mimoel1,mimoel2))
        array_index_partial= np.hstack((mimo_list_az,mimoel1))

    elif (FW_key== 'SRIR144'):
        txlist= np.array([0,1,2,3,4,5,6]) # az list
        rxlist1= np.array([8,9,10,11])
        rxlist2= np.array([4,5,6,7])
        
        Nrx= 16
        
        ########################################
        # creating relevant maximum az array
        ########################################
        
        mimoaz1= np.zeros(0,dtype='int')
        mimoaz2= np.zeros(0,dtype='int')
        
        for p in txlist:
            mimo1= p*Nrx+rxlist1
            mimo2= p*Nrx+rxlist2
            mimoaz1= np.hstack((mimoaz1,mimo1))
            mimoaz2= np.hstack((mimoaz2,mimo2))
        
        mimo_list_az= np.hstack((mimoaz1,mimoaz2[-14:])) # total az array
        
        ########################################
        # creating relevant maximum tilted array
        ########################################
        
        txlist= np.array([6,7,8]) # az list
        rxlist1= np.array([0,1,2,3])
        rxlist2= np.array([0,1,2,3])
        
        mimoel1= np.zeros(0,dtype='int')
        mimoel2= np.zeros(0,dtype='int')
        
        for p in txlist:
            mimo1= p*Nrx+rxlist1
            mimo2= p*Nrx+rxlist2
            mimoel1= np.hstack((mimoel1,mimo1))
            mimoel2= np.hstack((mimoel2,mimo2))
        
        ########################################
        # complete list
        ########################################
        
        array_index_full= np.hstack((mimo_list_az,mimoel1,mimoel2))
        array_index_partial= np.hstack((mimo_list_az,mimoel1))
        
    return array_index_full,array_index_partial


#def sts_pomp_wrapper_ui_use(A,b,residual_threshold,MaxPOMPIters):
#    
#    mu, G = sts_omp.mutual_coherence(A)
#    phi_max = 1/2*1/2*np.arccos(mu)*np.ones(A.shape[1])
#
#    xhat, xhat_all, resall = sts_omp.POMP(A, b, num_iters=MaxPOMPIters, phi_max=phi_max, tol=1e-20)
#    
#    print(resall)
#
#    ii = 0
#    for ii in range(1, resall.shape[0], 1):
#        change = (resall[ii-1] - resall[ii])/(resall[ii] + 1e-30)
#        if change <= residual_threshold:
#            break
#
#    if ii==0:
#        xhat = xhat_all[:,0]
#    else:
#        xhat = xhat_all[:,ii]
#
#    return xhat


def dump_ideal_bf_from_bdict(bdict,entry_defaults):

    Ltx2d= bdict['ANloctx'][bdict['txsworder'],:]
    Lrx2d= bdict['ANlocrx'][bdict['rxsworder'],:]
    
    print(Ltx2d)
    print()
    print(Lrx2d)
    
    
    Ntx= Ltx2d.shape[0]
    Nrx= Lrx2d.shape[0]
    
    Azmax,Elmax,AzCstep,ElCstep,AzFstep,ElFstep,en_plot= entry_defaults['Azmax'],entry_defaults['Elmax'],entry_defaults['Azstep'],entry_defaults['Elstep'],entry_defaults['Azstep'],entry_defaults['Elstep'],1
            
    beta= entry_defaults['beta']

    print('Azmax,Elmax,AzCstep,ElCstep,AzFstep,ElFstep,beta,en_plot: ',Azmax,Elmax,AzCstep,ElCstep,AzFstep,ElFstep,beta,en_plot)
    
    LuvC,LuvF,NazC,NelC,NazF,NelF= comp_direction_vectors(Azmax,Elmax,AzCstep,ElCstep,AzFstep,ElFstep,en_plot)
    
    Ltx= np.hstack((Ltx2d*1e-3,np.zeros(Ntx)[:,None]))
    Lrx= np.hstack((Lrx2d*1e-3,np.zeros(Nrx)[:,None]))
    
    tx_pick= np.arange(Ntx)
    rx_pick= np.tile(np.arange(Nrx),(Ntx,1))
    
    FFBF= comp_FFBF(LuvC,Ltx,Lrx,tx_pick,rx_pick,beta)
    
    FFBF_3d= FFBF.conj().reshape(NazF,NelF,-1,order='C')
    
    board_dict={}
    board_dict['Ltx']= Ltx
    board_dict['Lrx']= Lrx
    board_dict['tx_pick']= tx_pick
    board_dict['rx_pick']= rx_pick
        
    return FFBF_3d,board_dict


def bin_shift_model():

    # select TX switching order

    #txsw_order= np.array([0,15,14,1,2,13,12,3,4,11,10,5,6,9,8,7]) #16tx
    #txsw_order= np.array([0,15,14,1,2,13,12,3]) #8tx
    txsw_order= np.array([0,15,14,1]) #4tx
    
    
    delu= 0.61e-9 # unit delay per sensor
    RXdel= np.repeat(np.arange(4),4)*delu + np.random.randn(16)/8*delu
    TXdel= np.arange(16)*delu/4 + np.random.randn(16)/8*delu
    RXdel= RXdel[::-1]
    
    Td= 10e-9 # mean delay
    
    fs= 40e6
    Npts= 1024
    RBW= fs/Npts
    BW= 1800e6
    Su= BW/(Npts/fs)
    
    inxacc= np.zeros(0,dtype='int')
    
    for i in range(txsw_order.size):
        
        j= txsw_order[i]
        freqval= Su*(Td+TXdel[j]-RXdel)
        inx= np.round(freqval/RBW).astype('int')
        
        inxacc= np.append(inxacc,inx)
        
        print(i,inx)
    
    plt.figure(1)
    plt.plot(inxacc-np.amin(inxacc),'-o')
    plt.grid(True)

    return


def load_json_setting_with_inputfile(fname):

    f = open(fname,'r')
    data= f.read()
    f.close()
    
    entry_defaults= eval(data)

    return entry_defaults
    
    
def data_to_pomp_image(ydata,An,mu,G,phi_max,residual_threshold,pomp_tol,pomp_num_iters,Naz,Nel):

#   search for the max tone along range
    
    en= np.linalg.norm(ydata,axis=1)
    maxinx= np.argmax(en)
    bvec= ydata[maxinx,:]

#   call pomp

    xhat, xhat_all, resall = sts_omp.POMP(An, bvec[:,None], pomp_num_iters, phi_max, pomp_tol)
    change = (resall[0:-1] - resall[1::])/(resall[1::]+1e-30)
    ind = np.where(change > residual_threshold)[0] # 5 percent threshold                
    if ind.shape[0]==0: # if it is empty
        xhat = xhat_all[:,0]
    else:
        xhat = xhat_all[:,ind[-1]+1]

#   get 2d non-zero index

    xhat_nonzInd = np.where(xhat>0)[0]    
    sortinx= np.argsort(xhat[xhat_nonzInd])[::-1]
    inx= np.unravel_index(xhat_nonzInd[sortinx],(Naz,Nel))

#   create image grid
        
    pimg= np.zeros((Nel,Naz))+1e-10
    pimg[inx[1],inx[0]]=1
    pimg2d= 20*np.log10(np.abs(pimg[:,:]))    
    pimg2d_omp= pimg2d-np.amax(pimg2d)

#   create image grid via A*b

    bfout=np.tensordot(np.linalg.pinv(An,0.1).T,bvec,(0,0)).reshape(Naz,Nel).T
    pimg2d= 20*np.log10(np.abs(bfout[:,:]))    
    pimg2d_astar= pimg2d-np.amax(pimg2d)

    return pimg2d_omp,pimg2d_astar

        
def expand_binshift(cal_folder,Ntx,Nrx,Nramp): #tested

    bin_shiftn= np.load(cal_folder+'//cal//bin_shiftn.npy')
    bin_shift_max= np.load(cal_folder+'//cal//bin_shift_max.npy')[0]
    NrampperTX= Nramp//Ntx
        
    bins= bin_shiftn.reshape(Ntx,Nrx)
    binsr= np.repeat(bins,NrampperTX,axis=0)
    bin_shiftne= binsr.flatten()
    
    return bin_shiftne,bin_shift_max


def expand_binshift_cal(cal_folder,Ntx,Nrx,Nramp): #tested

    bin_shiftn= np.load(cal_folder+'//cal//bin_shiftn.npy')
    bin_shift_max= np.load(cal_folder+'//cal//bin_shift_max.npy')[0]
    
    cal_mat_flat_base= np.load(cal_folder+'//cal//cal_mat_flat.npy').astype('complex64')
    
    NrampperTX= Nramp//Ntx
        
    bins= bin_shiftn.reshape(Ntx,Nrx)
    binsr= np.repeat(bins,NrampperTX,axis=0)
    bin_shiftne= binsr.flatten()
    
    cal_mat_flat= cal_mat_flat_base.reshape(Ntx,Nrx).T
        
    return bin_shiftne,bin_shift_max,cal_mat_flat


def expand_binshift_cal_exception(cal_folder,Ntx,Nrx,Nramp): #tested

    bin_shiftn= np.load(cal_folder+'//cal//bin_shiftn.npy')
    bin_shift_max= np.load(cal_folder+'//cal//bin_shift_max.npy')[0]
    
    try:
        cal_mat_flat_base= np.load(cal_folder+'//cal//cal_mat_flat.npy')
    except:
        print('Cal file does not exists!!!!!!!!!!!!!!!!!!!\n')
        print('Cal file does not exists!!!!!!!!!!!!!!!!!!!\n')
        print('Cal file does not exists!!!!!!!!!!!!!!!!!!!\n')
        print('Cal file does not exists!!!!!!!!!!!!!!!!!!!\n')
        print('Cal file does not exists!!!!!!!!!!!!!!!!!!!\n')
        print('Cal file does not exists!!!!!!!!!!!!!!!!!!!\n')
        cal_mat_flat_base= (np.ones(Ntx*Nrx) + 1j * 0).astype('complex64')
    
    NrampperTX= Nramp//Ntx
        
    bins= bin_shiftn.reshape(Ntx,Nrx)
    binsr= np.repeat(bins,NrampperTX,axis=0)
    bin_shiftne= binsr.flatten()
    
    cal_mat_flat= cal_mat_flat_base.reshape(Ntx,Nrx).T
        
    return bin_shiftne,bin_shift_max,cal_mat_flat


def do_binshift(datainp,bin_shiftn,bin_shift_max): #tested
    
    Nsamp= datainp.shape[0]
    Nchan= datainp.shape[1]
    Nsampa= Nsamp-bin_shift_max
    
    dataout= np.zeros_like(datainp)[0:Nsampa,:]
    
    for i in range(Nchan):
        dataout[:,i]= datainp[bin_shiftn[i]:,i][0:Nsampa]
        
    return dataout


def load_json_ext_vars(foldname):

    raw_data_path= foldname+'raw_data\\'
    cal_data_path= foldname+'cal\\'

    ####################################################################
    # Json loading
    ####################################################################
    
    json_fname= foldname+'ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)
    
    ####################################################################
    # This will be removed once the json has the same variables
    ####################################################################
                    
    Nramp= entry_defaults['Nramp']
    Nsamp= entry_defaults['Nsamp']
    Nrx= entry_defaults['Nrx']
    
    Naz= entry_defaults['Naz']
    Nel= entry_defaults['Nel']
    
    Azmax= entry_defaults['Azmax']
    Elmax= entry_defaults['Elmax']
    
    Nframes= entry_defaults['Nframes']
        
    Nrbins= entry_defaults['binspan']

    Ntx= entry_defaults['Ntx']
    
    NrampperTX= Nramp//Ntx
    
    fwkey= entry_defaults['pFWSelection']
    
    ####################################################################

    return raw_data_path,cal_data_path,Naz,Nel,Azmax,Elmax,Nramp,Nsamp,Nrx,Nframes,Nrbins,NrampperTX,fwkey,Ntx


def Convert_Binary_Recording_wrapper(starting_count,ntotal,foldname,portx):
    
    ####################################################################
    # Json loading
    ####################################################################
        
    json_fname= foldname+'ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)

    Njoin= int(entry_defaults['pFrameJoin'])
    
    if (Njoin==1):
        Convert_Binary_Recording(starting_count,ntotal,foldname,portx)
    else:
        Convert_Binary_Recording_beta(foldname,portx)        
    
    return        


def Convert_Binary_Recording(starting_count,ntotal,foldname,portx):
    
    ####################################################################
    # Json loading
    ####################################################################
        
    json_fname= foldname+'ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)

    raw_data_path= foldname+'raw_data\\'
    
    
    fnamer= 'Radar_Data_'
    fnameran= 'Received_Data_'
    fnamec= 'Camera_Data_'

    fullnamer= raw_data_path+fnamer
    fullnamec= raw_data_path+fnamec
        
    ipno= entry_defaults['pipno']
    selPre= entry_defaults['pPrecision']
    Nfft= entry_defaults['Nsamp']
    Nchan= entry_defaults['Nrx']
    Nramp= entry_defaults['Nramp']
    Njoin= int(entry_defaults['pFrameJoin'])
    fwkey= entry_defaults['pFWSelection']
    spsize= entry_defaults['spsize']

    try:        
        mytcp= get_data_tcp(ipno,portx,selPre,entry_defaults['pNoOfHeaderBytes']) # tcp object
    except:
        mytcp= get_data_tcp(ipno,portx,selPre,'0') # tcp object        
    
    if (selPre=='half'):                
        sfact=1/(2048) #2048 for ADC
    else:
        sfact=1/(2*Nfft*2048) #1/(2*Nfft) for FFT & 2048 for ADC        
    
    count= starting_count
    
    try:
        while (True):
            
            try:
                with open(raw_data_path+fnamer+str(count)+'.bin', "rb") as binaryfile :
                    myArr = bytearray(binaryfile.read())
            except:
                with open(raw_data_path+fnameran+str(count)+'.txt', "rb") as binaryfile :
                    myArr = bytearray(binaryfile.read())
                            
            try:
                camx= np.load(fullnamec+str(count)+'.npy')
                camnotexist=0
            except:
                camnotexist=1
            
            for i in range(Njoin):
                resR= myArr[spsize*i:spsize*(i+1)]
                xff_uox,xff_uond= mytcp.bytedata_to_npy_wrapper(resR,Nfft,Nchan,Nramp,sfact,fwkey)                
                np.save(fullnamer+str(i+count*Njoin)+'.npy',xff_uox)
                
                if (camnotexist==0):
                    cv.imwrite(fullnamec +str(i+count*Njoin)+'.png', camx[i,:,:,:])
                
            print('Processed main frame: ',count,' of ',ntotal,': % completed: ',str(np.round((count-starting_count+1)/ntotal*100,2)))
            count+=1
    except:
        print()
        print('>>>>>>>> Converted all frames')
        print()

    return


def Convert_Binary_Recording_with_calibrations_applied(starting_count,ntotal,entry_defaultsx):

    ####################################################################
    # parse for raw data and cal data paths from top level dictionary
    ####################################################################
    
    raw_dpath= entry_defaultsx['pStackrawdatapath']+'\\'    
    cal_dpath= entry_defaultsx['pStackcaldatapath']+'\\'  
    
    ####################################################################
    # Json loading of the recorded data
    ####################################################################
        
    json_fname= raw_dpath+'ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)


    raw_data_path= raw_dpath+'raw_data\\'
    
    
    fnamer= 'Radar_Data_'
    fnameran= 'Received_Data_'
    fnamec= 'Camera_Data_'

    fullnamer= raw_data_path+fnamer
    fullnamec= raw_data_path+fnamec
        
    ipno= entry_defaults['pipno']
    selPre= entry_defaults['pPrecision']
    Nfft= entry_defaults['Nsamp']
    Nchan= entry_defaults['Nrx']
    Nramp= entry_defaults['Nramp']
    Njoin= int(entry_defaults['pFrameJoin'])
    fwkey= entry_defaults['pFWSelection']
    Nnonrange= entry_defaults['Nramp']*entry_defaults['Nrx']    
    portx= entry_defaultsx['pdutPort']
    spsize= entry_defaults['spsize']
            
    try:        
        mytcp= get_data_tcp(ipno,portx,selPre,entry_defaults['pNoOfHeaderBytes']) # tcp object
    except:
        mytcp= get_data_tcp(ipno,portx,selPre,'0') # tcp object        
    
    if ('SRIR16' in entry_defaults['pFWSelection']):                
        sfact=1/(2048*2*Nfft) # for FFT & 2048 for ADC 
    else:
        sfact=1/(2048) #2048 for ADC      

    if (cal_dpath):
        bin_shiftne,bin_shift_max,cal_mat_2d= expand_binshift_cal(cal_dpath,entry_defaults['Ntx'],entry_defaults['Nrx'],entry_defaults['Nramp'])

    if (cal_dpath):
        Nvalid= entry_defaults['Nsamp']-bin_shift_max
    else:
        Nvalid= entry_defaults['Nsamp']
        
    count= starting_count
    
    try:
        while (True):
            
            try:
                with open(raw_data_path+fnamer+str(count)+'.bin', "rb") as binaryfile :
                    myArr = bytearray(binaryfile.read())
            except:
                with open(raw_data_path+fnameran+str(count)+'.txt', "rb") as binaryfile :
                    myArr = bytearray(binaryfile.read())
                            
            try:
                camx= np.load(fullnamec+str(count)+'.npy')
                camnotexist=0
            except:
                camnotexist=1
            
            for i in range(Njoin):
                resR= myArr[spsize*i:spsize*(i+1)]
                p2d,xff_uond= mytcp.bytedata_to_npy_wrapper_with_noise_addition(resR,Nfft,Nchan,Nramp,sfact,fwkey)                
#                p2d,xff_uond= mytcp.bytedata_to_npy_wrapper(resR,Nfft,Nchan,Nramp,sfact,fwkey)                

                if (cal_dpath):
                    p2ds= do_binshift(p2d[0:Nvalid+bin_shift_max,:],bin_shiftne,bin_shift_max)
                else:
                    p2ds= np.copy(p2d)
            
                p3d= p2ds.reshape(-1,Nnonrange//entry_defaults['Nrx'],entry_defaults['Nrx']) # 2d --> 3d, range, rest, Nrx  
                p4d= p3d.swapaxes(2,1).reshape(-1,entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX'])# 4d, range, Nrx, Ntx, NrampsperTX
                p4dcalwin= p4d*cal_mat_2d[None,:,:,None]
#                print(cal_mat_2d.dtype,p2d.dtype,p4dcalwin.dtype)
                np.save(fullnamer+str(i+count*Njoin)+'.npy',p4dcalwin)
                
#                
                if (camnotexist==0):
                    cv.imwrite(fullnamec +str(i+count*Njoin)+'.png', camx[i,:,:,:])
                
            print('Processed main frame: ',count,' of ',ntotal,': % completed: ',str(np.round((count-starting_count+1)/ntotal*100,2)))
            count+=1
    except:
        print()
        print('>>>>>>>> Converted all frames with bin-shift, bore-sight calibrations applied: data format is 4D complex64 [range, Nrx, Ntx, NrampsperTX]')
        print('>>>>>>>> Radar Data dimensions: ',p4dcalwin.shape)        
        print()

    return


def Convert_Binary_Recording_beta(foldname,portx):
# this file is defunct     
    ####################################################################
    # Json loading
    ####################################################################
    
    json_fname= foldname+'ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)

    raw_data_path= foldname+'raw_data\\'
    
    
    fnamer= 'Radar_Data_'
    fnamec= 'Camera_Data_'

    fullnamer= raw_data_path+fnamer
    fullnamec= raw_data_path+fnamec
        
    ipno= entry_defaults['pipno']
    selPre= entry_defaults['pPrecision']
    Nfft= entry_defaults['Nsamp']
    Nchan= entry_defaults['Nrx']
    Nramp= entry_defaults['Nramp']
    Njoin= int(entry_defaults['pFrameJoin'])
    fwkey= entry_defaults['pFWSelection']
    
    if (selPre=='half'):
        spsize= Nfft*Nchan*Nramp*4
    elif (selPre=='full'):
        spsize= Nfft*Nchan*Nramp*8
        
    mytcp= get_data_tcp(ipno,portx,selPre,entry_defaults['pNoOfHeaderBytes']) # tcp object
    
    if (selPre=='half'):                
        sfact=1/(2048) #2048 for ADC
    else:
        sfact=1/(2*Nfft*2048) #1/(2*Nfft) for FFT & 2048 for ADC        
    
    count=0
    validcount=0
    
    try:
        while (True):

            with open(raw_data_path+fnamer+str(count)+'.bin', "rb") as binaryfile :
                myArr = bytearray(binaryfile.read())

            camx= np.load(fullnamec+str(count)+'.npy')
            
            #print(count,len(myArr),spsize*Njoin,camx.shape)
            
            if (len(myArr)==spsize*Njoin):
                for i in range(Njoin):
                    resR= myArr[spsize*i:spsize*(i+1)]
                    if (fwkey=='fw035'):            
                        xff_uox,xff_uond= mytcp.fft_bytes_to_data_Ccode(resR,Nfft,Nchan,Nramp,sfact) #bytes to rehsaped data [Nsamp,Nrx,Nramp]
                    elif (fwkey=='fw046'):            
                        xff_uox,xff_uond= mytcp.fft_bytes_to_data_Ccode_128ramps(resR,Nfft,Nchan,Nramp,sfact) #bytes to rehsaped data [Nsamp,Nrx,Nramp]
                    elif (fwkey=='0.4.4_4chip'):            
                        if (selPre!='compr'):            
                            xff_uox,xff_uond= mytcp.fft_bytes_to_data_Ccode_128ramps(resR,Nfft,Nchan,Nramp,sfact) #bytes to rehsaped data [Nsamp,Nrx,Nramp]
                        else:
                            xff_uox,xff_uond= mytcp.bytedata_to_decompress_complex(resR,Nfft,Nchan,Nramp,sfact) #bytes compress polar data to rehsaped data [Nsamp,Nrx,Nramp]

                    
                    np.save(fullnamer+str(i+validcount*Njoin)+'.npy',xff_uox)                    
                    cv.imwrite(fullnamec +str(i+validcount*Njoin)+'.png', camx[i,:,:,:])
                validcount+=1
            else:
                print('Byte size not meeting expected ',len(myArr),spsize*Njoin,' at ',count,' big frame')                
                print()
                                
            print('Processed main frame: ',count)
            count+=1
    except:
        print()
        print('>>>>>>>> Converted all frames')
        print()

    return


def Convert_TD_Data(starting_count,ntotal,foldname,entry_defaultsx):
    
    ####################################################################
    # Json loading
    ####################################################################
        
    json_fname= foldname+'ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)

    raw_data_path= foldname+'raw_data\\'

    rxsel= np.array(entry_defaultsx['rxsel'])
    txsel= np.array(entry_defaultsx['txsel'])

    Ntx= entry_defaults['Ntx']
    Nchan= entry_defaults['Nrx'] 
    Nramp= entry_defaults['Nramp']     
    selPre= entry_defaults['pPrecision']
    Nfft= entry_defaults['Nsamp']
                  
    if (selPre=='half'):                
        sfact=1/(2048) #2048 for ADC
    else:
        sfact=1/(2*Nfft*2048) #1/(2*Nfft) for FFT & 2048 for ADC        

    nrej= int(entry_defaults['pRangeSkipNpts'])
    rwin= np.append(np.zeros(nrej),np.hanning(2*Nfft-nrej))
    
    count= starting_count    
    try:
        while (True):            
            xft_uox= np.load(raw_data_path+'Radar_Data_'+str(count)+'.npy')            
            xft4D= xft_uox.reshape(-1,Nramp,Nchan).swapaxes(2,1).reshape(-1,Nchan,Ntx,Nramp//Ntx)  # time, RX, TX, No of ramps/TX            
            xft4Dsel= xft4D[:,:,:,:][:,rxsel,:,:][:,:,txsel,:]                  
            xft4Dsel_rfft= np.fft.fft(xft4Dsel.conj()*rwin[:,None,None,None],axis=0)/(2*Nfft)*sfact
            
            np.save(raw_data_path+'Radar_Data_Sel_td_'+str(count)+'.npy',xft4Dsel)
            np.save(raw_data_path+'Radar_Data_Sel_fd_'+str(count)+'.npy',xft4Dsel_rfft)
                        
            print('Processed main frame: ',count,' of ',ntotal,': % completed: ',str(np.round((count-starting_count+1)/ntotal*100,2)))
            count+=1
    except:
        print()
        print('>>>>>>>> Converted all frames')
        print()

    return


def compute_bw_sll_txbatch(data,OSR,pdBc,Anmax,Anlist,Npts):
    
    Nside= Npts//2
    Ncases= data.shape[1]

    Anlistf= np.linspace(-Anmax,+Anmax,Nside*OSR+1)
        
    f = interpolate.interp1d(Anlist,data,kind='cubic', axis=0)
    
    g= f(Anlistf)
    inx= np.argmax(g,axis=0)
    
    gpeaks= g[inx,np.arange(Ncases)]
    
    datapkfind= (g-gpeaks[None,:])+pdBc
    
    vline= np.zeros((Ncases,3),dtype='int')
    hline= np.zeros((Ncases,2),dtype='int')
    
    for i in range(Ncases):
        try:
            temp= np.abs(datapkfind[inx[i]:,i])        
            inxlm= argrelextrema(temp,np.less)[0]
            right_dBc= inxlm[np.argsort(temp[inxlm])[0]]+inx[i]
            
            temp= np.abs(datapkfind[0:inx[i]+1,i])        
            inxlm= argrelextrema(temp,np.less)[0]
            left_dBc= inxlm[np.argsort(temp[inxlm])[0]]
            
            vline[i,0]= left_dBc
            vline[i,1]= right_dBc
            vline[i,2]= inx[i]
            hline[i,0]= gpeaks[i]
            hline[i,1]= gpeaks[i]-pdBc
        except:
            vline[i,0]= 0
            vline[i,1]= 0
            vline[i,2]= 0
            hline[i,0]= 0
            hline[i,1]= 0-pdBc            

    BW= np.diff(Anlistf[vline],axis=1)[:,0]/2
    BC= Anlistf[vline[:,2]]

    return vline,hline,g,Anlistf,BW,BC


def plot_radarmode_patterns(foldname,Amatc):

    raw_data_path,cal_data_path,Naz,Nel,Azmax,Elmax,Nramp,Nsamp,Nrx,Nframes,Nrbins,NrampperTX,fwkey,Ntx= load_json_ext_vars(foldname)

    eps= 1e-10
    
    fplt1= plt.figure(56988,figsize=(13,8))
        
    titlex= ['TX0/RX0','TX0/RX1','TX0/RX2','TX0/RX3',
     'TX3/RX0','TX3/RX1','TX3/RX2','TX3/RX3',
     'TX2/RX0','TX2/RX1','TX2/RX2','TX2/RX3',
     'TX1/RX0','TX1/RX1','TX1/RX2','TX1/RX3']

#   normalized per TX/RX combination
    
    fplt1= plt.figure(56988,figsize=(16,9))
    plt.title('radar_mode_pattern_normalizedpertxrx')
                
    for i in range(Ntx):
        pimg= np.zeros((Nel*4+3,Naz*4+3))-100
        for j in range(Nrx):
            pdB= 20*np.log10(np.abs(Amatc[:,:,i*Nrx+j].T)+eps)
            pdBn= pdB-np.amax(pdB)            
            colinx= np.mod(j,4)
            rowinx= j//4
            pimg[rowinx*Nel+rowinx:rowinx*Nel+Nel+rowinx,colinx*Naz+colinx:colinx*Naz+Naz+colinx]= pdBn
        
        pimgn= pimg#-np.amax(pimg)
        plt.subplot(4,4,i+1) 
        plt.imshow(pimgn,vmin=-10,vmax=0,cmap='jet') 
    fplt1.savefig(cal_data_path+'radar_mode_pattern_normalizedpertxrx.png')
    plt.show(block=False) 
    
#   normalized for the whole pattern

    fplt2= plt.figure(56989,figsize=(16,9))
    plt.title('radar_mode_pattern_normalizedasawhole')
                    
    for i in range(Ntx):
        pimg= np.zeros((Nel*4+3,Naz*4+3))-100
        for j in range(Nrx):
            pdB= 20*np.log10(np.abs(Amatc[:,:,i*Nrx+j].T)+eps)
            pdBn= pdB#-np.amax(pdB)            
            colinx= np.mod(j,4)
            rowinx= j//4
            pimg[rowinx*Nel+rowinx:rowinx*Nel+Nel+rowinx,colinx*Naz+colinx:colinx*Naz+Naz+colinx]= pdBn
        
        pimgn= pimg-np.amax(pimg)        
        plt.subplot(4,4,i+1) 
        plt.imshow(pimgn,vmin=-10,vmax=0,cmap='jet')
    fplt2.savefig(cal_data_path+'radar_mode_pattern_normalizedasawhole.png')
    plt.show(block=False) 
    
    power_var_dB= 20*np.log10(np.abs(Amatc[Naz//2,Nel//2,:])+eps)

    fplt3= plt.figure(56990,figsize=(16,9))
    plt.subplot(1,2,1)
    plt.plot(power_var_dB,'mo')
    plt.grid(True)
    plt.title('Power Variation at bore-sight')
    for i in range(power_var_dB.size):
        plt.text(i,power_var_dB[i],'RX-'+str(np.mod(i,Nrx)))
        if (np.mod(i,Nrx)==0):
            plt.axvline(i,lw=2,color='y')        
    plt.axis([0,Nrx*Ntx,np.amin(power_var_dB)-3,np.amax(power_var_dB)+3])

    plt.subplot(1,2,2)
    plt.title('Power Distribution')
    plt.hist(power_var_dB,bins=64)
    plt.grid(True)

    fplt3.savefig(cal_data_path+'power_variation_across_sensors_dB.png')
    plt.show(block=False) 
        
    return


def plot_radarmode_patterns_cutview(foldname,Pmat):

    raw_data_path,cal_data_path,Naz,Nel,Azmax,Elmax,Nramp,Nsamp,Nrx,Nframes,Nrbins,NrampperTX,fwkey,Ntx= load_json_ext_vars(foldname)

    json_fname= foldname+'ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)
    
    Azlist= np.linspace(-Azmax,Azmax,Naz)
    Ellist= np.linspace(-Elmax,Elmax,Nel)

    Amat_average= 10*np.log10(np.mean(np.abs(Pmat),axis=2))

    RefMax= np.amax(Amat_average) 
    Amat_average= Amat_average-RefMax

    f0= plt.figure(1314159267,figsize=(16,9))
    plt.subplot(1,2,1)
    plt.title('Azimuth Cut')
    plt.plot(Azlist,Amat_average[:,Nel//2],lw=2)
    plt.legend(['azimuth cut'])
    plt.grid(True)
    plt.axis([-Azmax,Azmax,-30,5])
    plt.xlabel('Az (degrees)')
    plt.ylabel('dB20')
        
    plt.subplot(1,2,2)
    plt.title('Elevation Cut')
    plt.plot(Ellist,Amat_average[Naz//2,:],lw=2)
    plt.legend(['elevation cut'])
    plt.grid(True)
    plt.axis([-Azmax,Azmax,-30,5])
    plt.xlabel('El (degrees)')
    plt.ylabel('dB20')

    f0.savefig(cal_data_path+'Average_Radar_Mode_Patterns.png')
    plt.show(block=False) 
    
    P4d= Pmat.reshape(Naz,Nel,Ntx,Nrx)
    Amat_tx= 10*np.log10(np.mean(np.abs(P4d),axis=3)) # averaging along RX
    RefMax= np.amax(Amat_tx) 
    Amat_tx= Amat_tx-RefMax
    
    f1= plt.figure(1314159268,figsize=(16,9))
    plt.subplot(2,2,1)
    plt.title('Azimuth Cut: TX patterns')
    plt.plot(Azlist,Amat_tx[:,Nel//2,:],lw=2,alpha=0.6)
    plt.legend(list(map(str,entry_defaults['TxSelSeq'])))
    plt.grid(True)
    plt.axis([-Azmax,Azmax,-30,5])
    plt.xlabel('Az (degrees)')
    plt.ylabel('dB20')
        
    plt.subplot(2,2,2)
    plt.title('Elevation Cut: TX patterns')
    plt.plot(Ellist,Amat_tx[Naz//2,:,:],lw=2,alpha=0.6)
    plt.legend(list(map(str,entry_defaults['TxSelSeq'])))
    plt.grid(True)
    plt.axis([-Azmax,Azmax,-30,5])
    plt.xlabel('El (degrees)')
    plt.ylabel('dB20')

    Amat_rx= 10*np.log10(np.mean(np.abs(P4d),axis=2)) # averaging along TX
    RefMax= np.amax(Amat_rx) 
    Amat_rx= Amat_rx-RefMax
    
    plt.subplot(2,2,3)
    plt.title('Azimuth Cut: RX patterns')
    plt.plot(Azlist,Amat_rx[:,Nel//2,:],lw=2,alpha=0.6)
    plt.legend(list(map(str,np.arange(Nrx))))
    plt.grid(True)
    plt.axis([-Azmax,Azmax,-30,5])
    plt.xlabel('Az (degrees)')
    plt.ylabel('dB20')
        
    plt.subplot(2,2,4)
    plt.title('Elevation Cut: RX patterns')
    plt.plot(Ellist,Amat_rx[Naz//2,:,:],lw=2,alpha=0.6)
    plt.legend(list(map(str,np.arange(Nrx))))
    plt.grid(True)
    plt.axis([-Azmax,Azmax,-30,5])
    plt.xlabel('El (degrees)')
    plt.ylabel('dB20')

    f1.savefig(cal_data_path+'Radar_Mode_Patterns_across_TXandRX.png')
    plt.show(block=False) 

    txlabels= ['TX'+str(el) for el in entry_defaults['TxSelSeq']]
    rxlabels= ['RX'+str(el) for el in range(entry_defaults['Nrx'])]
    
    json_fname= '.\\ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)        
    print('master status is: ',entry_defaults['pMasterDataMode'])
    if (entry_defaults['pMasterDataMode']=='1'):
        sts_master_data.dump_radarmodepat_masterdata(entry_defaults,Azlist,Ellist,Amat_average,Amat_tx,Amat_rx,Naz,Nel,txlabels,rxlabels)
    
    return


def Check_SNR_Range_Spurs(foldname):
    
    plt.close('all')
    plot_starting_no= 193085032
    
    json_fname= foldname+'ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)
        
    Nframes = entry_defaults['Nframes']
    
    dummy_data = np.load(foldname+'\\raw_data\\Radar_data_'+str(0)+'.npy')
    
    data_array= np.zeros((Nframes,dummy_data.shape[0],np.prod(dummy_data.shape[1:])))
    
    for i in range(Nframes):
        data = np.load(foldname+'\\raw_data\\Radar_data_'+str(i)+'.npy')
        
        if (data.ndim==2):
            data_array[i,:,:]= np.abs(data)**2
        elif (data.ndim==4):
            data_array[i,:,:]= np.abs(data.reshape(dummy_data.shape[0],-1))**2            

        print('Loading Data ',i, ' of ', Nframes)
    
    data_nc= np.mean(data_array,axis=(0,2))    
    data_nc_dBm= 10*np.log10(data_nc)+10
    
    ##################################################
    # Signal Ppower Calculations:
    ##################################################
    en_lin= np.sum(data_nc[entry_defaults['refbin']-2:entry_defaults['refbin']+3])
    psig_dBm= 10*np.log10(en_lin)+10
    
    ##################################################
    # Noise & Spurs Calculations:
    ##################################################
    
    nfloor= np.median(data_nc_dBm[-100:])
    
    inx= argrelextrema(data_nc_dBm,comparator=np.greater)[0]
    inxf= np.where(data_nc_dBm[inx]>(nfloor+3))
    inxfinal= inx[inxf]
    
    Range_spurs_snr_data= np.vstack((inxfinal,data_nc_dBm[inxfinal]-nfloor)).T
    
    np.savetxt(foldname+'cal\\SNR_Range_Spurs.txt',Range_spurs_snr_data,fmt='%d %6.2f')
    
    ##################################################
    # Plots:
    ##################################################
    
    fig1= plt.figure(plot_starting_no,figsize=(16,9))
    plt.plot(data_nc_dBm,'-m',lw=2)
    plt.title('Signal Level: '+str(psig_dBm.round(1))+'dBm , Noise Floor: '+str(nfloor.round(1))+'dBm , SNR: '+str((psig_dBm-nfloor).round(1))+'dBc' )
    for i in range(inxfinal.size):
        plt.text(inxfinal[i],data_nc_dBm[inxfinal[i]],str(inxfinal[i]))
        plt.axvline(inxfinal[i],alpha=0.3)
    plt.axhline(nfloor,lw=3,color='y')
    plt.axvline(entry_defaults['refbin'],lw=3,color='g')
    plt.axhline(data_nc_dBm[entry_defaults['refbin']],lw=3,color='y')
    plt.grid(True)    
    plt.xlabel('Range Index')
    plt.ylabel('dBm')
    
    fig1.savefig(foldname+'cal\\SNR_Range_Spurs.png',dpi=200)
    plt.show(block=False) 

    snandsnr= np.array([psig_dBm,nfloor,psig_dBm-nfloor])

    json_fname= '.\\ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)        
    print('master status is: ',entry_defaults['pMasterDataMode'])
    if (entry_defaults['pMasterDataMode']=='1'):
        sts_master_data.dump_snrrspurs_masterdata(entry_defaults,data_nc_dBm,Range_spurs_snr_data,snandsnr)
        
    return


def get_2d_spurs_from_float_image(fimage,vth,Spur_SNR):

    nimage= np.round(fimage).astype('int') # convert float image to integer
        
    NPint= np.round(vth).astype('int')
    
    nimage[nimage<NPint]= NPint
    nimage= nimage-NPint
    
    h_maxima = extrema.h_maxima(nimage,Spur_SNR)
    loc=np.where(h_maxima>0)    
    myspurlist= set(map(lambda x, y:(x,y), loc[0], loc[1]))

    return myspurlist,nimage


def Check_SNR_Range_Spurs_beta(foldname):
    
    plt.close('all')

    Spur_SNR= 10
    signal_span= 2 # mean 2Xsignal_span+1 bins around refbin are averaged for power
    plot_starting_no= 10000002
    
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
            myspurlist_u= myspurlist.copy()
            myspurlist_i= myspurlist.copy()            
        else:
            spurset,nimage= get_2d_spurs_from_float_image(fimages,vth,Spur_SNR)
            myspurlist_u= myspurlist_u.union(spurset)
            myspurlist_i= myspurlist_i.intersection(spurset)
                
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
    
    myspurlist_unp= np.array(list(myspurlist_u))
    myspurlist_inp= np.array(list(myspurlist_i))

    fig2= plt.figure(plot_starting_no+1,figsize=(16,9))

    plt.subplot(2,1,1)
    plt.plot(RangeSpectrum_dBm)
    plt.axis([0,RangeSpectrum_dBm.size,np.amin(RangeSpectrum_dBm),np.amax(RangeSpectrum_dBm)])
    plt.grid(True)
    plt.subplot(2,1,2)
    plt.imshow(nimage.T,vmin=Spur_SNR-2,vmax=Spur_SNR+18,cmap='gist_heat_r',aspect='auto')
    plt.plot(myspurlist_unp[:,0],myspurlist_unp[:,1],'gs',ms=14,markerfacecolor='None')        
    plt.grid(True)

    fig2.savefig(foldname+'cal\\Range_Doppler_Image.png',dpi=200)
    plt.show(block=False)

    ##################################################
    # Preparing data for saving for master xls:
    ##################################################

    spurVals_u= nimage[(myspurlist_unp[:,0],myspurlist_unp[:,1])]
    spurVals_i= nimage[(myspurlist_inp[:,0],myspurlist_inp[:,1])]
    
    RDSpurTableu= np.hstack((myspurlist_unp,spurVals_u[:,None]))
    RDSpurTablei= np.hstack((myspurlist_inp,spurVals_i[:,None]))
    
#    print(RDSpurTableu.shape,RDSpurTableu)
#    print(RDSpurTablei.shape,RDSpurTablei)

    extrdata= [RangeSpectrum_dBm,RDSpurTableu,RDSpurTablei,MAXsig,Pnoi_dBm,SNRframe,SNRramp,Psig_dBm]

    json_fname= '.\\ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)        
    print('master status is: ',entry_defaults['pMasterDataMode'])
    if (entry_defaults['pMasterDataMode']=='1'):
        sts_master_data.dump_snrrspurs_masterdata_beta(entry_defaults,extrdata)
        print('Wrote SNR master data!!')
                        
    return

# new functions added to simplify the stability plots

def get_file_creation_time(file):

    import datetime 
    
    x= datetime.datetime.fromtimestamp(os.path.getctime(file))
    
    return x


def load_stability_data(status_key,foldname,folder_list):
    
    if (status_key==0): # single folder
    
        json_fname= foldname+'ui_defaults.json'
        entry_defaults= load_json_setting_with_inputfile(json_fname)
            
        Nframes = entry_defaults['Nframes']
            
        datasliced= np.zeros((Nframes,entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX']),dtype='complex64')
        
        Nnonrange= entry_defaults['Nramp']*entry_defaults['Nrx']
                
        for i in range(Nframes):
            
            fname= foldname+'\\raw_data\\Radar_data_'+str(i)+'.npy'

            if (i==0):            
                tstart= get_file_creation_time(fname)

            if (i==(Nframes-1)):            
                tend= get_file_creation_time(fname)                

            data = np.load(fname)
            
            if (data.ndim==2):
                p3d= data.reshape(-1,Nnonrange//entry_defaults['Nrx'],entry_defaults['Nrx']) # 2d --> 3d, range, rest, Nrx  
                p4d= p3d.swapaxes(2,1).reshape(-1,entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX'])# 4d, range, Nrx, Ntx, NrampsperTX
                datasliced[i,:,:,:]= p4d[entry_defaults['refbin'],:,:,:]
            elif (data.ndim==4):
                datasliced[i,:,:,:]= data[entry_defaults['refbin'],:,:,:]
            print('Loading Data ',i, ' of ', Nframes)
        
        savefoldname= foldname

    elif (status_key==1): # mutiple  folder

        Nfiles= len(folder_list)
        
        json_fname= foldname+folder_list[0]+'\\ui_defaults.json'
        entry_defaults= load_json_setting_with_inputfile(json_fname)
        Nframes = entry_defaults['Nframes']
        Nnonrange= entry_defaults['Nramp']*entry_defaults['Nrx']
            
        datasliced= np.zeros((Nframes*Nfiles,entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX']),dtype='complex64')
        
        for j in range(Nfiles):
                                    
            for i in range(Nframes):
                k= i+Nframes*j                
                
                fname= foldname+folder_list[j]+'\\raw_data\\Radar_data_'+str(i)+'.npy'

                if ((i==0)&(j==0)):            
                    tstart= get_file_creation_time(fname)
    
                if ((i==(Nframes-1))&(j==(Nfiles-1))):             
                    tend= get_file_creation_time(fname)

                data = np.load(fname)
                if (data.ndim==2):
                    p3d= data.reshape(-1,Nnonrange//entry_defaults['Nrx'],entry_defaults['Nrx']) # 2d --> 3d, range, rest, Nrx  
                    p4d= p3d.swapaxes(2,1).reshape(-1,entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX'])# 4d, range, Nrx, Ntx, NrampsperTX        
                    datasliced[k,:,:,:]= p4d[entry_defaults['refbin'],:,:,:]
                elif (data.ndim==4):
                    datasliced[k,:,:,:]= data[entry_defaults['refbin'],:,:,:]                    
                print('Loading Data ',k,j,i, ' of ', Nframes)
        
        savefoldname= foldname+folder_list[0]+'\\'
        
        Nframes= entry_defaults['Nframes']*Nfiles # modifying Nframes with total frames for the back end.

    telapsed= (tend-tstart).total_seconds()

    return datasliced,Nframes,savefoldname,telapsed,entry_defaults


def extract_magphase_data(datasliced):
            
    datan= datasliced/(datasliced[0,:,:,:][None,:,:,:])
    pha_normalized_to_t0= np.rad2deg(np.angle(datan))
    mag_normalized_to_t0= 20*np.log10(np.abs(datan))
    
    datan= datasliced/(datasliced[:,:,:,0][:,:,:,None])
    pha_normalized_per_frame= np.rad2deg(np.angle(datan))
    mag_normalized_per_frame= 20*np.log10(np.abs(datan))
    
    alldata= [pha_normalized_to_t0,mag_normalized_to_t0,pha_normalized_per_frame,mag_normalized_per_frame]
    
    return alldata


def compute_histograms(alldata):

    pha_normalized_to_t0,mag_normalized_to_t0,pha_normalized_per_frame,mag_normalized_per_frame= alldata

    pha_normalized_to_t0= pha_normalized_to_t0[1:,:,:,:]-np.mean(pha_normalized_to_t0[1:,:,:,:])
    mag_normalized_to_t0= mag_normalized_to_t0[1:,:,:,:]-np.mean(mag_normalized_to_t0[1:,:,:,:])
    pha_normalized_per_frame= pha_normalized_per_frame[:,:,:,1:]-np.mean(pha_normalized_per_frame[:,:,:,1:])
    mag_normalized_per_frame= mag_normalized_per_frame[:,:,:,1:]-np.mean(mag_normalized_per_frame[:,:,:,1:])
    
    histpt0, bin_edgespt0 = np.histogram(pha_normalized_to_t0, bins=1000, density=True)
    histmt0, bin_edgesmt0 = np.histogram(mag_normalized_to_t0, bins=1000, density=True)
    histpfr, bin_edgespfr = np.histogram(pha_normalized_per_frame, bins=1000, density=True)
    histmfr, bin_edgesmfr = np.histogram(mag_normalized_per_frame, bins=1000, density=True)

    allhist=[histpt0, bin_edgespt0,
    histmt0, bin_edgesmt0,
    histpfr, bin_edgespfr,
    histmfr, bin_edgesmfr]
    
    allstd= [np.std(pha_normalized_to_t0),np.std(mag_normalized_to_t0),np.std(pha_normalized_per_frame),np.std(mag_normalized_per_frame)]
    
    return allhist,allstd


def reshape_data_for_plot_frame(data,entry_defaults):

    dataplot= data.swapaxes(3,0).reshape(entry_defaults['NrampperTX'],-1)

    return dataplot


def reshape_data_for_plot_t0(data,Nframes):

    dataplot= data.reshape(Nframes,-1)

    return dataplot


def dump_stability_to_xls(datasliced,allhist,entry_defaults,Nframes,summary_dict):

    datan_t0= (datasliced/(datasliced[0,:,:,:][None,:,:,:])).reshape(Nframes,-1)    
    datan_perramp= (datasliced/(datasliced[:,:,:,0][:,:,:,None])).swapaxes(3,0).reshape(entry_defaults['NrampperTX'],-1)
    
    mag_dBm_t0= 10*np.log10(np.median(np.abs(datan_t0)**2,axis=1))
    mag_dBm_perramp= 10*np.log10(np.median(np.abs(datan_perramp)**2,axis=1))
    
    pha_deg_t0= np.rad2deg(np.median(np.angle(datan_t0),axis=1))
    pha_deg_ramp= np.rad2deg(np.median(np.angle(datan_perramp),axis=1))

    json_fname= '.\\ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)        
    print('master status is: ',entry_defaults['pMasterDataMode'])
    if (entry_defaults['pMasterDataMode']=='1'):
        sts_master_data.dump_stability_masterdata(entry_defaults,mag_dBm_t0,pha_deg_t0,mag_dBm_perramp,pha_deg_ramp,allhist,summary_dict)

    return


def gen_stability_plots(alldata,allhist,allstd,plot_starting_no,savefoldname,plot_type,entry_defaults,Nframes):

    import matplotlib as mpl
    params = {'legend.fontsize': 'small',
              'figure.figsize': (16, 9),
             'axes.labelsize': 'small',
             'axes.titlesize':'small',
             'xtick.labelsize':'small',
             'ytick.labelsize':'small'}
    mpl.rcParams.update(params)
    
    f0= plt.figure(plot_starting_no,figsize=(16,9))
                    
    plt.subplot(2,2,1)    

    if (plot_type=='pha'):            
        plt.plot(allhist[1][1:],allhist[0],lw=2)
        plt.xlabel('Phase Deviation (degrees)')
        plt.legend(['std: '+str(np.round(allstd[0],2))+' deg'])
    elif (plot_type=='mag'): 
        plt.plot(allhist[3][1:],allhist[2],lw=2)
        plt.xlabel('Mag Deviation (dB)')            
        plt.legend(['std: '+str(np.round(allstd[1],2))+' dB'])
    plt.grid(True)
    plt.ylabel('PDF')
    plt.title('All frame/long term stability')
    
    plt.subplot(2,2,2)

    if (plot_type=='pha'):            
        plt.plot(allhist[5][1:],allhist[4],lw=2)
        plt.xlabel('Phase Deviation (degrees)')
        plt.legend(['std: '+str(np.round(allstd[2],2))+' deg'])
    elif (plot_type=='mag'): 
        plt.plot(allhist[7][1:],allhist[6],lw=2)
        plt.xlabel('Mag Deviation (dB)')            
        plt.legend(['std: '+str(np.round(allstd[3],2))+' dB'])
    plt.grid(True)
    plt.ylabel('PDF')
    plt.title('Per frame stability')
            
    plt.subplot(2,2,4)

    if (plot_type=='pha'):         
        dataplot= reshape_data_for_plot_frame(alldata[2],entry_defaults)       
        plt.ylabel('Degrees')
        plt.axis([0,entry_defaults['NrampperTX'],-20,20])
    elif (plot_type=='mag'):         
        dataplot= reshape_data_for_plot_frame(alldata[3],entry_defaults)       
        plt.ylabel('dB')        
        plt.axis([0,entry_defaults['NrampperTX'],-2,2])
        
    plt.plot(dataplot,'-')     
    plt.grid(True)
    plt.xlabel('Across Ramps')
    
    plt.subplot(2,2,3)

    if (plot_type=='pha'):         
        dataplot= reshape_data_for_plot_t0(alldata[0],Nframes)       
        plt.ylabel('Degrees')
        plt.axis([0,Nframes,-180,180])
    elif (plot_type=='mag'):         
        dataplot= reshape_data_for_plot_t0(alldata[1],Nframes)       
        plt.ylabel('dB')        
        plt.axis([0,Nframes,-2,2])        
    plt.plot(dataplot,'-')     
    plt.grid(True)
    plt.xlabel('Across Frames')

    if (plot_type=='pha'):         
        f0.savefig(savefoldname+'cal\Phase_Stability.png',dpi=200)
        plt.show(block=False)
    elif (plot_type=='mag'):         
        f0.savefig(savefoldname+'cal\Mag_Stability.png',dpi=200)
        plt.show(block=False) 
    
    return


def plot_phasemag_stability_retired(foldname,status_key,folder_list):
    
    import matplotlib as mpl
    params = {'legend.fontsize': 'small',
              'figure.figsize': (16, 9),
             'axes.labelsize': 'small',
             'axes.titlesize':'small',
             'xtick.labelsize':'small',
             'ytick.labelsize':'small'}
    mpl.rcParams.update(params)
        
    plot_starting_no= 183085032

    if (status_key==0): # single folder
    
        json_fname= foldname+'ui_defaults.json'
        entry_defaults= load_json_setting_with_inputfile(json_fname)
            
        Nframes = entry_defaults['Nframes']
            
        datasliced= np.zeros((Nframes,entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX']),dtype='complex64')
        
        Nnonrange= entry_defaults['Nramp']*entry_defaults['Nrx']
                
        for i in range(Nframes):
            fname= foldname+'\\raw_data\\Radar_data_'+str(i)+'.npy'            
            data = np.load(fname)
            
            if (data.ndim==2):
                p3d= data.reshape(-1,Nnonrange//entry_defaults['Nrx'],entry_defaults['Nrx']) # 2d --> 3d, range, rest, Nrx  
                p4d= p3d.swapaxes(2,1).reshape(-1,entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX'])# 4d, range, Nrx, Ntx, NrampsperTX
                datasliced[i,:,:,:]= p4d[entry_defaults['refbin'],:,:,:]
            elif (data.ndim==4):
                datasliced[i,:,:,:]= data[entry_defaults['refbin'],:,:,:]
            print('Loading Data ',i, ' of ', Nframes)
        
        savefoldname= foldname

    elif (status_key==1): # mutiple  folder

        Nfiles= len(folder_list)
        
        json_fname= foldname+folder_list[0]+'\\ui_defaults.json'
        entry_defaults= load_json_setting_with_inputfile(json_fname)
        Nframes = entry_defaults['Nframes']
        Nnonrange= entry_defaults['Nramp']*entry_defaults['Nrx']
            
        datasliced= np.zeros((Nframes*Nfiles,entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX']),dtype='complex64')
        
        for j in range(Nfiles):
                                    
            for i in range(Nframes):
                k= i+Nframes*j                
                data = np.load(foldname+folder_list[j]+'\\raw_data\\Radar_data_'+str(i)+'.npy')
                if (data.ndim==2):
                    p3d= data.reshape(-1,Nnonrange//entry_defaults['Nrx'],entry_defaults['Nrx']) # 2d --> 3d, range, rest, Nrx  
                    p4d= p3d.swapaxes(2,1).reshape(-1,entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX'])# 4d, range, Nrx, Ntx, NrampsperTX        
                    datasliced[k,:,:,:]= p4d[entry_defaults['refbin'],:,:,:]
                elif (data.ndim==4):
                    datasliced[k,:,:,:]= data[entry_defaults['refbin'],:,:,:]                    
                print('Loading Data ',k,j,i, ' of ', Nframes)
        
        savefoldname= foldname+folder_list[0]+'\\'
        
        Nframes= entry_defaults['Nframes']*Nfiles # modifying Nframes with total frames for the back end.
        
        
    print(datasliced.shape)

############################################
#   plotting phase
############################################
            
    f0= plt.figure(plot_starting_no,figsize=(16,9))
        
    datan= datasliced/(datasliced[0,:,:,0][None,:,:,None])
    pha_normalized_to_t0= np.rad2deg(np.angle(datan))
    mag_normalized_to_t0= 20*np.log10(np.abs(datan))
    
    datan= datasliced/(datasliced[:,:,:,0][:,:,:,None])
    pha_normalized_per_frame= np.rad2deg(np.angle(datan))
    mag_normalized_per_frame= 20*np.log10(np.abs(datan))
        
    plt.subplot(2,2,1)    
    hist, bin_edges = np.histogram(pha_normalized_to_t0, bins=100, density=True)
    plt.plot(bin_edges[1:],hist,lw=2)
    plt.grid(True)
    plt.xlabel('Phase Deviation (degrees)')
    plt.ylabel('PDF')
    plt.title('All frame/long term stability')
    
    plt.subplot(2,2,2)
    hist, bin_edges = np.histogram(pha_normalized_per_frame, bins=100, density=True)
    plt.plot(bin_edges[1:],hist,lw=2)    
    plt.grid(True)
    plt.xlabel('Phase Deviation (degrees)')
    plt.ylabel('PDF')
    plt.title('Per frame stability')
    
    plt.subplot(2,2,4)

    dataplot= pha_normalized_per_frame.swapaxes(3,0).reshape(entry_defaults['NrampperTX'],-1)
    
    plt.plot(dataplot,'-')
    plt.grid(True)
    #plt.title('Phase Deviation (degrees)')
    plt.ylabel('Degrees')
    plt.xlabel('Across Ramps')
    plt.axis([0,entry_defaults['NrampperTX'],-20,20])
    
    plt.subplot(2,2,3)

    dataplot= pha_normalized_to_t0.reshape(Nframes,-1)

    plt.plot(dataplot,'-')
    plt.grid(True)
    #plt.title('Phase Deviation (degrees)')
    plt.ylabel('Degrees')
    plt.xlabel('Across Frames')
    plt.axis([0,Nframes,-180,180])
    
    f0.savefig(savefoldname+'cal\Phase_Stability.png',dpi=200)
    plt.show(block=False) 
    
    f2= plt.figure(plot_starting_no+2,figsize=(16,9))
    
    pha_normalized_per_frame_nomean= pha_normalized_per_frame-np.mean(pha_normalized_per_frame)
    hist, bin_edges = np.histogram(pha_normalized_per_frame_nomean, bins=10000, density=True)
    plt.plot(bin_edges[1:],hist,lw=2)
    plt.grid(True)
    plt.xlabel('Phase Deviation (degrees)')
    plt.ylabel('PDF')
    plt.title('Per frame stability. Sample size is '+str(pha_normalized_per_frame.size))
    plt.axis([-10,10,0,1]) # modified the y scale
    f2.savefig(savefoldname+'cal\Phase_Stability_Per_Frame_Histogram.png',dpi=600)
    plt.show(block=False) 
    
############################################
#   plotting magnitude
############################################
            
    f1= plt.figure(plot_starting_no+1,figsize=(16,9))
    
    plt.subplot(2,2,1)        

    hist, bin_edges = np.histogram(mag_normalized_to_t0, bins=100, density=True)
    plt.plot(bin_edges[1:],hist,lw=2)   
    plt.grid(True)
    plt.xlabel('Magnitude Deviation (dB20)')
    plt.ylabel('PDF')
    plt.title('All frame/long term stability')
    
    plt.subplot(2,2,2)

    hist, bin_edges = np.histogram(mag_normalized_per_frame, bins=100, density=True)
    plt.plot(bin_edges[1:],hist,lw=2) 
    plt.grid(True)
    plt.xlabel('Magnitude Deviation (dB20)')
    plt.ylabel('PDF')
    plt.title('Per frame stability')
    
    plt.subplot(2,2,4)
    dataplot= mag_normalized_per_frame.swapaxes(3,0).reshape(entry_defaults['NrampperTX'],-1)
    
    plt.plot(dataplot)
    plt.grid(True)
    #plt.title('Phase Deviation (degrees)')
    plt.ylabel('dB20')
    plt.xlabel('Across Ramps')
    plt.axis([0,entry_defaults['NrampperTX'],-10,10])
    
    plt.subplot(2,2,3)
    dataplot= mag_normalized_to_t0.reshape(Nframes,-1)
    
    plt.plot(dataplot)
    plt.grid(True)
    #plt.title('Phase Deviation (degrees)')
    plt.ylabel('dB20')
    plt.xlabel('Across Frames')
    plt.axis([0,Nframes,-10,10])
    
    f1.savefig(savefoldname+'cal\Mag_Stability.png',dpi=200)
    plt.show(block=False) 

    datan_t0= (datasliced/(datasliced[0,:,:,0][None,:,:,None])).reshape(Nframes,-1)    
    datan_perramp= (datasliced/(datasliced[:,:,:,0][:,:,:,None])).swapaxes(3,0).reshape(entry_defaults['NrampperTX'],-1)
    
    mag_dBm_t0= 10*np.log10(np.median(np.abs(datan_t0)**2,axis=1))
    mag_dBm_perramp= 10*np.log10(np.median(np.abs(datan_perramp)**2,axis=1))
    
    pha_deg_t0= np.rad2deg(np.median(np.angle(datan_t0),axis=1))
    pha_deg_ramp= np.rad2deg(np.median(np.angle(datan_perramp),axis=1))

    try:    
        if (entry_defaults['pMasterDataMode']=='1'):
            sts_master_data.dump_stability_masterdata(entry_defaults,mag_dBm_t0,pha_deg_t0,mag_dBm_perramp,pha_deg_ramp)
    except:
        json_fname= '.\\ui_defaults.json'
        entry_defaults= load_json_setting_with_inputfile(json_fname)        
        print('master status is: ',entry_defaults['pMasterDataMode'])
        if (entry_defaults['pMasterDataMode']=='1'):
            sts_master_data.dump_stability_masterdata(entry_defaults,mag_dBm_t0,pha_deg_t0,mag_dBm_perramp,pha_deg_ramp)

    return


def compute_summary(alldata,allstd,Nframes,telapsed,entry_defaults):

#    allstd= [np.std(pha_normalized_to_t0),np.std(mag_normalized_to_t0),np.std(pha_normalized_per_frame),np.std(mag_normalized_per_frame)]
    
    summary_dict={}
    summary_dict['SampleSize']= alldata[0].size
    summary_dict['std_phase(degrees)_across_frames']= allstd[0]
    summary_dict['std_magnitude(dB)_across_frames']= allstd[1]
    summary_dict['std_phase(degrees)_across_ramps']= allstd[2]
    summary_dict['std_magnitude(dB)_across_ramps']= allstd[3]
    summary_dict['No of Ramps']= entry_defaults['NrampperTX']
    summary_dict['No of Frames']= Nframes
    summary_dict['Total time (ms) along Ramps']= np.float(entry_defaults['pRamptoRampus'])*entry_defaults['NrampperTX']/1000
    summary_dict['Total time along Frames (s)']= telapsed
                
    return summary_dict


def plot_phasemag_stability(foldname,status_key,folder_list):
    
    datasliced,Nframes,savefoldname,telapsed,entry_defaults= load_stability_data(status_key,foldname,folder_list)
    
    print(telapsed)
        
    alldata= extract_magphase_data(datasliced)
    allhist,allstd= compute_histograms(alldata)
    summary_dict= compute_summary(alldata,allstd,Nframes,telapsed,entry_defaults)    
    gen_stability_plots(alldata,allhist,allstd,3000,savefoldname,'mag',entry_defaults,Nframes)
    gen_stability_plots(alldata,allhist,allstd,3001,savefoldname,'pha',entry_defaults,Nframes)
    dump_stability_to_xls(datasliced,allhist,entry_defaults,Nframes,summary_dict)

    print(summary_dict)
    
    return


def plot_batch_tx_mode_patterns(foldname):

    plt.close('all')
    
    plot_starting_no= 193085132
    
#    foldname= 'C:\\Users\\User\\Documents\\steradian\\drive_data\\AtS_verB_Mast\\'
    
    json_fname= foldname+'ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)
        
    labelx= entry_defaults['iterlist_labels']
    Nlabel= len(labelx)
    
    patun= np.load(foldname+'pat\\'+'pat_fulldata_unnormalized.npy')
    patno= np.load(foldname+'pat\\'+'pat_fulldata.npy')
    patno= patno-np.amax(patno,axis=(0,1))[None,None,:]
    
    
    ########################################
    # Pattern max across cases:
    ########################################
    
    pmax= np.amax(patun,axis=(0,1))
    
    fig1= plt.figure(plot_starting_no,figsize=(16,9))
    plt.plot(pmax,'mo',ms= 14,alpha=0.4)
    for i in range(Nlabel):
        plt.text(i,pmax[i],labelx[i],horizontalalignment='center',rotation=30)
    plt.grid(True)
    fig1.savefig(foldname+'pat\\max_across_cases.png')
    plt.show(block=False) 
        
    ########################################
    # 4 Pattern/page plotting:
    ########################################
    
    Nplots= np.ceil(Nlabel/4).astype('int')
        
    for i in range(Nplots):
        fig2= plt.figure(plot_starting_no+i+1,figsize=(16,9))
        
        remx= Nlabel-4*i
        
        if (remx<4):
            jmax= remx
        else:
            jmax= 4
                    
        for j in range(jmax):
            plt.subplot(2,2,j+1)
            print('Case ',i,j)
            k = 4*i+j        
            plt.title(labelx[k]+' Max '+str(pmax[k].round(1)),fontsize=9)
            cax= plt.imshow(patno[:,:,k],cmap='jet',vmin=-10,vmax=0,extent=[-entry_defaults['Azmax'],+entry_defaults['Azmax'],-entry_defaults['Elmax'],entry_defaults['Elmax']])
            cbar = plt.colorbar(cax,orientation='horizontal')
        fig2.savefig(foldname+'pat\\tx_mode_patterns_'+str(i)+'.png')
        plt.show(block=False) 


    json_fname= '.\\ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)        
    print('master status is: ',entry_defaults['pMasterDataMode'])
    if (entry_defaults['pMasterDataMode']=='1'):
        sts_master_data.dump_txmodepatvar_masterdata(entry_defaults,pmax,labelx)

    return


def plot_batch_tx_mode_patterns_cutview(foldname):

    import matplotlib as mpl

    label_size = 8
    mpl.rcParams['xtick.labelsize'] = label_size 
    mpl.rcParams['ytick.labelsize'] = label_size 
    plt.close('all')
    
    plot_starting_no= 153005300
    
#    foldname= 'C:\\Users\\User\\Documents\\steradian\\drive_data\\AtS_verB_Mast\\'
    
    json_fname= foldname+'ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)

    Azlist= np.linspace(-entry_defaults['Azmax'],+entry_defaults['Azmax'],entry_defaults['Naz'])
    Ellist= np.linspace(-entry_defaults['Elmax'],+entry_defaults['Elmax'],entry_defaults['Nel'])
    
        
    labelx= entry_defaults['iterlist_labels']
    Nlabel= len(labelx)
    
    patun= np.load(foldname+'pat\\'+'pat_fulldata_unnormalized.npy')
#    patno= np.load(foldname+'pat\\'+'pat_fulldata.npy')
    pmax= np.amax(patun,axis=(0,1))

    patno= patun-pmax[None,None,:]
    
    np.save('patno.npy',patno)
            
    ########################################
    # 4 Pattern/page plotting:
    ########################################
    
    Nplots= np.ceil(Nlabel/4).astype('int')

    azinxplt= np.array([1,2,5,6])
    elinxplt= np.array([3,4,7,8])

    OSR= 10
    pdBc= 6
    vlineaz,hlineaz,gaz,Azlistf,BWaz,BCaz= compute_bw_sll_txbatch(patno[entry_defaults['Nel']//2,:,:],OSR,pdBc,entry_defaults['Azmax'],Azlist,entry_defaults['Naz'])
    vlineel,hlineel,gel,Ellistf,BWel,BCel= compute_bw_sll_txbatch(patno[:,entry_defaults['Naz']//2,:],OSR,pdBc,entry_defaults['Elmax'],Ellist,entry_defaults['Nel'])

    vlineazs= Azlistf[vlineaz]
    vlineels= Ellistf[vlineel]
            
    for i in range(Nplots):
        fig2= plt.figure(plot_starting_no+i+1,figsize=(16,9))
        
        remx= Nlabel-4*i
        
        if (remx<4):
            jmax= remx
        else:
            jmax= 4
        
        azsel= azinxplt[0:jmax]
        elsel= elinxplt[0:jmax]
                    
        for j in range(jmax):
            plt.subplot(4,2,azsel[j])
            print('Az - Case ',i,j)
            k = 4*i+j           
            plt.title('Az '+labelx[k]+' Max '+str(pmax[k].round(1)),fontsize=8)            
            plt.plot(Azlist,patno[entry_defaults['Nel']//2,:,k],'-bo',lw=2)
            plt.grid(True)
            plt.axis([-entry_defaults['Azmax'],+entry_defaults['Azmax'],-15,1])
            #plt.xlabel('Az angle',fontsize=8,va='center',alpha=0.4)
            plt.axvline(vlineazs[k,0],lw=2,color='m',alpha=0.5)
            plt.axvline(vlineazs[k,1],lw=2,color='m',alpha=0.5)
            plt.axvline(vlineazs[k,2],lw=2,color='m',alpha=0.5)
            plt.axhline(hlineaz[k,0],lw=2,color='c',alpha=0.5)
            plt.axhline(hlineaz[k,1],lw=2,color='c',alpha=0.5)
    
        for j in range(jmax):
            plt.subplot(4,2,elsel[j])
            print('El  - Case ',i,j)
            k = 4*i+j           
            plt.title('El '+labelx[k]+' Max '+str(pmax[k].round(1)),fontsize=8)            
            plt.plot(Ellist,patno[:,entry_defaults['Naz']//2,k],'-ro',lw=2)
            plt.grid(True)
#            plt.axis([-entry_defaults['Elmax'],+entry_defaults['Elmax'],-15,0])
            plt.axis([-entry_defaults['Azmax'],+entry_defaults['Azmax'],-15,1])
            #plt.xlabel('El angle',fontsize=8,va='center',alpha=0.4)
            plt.axvline(vlineels[k,0],lw=2,color='m',alpha=0.5)
            plt.axvline(vlineels[k,1],lw=2,color='m',alpha=0.5)
            plt.axvline(vlineels[k,2],lw=2,color='m',alpha=0.5)
            plt.axhline(hlineel[k,0],lw=2,color='c',alpha=0.5)
            plt.axhline(hlineel[k,1],lw=2,color='c',alpha=0.5)
            
        fig2.savefig(foldname+'pat\\tx_mode_patterns_cutview__'+str(i)+'.png')
        plt.show(block=False) 

    fig3= plt.figure(plot_starting_no+i+1000,figsize=(17,9))

    inx= np.arange(Nlabel)

    plt.subplot(2,1,1)
    plt.plot(inx,BWaz,'-mo')
    plt.xticks(inx,entry_defaults['iterlist_labels'],rotation='vertical')
    plt.title('+/-Az Beamwidth (Degrees) at '+str(pdBc)+' dBc',fontsize=8)
    plt.grid(True)
    plt.axis([0,inx[-1],0,90])

    plt.subplot(2,1,2)
    plt.plot(inx,BCaz,'-bo')
    plt.xticks(inx,entry_defaults['iterlist_labels'],rotation='vertical')
    plt.title('Az Beam Center (Degrees)',fontsize=8)
    plt.legend(['Az Beam Center (Degrees)'],fontsize=8)
    plt.grid(True)
    plt.axis([0,inx[-1],-20,+20])

    fig3.savefig(foldname+'pat\\tx_azmode_BW_BC.png')
    plt.show(block=False) 

    fig4= plt.figure(plot_starting_no+i+1001,figsize=(17,9))

    plt.subplot(2,1,1)
    plt.plot(inx,BWel,'-mo')
    plt.xticks(inx,entry_defaults['iterlist_labels'],rotation='vertical')
    plt.title('+/-El Beamwidth (Degrees) at '+str(pdBc)+' dBc',fontsize=8,color='g')
    plt.legend(['+/-El Beamwidth (Degrees) at '+str(pdBc)+' dBc'],fontsize=8)
    plt.grid(True)
    plt.axis([0,inx[-1],0,30])

    plt.subplot(2,1,2)
    plt.plot(inx,BCel,'-bo')
    plt.xticks(inx,entry_defaults['iterlist_labels'],rotation='vertical')
    plt.title('El Beam Center (Degrees)',fontsize=8,color='c')    
    plt.legend(['El Beam Center (Degrees)'],fontsize=8)    
    plt.grid(True)
    plt.axis([0,inx[-1],-20,+20])
    
    fig4.savefig(foldname+'pat\\tx_elmode_BW_BC.png')
    plt.show(block=False) 

    Naz= entry_defaults['Naz']
    Nel= entry_defaults['Nel']

    json_fname= '.\\ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)        
    print('master status is: ',entry_defaults['pMasterDataMode'])
    if (entry_defaults['pMasterDataMode']=='1'):
        sts_master_data.dump_txmodepatandbwbc_masterdata(entry_defaults,BWaz,BCaz,BWel,BCel,patno,Naz,Nel,Azlist,Ellist,labelx)
        
    return


def dump_A_beta_wrapper(base_name):

    json_fname= base_name+'ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)

    positioner_motion_list= ['ElZigZag-->Az','AzZigZag-->El','AzOneway-->El']
    
    if   (entry_defaults['pPatMode']==positioner_motion_list[0]):    
        Amatc,Pmat= dump_A_beta(base_name)
    elif (entry_defaults['pPatMode']==positioner_motion_list[1]):
        Amatc,Pmat= dump_A_AzZigZag(base_name)       
    elif (entry_defaults['pPatMode']==positioner_motion_list[2]):
        Amatc,Pmat= dump_A_AzOneway(base_name)
    
    return Amatc,Pmat


def dump_A_beta(base_name):
    
    print('I am in the new dump function 0511')

    raw_data_path,cal_data_path,Naz,Nel,Azmax,Elmax,Nramp,Nsamp,Nrx,Nframes,Nrbins,NrampperTX,fwkey,Ntx= load_json_ext_vars(base_name)

    Nsen= Ntx*Nrx
    
    raw_data_folder= base_name+'raw_data'+'\\'
    cal_data_folder= base_name+'cal'+'\\'

    count=0
    Amat= np.zeros((Naz,Nel,Nsen),dtype='complex64')
    Pmat= np.zeros((Naz,Nel,Nsen),dtype='float32')
    
    for i in range(Naz):
        zdata= np.zeros((Nel,Nsen),dtype='complex64')
        pdata= np.zeros((Nel,Nsen),dtype='float32')
        
        for j in range(Nel):
            xff= np.load(raw_data_folder+'Radar_Data_'+str(count)+'_'+str(0)+'.npy')                
            xpp= xff.reshape(-1,Nramp,Nrx).swapaxes(2,1).reshape(-1,Nrx,Ntx,NrampperTX) #range, rx, tx, ramp                    

            xdata= np.fft.fft(xpp,axis=3)[:,:,:,0]
            mdata= np.mean(np.abs(xpp)**2,axis=3) # test to see not doing complex helps with nulls:  #range, rx, tx
                        
            ydata= xdata.swapaxes(2,1).reshape(-1,Nsen)
            en= np.linalg.norm(ydata,axis=1)
            maxinx= np.argmax(en)
            zdata[j,:]= ydata[maxinx,:]

            ydata= mdata.swapaxes(2,1).reshape(-1,Nsen)
            en= np.linalg.norm(ydata,axis=1)
            maxinx= np.argmax(en)
            pdata[j,:]= ydata[maxinx,:]
            
            print(count,)              
            count +=1
        
        if (np.mod(i,2)==0):
            Amat[i,:,:]= zdata
            Pmat[i,:,:]= pdata
            
        elif (np.mod(i,2)==1):
            Amat[i,:,:]= np.flipud(zdata)
            Pmat[i,:,:]= np.flipud(pdata)
    
    # fixing the bore sight cal
    
    calpha= np.exp(-1j*np.angle(Amat[(Naz-1)//2,(Nel-1)//2,:]))
    
    Amatc= calpha[None,None,:]*Amat  
          
    np.save(cal_data_folder+'A_mat.npy', Amatc)
    np.save(cal_data_folder+'P_mat.npy', Pmat)
    
    np.save(cal_data_folder+'cal_mat_flat.npy', calpha)

    ###########################################
    # Cal Dump Format for C code
    ###########################################

    np.savetxt(cal_data_folder+'cal_coeff.txt',calpha.view(float).reshape(-1, 2),delimiter=',',fmt='%10.6f')
        
    return Amatc,Pmat


def dump_A_AzZigZag(base_name):

    raw_data_path,cal_data_path,Naz,Nel,Azmax,Elmax,Nramp,Nsamp,Nrx,Nframes,Nrbins,NrampperTX,fwkey,Ntx= load_json_ext_vars(base_name)

    Nsen= Ntx*Nrx
    
    raw_data_folder= base_name+'raw_data'+'\\'
    cal_data_folder= base_name+'cal'+'\\'

    count=0
    Amat= np.zeros((Naz,Nel,Nsen),dtype='complex64')
    Pmat= np.zeros((Naz,Nel,Nsen),dtype='float32')
    
    for i in range(Nel):
        zdata= np.zeros((Naz,Nsen),dtype='complex64')
        pdata= np.zeros((Naz,Nsen),dtype='float32')
        
        for j in range(Naz):
            xdat= np.zeros((Nframes,Nrbins,Nrx,Ntx),dtype='complex64')
            mdat= np.zeros((Nframes,Nrbins,Nrx,Ntx),dtype='float32') # test to see not doing complex helps with nulls:  #range, rx, tx

            for k in range(Nframes):
                xff= np.load(raw_data_folder+'Radar_Data_'+str(count)+'_'+str(k)+'.npy')                
                xpp= xff.reshape(-1,Nramp,Nrx).swapaxes(2,1).reshape(-1,Nrx,Ntx,NrampperTX) #range, rx, tx, ramp                    
                xdat[k,:,:,:]= np.fft.fft(xpp,axis=3)[:,:,:,0]
                mdat[k,:,:,:]= np.mean(np.abs(xpp)**2,axis=3) # test to see not doing complex helps with nulls:  #range, rx, tx
            
            xdata= np.fft.fft(xdat,axis=0)[0,:,:,:]
            mdata= np.mean(mdat,axis=0) #frame,range, rx, tx
            
            ydata= xdata.swapaxes(2,1).reshape(-1,Nsen)
            en= np.linalg.norm(ydata,axis=1)
            maxinx= np.argmax(en)
            zdata[j,:]= ydata[maxinx,:]

            ydata= mdata.swapaxes(2,1).reshape(-1,Nsen)
            en= np.linalg.norm(ydata,axis=1)
            maxinx= np.argmax(en)
            pdata[j,:]= ydata[maxinx,:]
            
            print(count,)              
            count +=1
        
        if (np.mod(i,2)==0):
            Amat[:,i,:]= zdata
            Pmat[:,i,:]= pdata
            
        elif (np.mod(i,2)==1):
            Amat[:,i,:]= np.flipud(zdata)
            Pmat[:,i,:]= np.flipud(pdata)
    
    # fixing the bore sight cal
    
    calpha= np.exp(-1j*np.angle(Amat[(Naz-1)//2,(Nel-1)//2,:]))
    
    Amatc= calpha[None,None,:]*Amat  
          
    np.save(cal_data_folder+'A_mat.npy', Amatc)
    np.save(cal_data_folder+'P_mat.npy', Pmat)
    
    np.save(cal_data_folder+'cal_mat_flat.npy', calpha)

    ###########################################
    # Cal Dump Format for C code
    ###########################################

    np.savetxt(cal_data_folder+'cal_coeff.txt',calpha.view(float).reshape(-1, 2),delimiter=',',fmt='%10.6f')
        
    return Amatc,Pmat


def dump_A_AzOneway(base_name):

    raw_data_path,cal_data_path,Naz,Nel,Azmax,Elmax,Nramp,Nsamp,Nrx,Nframes,Nrbins,NrampperTX,fwkey,Ntx= load_json_ext_vars(base_name)

    Nsen= Ntx*Nrx
    
    raw_data_folder= base_name+'raw_data'+'\\'
    cal_data_folder= base_name+'cal'+'\\'

    count=0
    Amat= np.zeros((Naz,Nel,Nsen),dtype='complex64')
    Pmat= np.zeros((Naz,Nel,Nsen),dtype='float32')
    
    for i in range(Nel):
        zdata= np.zeros((Naz,Nsen),dtype='complex64')
        pdata= np.zeros((Naz,Nsen),dtype='float32')
        
        for j in range(Naz):
            xdat= np.zeros((Nframes,Nrbins,Nrx,Ntx),dtype='complex64')
            mdat= np.zeros((Nframes,Nrbins,Nrx,Ntx),dtype='float32') # test to see not doing complex helps with nulls:  #range, rx, tx

            for k in range(Nframes):
                xff= np.load(raw_data_folder+'Radar_Data_'+str(count)+'_'+str(k)+'.npy')                
                xpp= xff.reshape(-1,Nramp,Nrx).swapaxes(2,1).reshape(-1,Nrx,Ntx,NrampperTX) #range, rx, tx, ramp                    
                xdat[k,:,:,:]= np.fft.fft(xpp,axis=3)[:,:,:,0]
                mdat[k,:,:,:]= np.mean(np.abs(xpp)**2,axis=3) # test to see not doing complex helps with nulls:  #range, rx, tx
            
            xdata= np.fft.fft(xdat,axis=0)[0,:,:,:]
            mdata= np.mean(mdat,axis=0) #frame,range, rx, tx
            
            ydata= xdata.swapaxes(2,1).reshape(-1,Nsen)
            en= np.linalg.norm(ydata,axis=1)
            maxinx= np.argmax(en)
            zdata[j,:]= ydata[maxinx,:]

            ydata= mdata.swapaxes(2,1).reshape(-1,Nsen)
            en= np.linalg.norm(ydata,axis=1)
            maxinx= np.argmax(en)
            pdata[j,:]= ydata[maxinx,:]
            
            print(count,)              
            count +=1

            Amat[:,i,:]= zdata
            Pmat[:,i,:]= pdata
            
    # fixing the bore sight cal
    
    calpha= np.exp(-1j*np.angle(Amat[(Naz-1)//2,(Nel-1)//2,:]))
    
    Amatc= calpha[None,None,:]*Amat  
          
    np.save(cal_data_folder+'A_mat.npy', Amatc)
    np.save(cal_data_folder+'P_mat.npy', Pmat)
    
    np.save(cal_data_folder+'cal_mat_flat.npy', calpha)

    ###########################################
    # Cal Dump Format for C code
    ###########################################

    np.savetxt(cal_data_folder+'cal_coeff.txt',calpha.view(float).reshape(-1, 2),delimiter=',',fmt='%10.6f')
        
    return Amatc,Pmat


def compute_SLL(x):

    Ncases= x.shape[0]
    Nangle= x.shape[1]
    
    inx= np.argmax(x,axis=1)
    
    SLL= np.zeros(Ncases)
    
    for i in range(Ncases):
        
        if ( (inx[i]!=0) & (inx[i]!= Nangle-1) ): 
            dataR=x[i,inx[i]:]
            inxR= argrelextrema(dataR,np.greater,order=2)[0]
            
            if (len(inxR)!=0):
                SLLR= np.amax(dataR[inxR])
            else:
                SLLR= -100
                    
            dataL=x[i,0:inx[i]]
            inxL= argrelextrema(dataL,np.greater,order=2)[0]
    
            if (len(inxL)!=0):
                SLLL= np.amax(dataL[inxL]) 
            else:
                SLLL= -100
           
            SLL[i]= max(SLLL,SLLR)
    
        else:
            dataL=x[i,0:]
            inxL= argrelextrema(dataL,np.greater,order=2)[0]
    
            if (len(inxL)!=0):
                SLLL= np.amax(dataL[inxL]) 
            else:
                SLLL= -100
                
            SLL[i]= SLLL    

    return SLL


def verify_A_elevation(base_name,Amatc):

    raw_data_path,cal_data_path,Naz,Nel,Azmax,Elmax,Nramp,Nsamp,Nrx,Nframes,Nrbins,NrampperTX,fwkey,Ntx= load_json_ext_vars(base_name)

    cal_data_folder= base_name+'cal'+'\\'
    
    A= np.load(cal_data_folder+'A_mat.npy')
    
    txselR= np.array([0,3,4])
    txselL= np.array([1,2,5])
    
    Ntxcases= txselR.size
    
    data= np.zeros((Naz,Nel,16,Ntxcases),dtype='complex64')
    
    for j in range(2):    
        for i in range(Ntxcases):
            if (j==0):
                txsel= txselL[i]
            else:
                txsel= txselR[i]
                
            B= A[:,:,0+txsel*16:16+txsel*16]    
            data[:,:,:,i]= B
              
        fsel= 1/1.235 # At&S 1p1 board
        Niter= 30
        data_el= data.reshape(-1,3,order='C')
        faoa_az,temp1,temp2= sts_spectral_estimation.extract_single_dominant_aoa_freq(data_el,fsel,Niter)
        angest= np.rad2deg(np.arcsin(faoa_az)).reshape(Naz,Nel,16)
        
        points = [(0, -Elmax-1), (Nel-1, Elmax-1), (Nel-1, Elmax+1), (0, -Elmax+1), (0, -Elmax-1)]
        spec_az = plt.Polygon(points, closed=True, fill=None, lw=4, edgecolor='m')
        spec_az2 = plt.Polygon(points, closed=True, fill=None, lw=4, edgecolor='m')
        spec_az3 = plt.Polygon(points, closed=True, fill=None, lw=4, edgecolor='m')
        
        points = [(0, -Elmax), (Naz-1, -Elmax), (Naz-1, Elmax), (0, Elmax), (0, -Elmax)]
        spec_el = plt.Polygon(points, closed=True, fill=None, lw=4, edgecolor='m')
        
        kayverif1= plt.figure(10001+j,figsize=(16,9))
        
        ax1=plt.subplot(2,2,1)
        plt.title('Elevation AoA - Azimuth movement',fontsize=10)
        plt.plot(angest[:,:,0],'-o',alpha=0.5)
        plt.grid(True)
        ax1.add_patch(spec_el)
        plt.xlabel('Azimuth locations: 0 to '+str(Naz))
        plt.ylabel('Degrees')
        plt.axis([-1,Naz+1,-Elmax-4,Elmax+4])  
        
        ax2= plt.subplot(2,2,2)
        plt.title('Elevation AoA - Elevation movement, at bore sight',fontsize=10)
        plt.plot(angest[Naz//2,:,:],'-o',alpha=0.5)
        plt.grid(True)
        ax2.add_patch(spec_az)
        plt.xlabel('Elevation locations: 0 to '+str(Nel))
        plt.ylabel('Degrees')
        plt.axis([-1,Nel+1,-Elmax-5,Elmax+5])  
        
        ax3= plt.subplot(2,2,3)
        plt.title('Elevation AoA - Elevation movement, +Fov edge',fontsize=10)
        plt.plot(angest[0,:,:],'-o',alpha=0.5)
        plt.grid(True)
        ax3.add_patch(spec_az2)
        plt.xlabel('Elevation locations: 0 to '+str(Nel))
        plt.ylabel('Degrees')    
        plt.axis([-1,Nel+1,-Elmax-5,Elmax+5])  
        
        ax4= plt.subplot(2,2,4)
        plt.title('Elevation AoA - Elevation movement, -Fov edge',fontsize=10)
        plt.plot(angest[-1,:,:],'-o',alpha=0.5)
        plt.grid(True)
        ax4.add_patch(spec_az3)
        plt.xlabel('Elevation locations: 0 to '+str(Nel))
        plt.ylabel('Degrees')
        plt.axis([-1,Nel+1,-Elmax-5,Elmax+5])    
        
        kayverif1.savefig(cal_data_folder+'aoa_elevation_verif_'+str(j)+'.png',dpi=600)
    
    return


def verify_A_wrapper(base_name): # latest Amat verification code

    Nangles= 5

    #base_name= 'C:\\Users\\User\\Documents\\steradian\\documents\\visteon\\measured_data\\40_1_10_1_bigCR\\'


    raw_data_path,cal_data_path,Naz,Nel,Azmax,Elmax,Nramp,Nsamp,Nrx,Nframes,Nrbins,NrampperTX,fwkey,Ntx= load_json_ext_vars(base_name)

    json_fname= base_name+'ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)
    
    ####################################
    #    FFT spectrum verification
    ####################################
    
    Nskip= (Naz-1)//(Nangles-1)    
    Azang= np.linspace(-Azmax,Azmax,Naz)
    Azang_verif= np.linspace(-Azmax,Azmax,Nangles)    
            
    Nfft= 2048 # No of FFT / fine points
    
    if (entry_defaults['pFWSelection']=='SRIR256_1p7'):
        Nsen1= 44 # No of sensors
        Nsen2= 74 # No of sensors        
    elif (entry_defaults['pFWSelection']=='SRIR144'):
        Nsen1= 28 # No of sensors
        Nsen2= 42 # No of sensors
            
    Nite= 10 # No of iterations for IAA
    dlambda=0.56
    
    spobj16= spest(Nsen1,Nfft,Nite,dlambda) # spectral estimator object creation
    spobj32= spest(Nsen2,Nfft,Nite,dlambda) # spectral estimator object creation
    fsig16= spobj16.gen_input_test_case_singletarget(Azmax,Nangles)
    fsig32= spobj32.gen_input_test_case_singletarget(Azmax,Nangles)
    
    ####################################
    #    FFT spectrum verification
    ####################################
    
    cal_data_folder= base_name+'cal'+'\\'
    
    # re-ordering the RX per IC
    Amatc= np.load(base_name+'cal\\A_mat.npy')
    
    Amat4d= Amatc.reshape(Naz,Nel,entry_defaults['Ntx'],entry_defaults['Nrx'])
    irx_reorder= np.tile(np.flipud(np.arange(4)),4)+np.repeat(np.arange(4),4)*4

    if (entry_defaults['pFWSelection']=='SRIR256_1p7'):
        tx_order= np.array([0,2,4,5,6,7,8,9,10,11,12])+12
    elif (entry_defaults['pFWSelection']=='SRIR144'):
        tx_order= np.array([6,5,4,3,2,1,0])+7
        
    Amatn= Amat4d[:,:,:,irx_reorder][:,:,tx_order,:]
        
    fsel= 1/0.52 # 0.56
    Niter= 30

    if (entry_defaults['pFWSelection']=='SRIR256_1p7'):    
        data_az1= Amatn[:,:,:,4:8].reshape(Naz,Nel,-1).reshape(Naz*Nel,-1,order='C')
        data_az2= Amatn[:,:,:,12:].reshape(Naz,Nel,-1).reshape(Naz*Nel,-1,order='C')
        data_azx= np.hstack((data_az2,data_az1[:,-30:]))
    elif (entry_defaults['pFWSelection']=='SRIR144'):
        data_az1= Amatn[:,:,:,4:8].reshape(Naz,Nel,-1).reshape(Naz*Nel,-1,order='C')
        data_az2= Amatn[:,:,:,8:12].reshape(Naz,Nel,-1).reshape(Naz*Nel,-1,order='C')
        data_azx= np.hstack((data_az1,data_az2[:,-14:]))
    
    data_azx= data_azx/np.abs(data_azx)
    data_az1= data_az1/np.abs(data_az1)

    #   AoA accuracy with 16 RX
            
    faoa_az,temp1,temp2= sts_spectral_estimation.extract_single_dominant_aoa_freq(data_az1,fsel,Niter)
    
    angest= np.rad2deg(np.arcsin(faoa_az)).reshape(Naz,Nel)
    
    points = [(0, -Azmax-5), (Naz-1, Azmax-5), (Naz-1, Azmax+5), (0, -Azmax+5), (0, -Azmax-5)]
    spec_az = plt.Polygon(points, closed=True, fill=None, lw=4, edgecolor='m')
    
    points = [(0, -Azmax), (Nel-1, -Azmax), (Nel-1, Azmax), (0, Azmax), (0, -Azmax)]
    spec_el = plt.Polygon(points, closed=True, fill=None, lw=4, edgecolor='m')
    
    kayverif1= plt.figure(10001,figsize=(16,9))
    ax1= plt.subplot(1,2,1)
    plt.title('Azimuth AoA - Azimuth movement')
    #    angest= np.rad2deg(np.arcsin(pdiff/np.pi))
    plt.plot(angest,'-o',alpha=0.5)
    plt.grid(True)
    ax1.add_patch(spec_az)
    plt.xlabel('Azimuth locations: 0 to '+str(Naz))
    plt.ylabel('Degrees')
    ax2= plt.subplot(1,2,2)
    plt.title('Azimuth AoA - Elevation movement')
    plt.plot(angest.T,'-o',alpha=0.5)
    plt.grid(True)
    ax2.add_patch(spec_el)
    plt.xlabel('Elevation locations: 0 to '+str(Nel))
    plt.ylabel('Degrees')
    plt.show(block=False) 

    angest_small= np.copy(angest)
    
    #   AoA accuracy with 32 RX
    
    faoa_az,temp1,temp2= sts_spectral_estimation.extract_single_dominant_aoa_freq(data_azx,fsel,Niter)
    
    angest= np.rad2deg(np.arcsin(faoa_az)).reshape(Naz,Nel)
    
    points = [(0, -Azmax-5), (Naz-1, Azmax-5), (Naz-1, Azmax+5), (0, -Azmax+5), (0, -Azmax-5)]
    spec_az = plt.Polygon(points, closed=True, fill=None, lw=4, edgecolor='m')
    
    points = [(0, -Azmax), (Nel-1, -Azmax), (Nel-1, Azmax), (0, Azmax), (0, -Azmax)]
    spec_el = plt.Polygon(points, closed=True, fill=None, lw=4, edgecolor='m')
    
    kayverif2= plt.figure(10002,figsize=(16,9))
    ax1= plt.subplot(1,2,1)
    plt.title('Azimuth AoA - Azimuth movement')
    #    angest= np.rad2deg(np.arcsin(pdiff/np.pi))
    plt.plot(angest,'-o',alpha=0.5)
    plt.grid(True)
    ax1.add_patch(spec_az)
    plt.xlabel('Azimuth locations: 0 to '+str(Naz))
    plt.ylabel('Degrees')
    ax2= plt.subplot(1,2,2)
    plt.title('Azimuth AoA - Elevation movement')
    plt.plot(angest.T,'-o',alpha=0.5)
    plt.grid(True)
    ax2.add_patch(spec_el)
    plt.xlabel('Elevation locations: 0 to '+str(Nel))
    plt.ylabel('Degrees')
    plt.show(block=False) 

    angest_large= np.copy(angest)
    
    kayverif1.savefig(cal_data_folder+'aoa_verif1.png')
    kayverif2.savefig(cal_data_folder+'aoa_verif2.png')
    
    #   measured array response
    
    spectra_fft_16= spobj16.fft_method_dev(data_az1)
    spectra_fft_16rs= spectra_fft_16.reshape(Naz,Nel,-1,order='C')
    spectra_fft_16rs= spectra_fft_16rs - np.amax(spectra_fft_16rs,axis=2)[:,:,None]
    
    spectra_fft_32= spobj32.fft_method_dev(data_azx)
    spectra_fft_32rs= spectra_fft_32.reshape(Naz,Nel,-1,order='C')
    spectra_fft_32rs= spectra_fft_32rs - np.amax(spectra_fft_32rs,axis=2)[:,:,None]
    
    #   ideal array response
    
    spectra_fft_16= spobj16.fft_method_dev(fsig16)
    spectra_fft_16_ideal= spectra_fft_16 - np.amax(spectra_fft_16,axis=1)[:,None]
    
    spectra_fft_32= spobj32.fft_method_dev(fsig32)
    spectra_fft_32_ideal= spectra_fft_32 - np.amax(spectra_fft_32,axis=1)[:,None]
    
    arraypat= plt.figure(10003,figsize=(17,11))
    
    for i in range(Nangles):
        plt.subplot(2,Nangles,1+i)
        plt.plot(spobj16.faxis,spectra_fft_16rs[Nskip*i,Nel//2,:],color='r',lw=3,alpha=0.5)
        plt.title('16 sensor: Target at Az= '+str(Azang_verif[i]),fontsize=8)
        plt.grid(True)
        plt.axis([-60,60,-20,5])
        plt.axhline(-3,color='c')
        meas_sp= spectra_fft_16rs[Nskip*i,Nel//2,:]
        x= np.argsort(np.abs(meas_sp+3))[0:2]
        plt.axvline(spobj16.faxis[x[0]])
        plt.axvline(spobj16.faxis[x[1]])
        bw_3dBpp= np.abs(spobj32.faxis[x[0]]-spobj32.faxis[x[1]])
        plt.legend(['3dBpp BW= '+str(bw_3dBpp.round(2))+'deg'])
        
        plt.subplot(2,Nangles,1+i+Nangles)
        plt.plot(spobj32.faxis,spectra_fft_32rs[Nskip*i,Nel//2,:],color='r',lw=3,alpha=0.5)
        plt.title('16 RX X 2 TX= 32 sensor: Target at Az= '+str(Azang_verif[i]),fontsize=8)
        plt.grid(True)
        plt.axis([-60,60,-20,5])
        plt.axhline(-3,color='c')
        meas_sp= spectra_fft_32rs[Nskip*i,Nel//2,:]
        x= np.argsort(np.abs(meas_sp+3))[0:2]
        plt.axvline(spobj32.faxis[x[0]])
        plt.axvline(spobj32.faxis[x[1]])        
        bw_3dBpp= np.abs(spobj32.faxis[x[0]]-spobj32.faxis[x[1]])
        plt.legend(['3dBpp BW= '+str(bw_3dBpp.round(2))+'deg'])
    
        plt.subplot(2,Nangles,1+i) # ideal
        plt.plot(spobj16.faxis,spectra_fft_16_ideal[i,:],'-',color='b',lw=3,alpha=0.5)
    
        plt.subplot(2,Nangles,1+i+Nangles) # ideal
        plt.plot(spobj32.faxis,spectra_fft_32_ideal[i,:],'-',color='b',lw=3,alpha=0.5)
    plt.show(block=False)     
    arraypat.savefig(cal_data_folder+'array_pattern.png',dpi=300)
    
    #   3dB BW vs azumuth angle
    
    BW_across_Az1= np.zeros(Naz)
    for i in range(Naz):
        meas_sp= spectra_fft_16rs[i,Nel//2,:]
        x= np.argsort(np.abs(meas_sp+3))[0:2]
        plt.axvline(spobj16.faxis[x[0]])
        plt.axvline(spobj16.faxis[x[1]])
        bw_3dBpp= np.abs(spobj32.faxis[x[0]]-spobj32.faxis[x[1]])
        BW_across_Az1[i]= bw_3dBpp
        print(i,bw_3dBpp)
    
    BW_across_Az2= np.zeros(Naz)
    for i in range(Naz):
        meas_sp= spectra_fft_32rs[i,Nel//2,:]
        x= np.argsort(np.abs(meas_sp+3))[0:2]
        plt.axvline(spobj16.faxis[x[0]])
        plt.axvline(spobj16.faxis[x[1]])
        bw_3dBpp= np.abs(spobj32.faxis[x[0]]-spobj32.faxis[x[1]])
        BW_across_Az2[i]= bw_3dBpp
        print(i,bw_3dBpp)
    
    kayverif3= plt.figure(10004,figsize=(16,9))

    SLL16= compute_SLL(spectra_fft_16rs[:,Nel//2,:])
    SLL32= compute_SLL(spectra_fft_32rs[:,Nel//2,:])
    
    data= np.vstack((BW_across_Az1,BW_across_Az2)).T
    target= np.mean(data[Naz//2-2:Naz//2+3,:],axis=0)/np.cos(np.deg2rad(Azang[:,None]))

    plt.subplot(1,2,1)    
    plt.plot(Azang,data,'o')
    plt.plot(Azang,target,lw=3,alpha=0.5)
    plt.grid(True)
    plt.legend(['44 el array','74 el array'])
    plt.xlabel('Az (Degrees)')
    plt.ylabel('3dB BW / resolution (Degrees)')
    plt.axis([-Azmax,Azmax,0,5])

    plt.subplot(1,2,2)    
    plt.plot(Azang,SLL16,lw=3,alpha=0.5)
    plt.plot(Azang,SLL32,lw=3,alpha=0.5)
    plt.grid(True)
    plt.legend(['44 el array','74 el array'])
    plt.xlabel('Az (Degrees)')
    plt.ylabel('SLL (dBc)')
    plt.show(block=False) 
    plt.axis([-Azmax,Azmax,-15,0])

    plt.show(block=False)     
    kayverif3.savefig(cal_data_folder+'AngRes_vs_Azimuth.png',dpi=300)

    json_fname= '.\\ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)        
    print('master status is: ',entry_defaults['pMasterDataMode'])
    if (entry_defaults['pMasterDataMode']=='1'):
        sts_master_data.dump_calacrossaoa_masterdata(entry_defaults,Azang,data,target,SLL16,SLL32,angest_small,angest_large)
            
    return


def comp_bf_dominant_doppler(bfout,Ebfinp,evalx,fextx,Naz,Ndop,N1,N2,tval):
    
    eval1= evalx.reshape(-1,Naz).T
    inxa1= np.argsort(eval1,axis=0)[::-1,:]    
    fext_2d= fextx.reshape(-1,Naz).T    
    fexttops= np.einsum('kii->ki',fext_2d[inxa1[0:Ndop,:]])    
    dcor= np.exp(-1j*2*np.pi*np.outer(fexttops[0,:],tval))    
    p=np.einsum('ijk,ki->jk',bfout[N1:N2,:,:],dcor)

    bfcombn=p/Ebfinp[None,:]
    Ebfout= np.abs(bfcombn)

    return Ebfout


def normalize_signal_energy(datainp):
    ensig= np.linalg.norm(datainp,axis=0)
    dataout= datainp/ensig[None,:]    
    return dataout,ensig

def normalizesq_signal_energy(datainp):
    ensig= np.linalg.norm(datainp,axis=0)**2
    dataout= datainp/ensig[None,:]    
    return dataout,ensig

def comp_direction_vectors_1d(ang1,ang2,Np,phix):
    
    thetr= np.deg2rad(np.linspace(ang1,ang2,Np))
    phiir= np.deg2rad(phix)
        
    x= np.sin(thetr)*np.cos(phiir)
    y= np.sin(thetr)*np.sin(phiir)
    z= np.cos(thetr)
    
    Luv= np.vstack((x,y,z)).T
    
    return Luv    

def comp_direction_vectors_wrong(Azmax,Elmax,AzCstep,ElCstep,AzFstep,ElFstep,en_plot):
    
    
    NazC= 2*(Azmax//AzCstep)+1
    NelC= 2*(Elmax//ElCstep)+1
    NazF= 2*(Azmax//AzFstep)+1
    NelF= 2*(Elmax//ElFstep)+1
    
    AzangC= np.linspace(-Azmax,+Azmax,NazC)
    ElangC= np.linspace(-Elmax,+Elmax,NelC)
    AzangF= np.linspace(-Azmax,+Azmax,NazF)
    ElangF= np.linspace(-Elmax,+Elmax,NelF)
    
    Pinp= np.array([[0,0,1]])
    uRy= np.array([0,1,0])
    
    Pts_az= sts_vector.rotate_around_vector_tensor(uRy,AzangC,Pinp)
    Pout= Pts_az.squeeze()
    uRx= np.array([1,0,0])
    Pts_az_el= sts_vector.rotate_around_vector_tensor(uRx,ElangC,Pout)
    LuvC= Pts_az_el.swapaxes(1,0).reshape(3,NazC*NelC).T
    
    Pts_az= sts_vector.rotate_around_vector_tensor(uRy,AzangF,Pinp)
    Pout= Pts_az.squeeze()
    uRx= np.array([1,0,0])
    Pts_az_el= sts_vector.rotate_around_vector_tensor(uRx,ElangF,Pout)
    LuvF= Pts_az_el.swapaxes(1,0).reshape(3,NazF*NelF).T

    if (en_plot==1):
        from matplotlib import pyplot as plt               
        fig = plt.figure(9841025)
        ax = fig.add_subplot(111, projection='3d')    
        ax.scatter(LuvF[:,0], LuvF[:,1], LuvF[:,2],'ro',alpha=0.4)        
        ax.scatter(LuvC[:,0], LuvC[:,1], LuvC[:,2],'b.',alpha=1.0)        
        ax.set_xlabel('X Label')
        ax.set_ylabel('Y Label')
        ax.set_zlabel('Z Label')
    
        plt.show()

    return LuvC,LuvF

def comp_direction_vectors(Azmax,Elmax,AzCstep,ElCstep,AzFstep,ElFstep,en_plot):
    """ 
    Implements direction vectors as done by positioner.
    """    
    
#    NazC= 2*(Azmax//AzCstep)+1
#    NelC= 2*(Elmax//ElCstep)+1
#    NazF= 2*(Azmax//AzFstep)+1
#    NelF= 2*(Elmax//ElFstep)+1
    
    NazC= np.round(Azmax/AzCstep*2+1).astype('int')
    NelC= np.round(Elmax/ElCstep*2+1).astype('int')
    NazF= np.round(Azmax/AzFstep*2+1).astype('int')
    NelF= np.round(Elmax/ElFstep*2+1).astype('int')
    
    
    AzangC= np.linspace(-Azmax,+Azmax,NazC)
    ElangC= np.linspace(-Elmax,+Elmax,NelC)
    AzangF= np.linspace(-Azmax,+Azmax,NazF)
    ElangF= np.linspace(-Elmax,+Elmax,NelF)
        
    Pinp= np.array([[0,0,1]])
    uRy= np.array([0,1,0])
    
    Pts_az= sts_vector.rotate_around_vector_tensor(uRy,AzangC,Pinp)
    Pout= Pts_az.squeeze()
    
    LuvC= np.zeros((0,3))    
    for i in range(NazC):    
        uVc= -np.cross(uRy,Pout)[i,:]
        Pts_az_el= sts_vector.rotate_around_vector_tensor(uVc,ElangC,Pout[np.array([i]),:])
        #print(Pts_az_el.shape)        
        LuvC= np.vstack((LuvC,Pts_az_el.squeeze()))

    Pts_az= sts_vector.rotate_around_vector_tensor(uRy,AzangF,Pinp)
    Pout= Pts_az.squeeze()
    
    LuvF= np.zeros((0,3))    
    for i in range(NazF):    
        uVc= -np.cross(uRy,Pout)[i,:]
        Pts_az_el= sts_vector.rotate_around_vector_tensor(uVc,ElangF,Pout[np.array([i]),:])
        #print(Pts_az_el.shape)        
        LuvF= np.vstack((LuvF,Pts_az_el.squeeze()))
            
    if (en_plot==1):
        from matplotlib import pyplot as plt
        from mpl_toolkits.mplot3d import axes3d               
        fig = plt.figure(9841025)
        ax = fig.add_subplot(111, projection='3d')    
        ax.scatter(LuvF[:,0], LuvF[:,1], LuvF[:,2],'ro',alpha=0.4)        
        ax.scatter(LuvC[:,0], LuvC[:,1], LuvC[:,2],'b.',alpha=1.0)        
        ax.set_xlabel('X Label')
        ax.set_ylabel('Y Label')
        ax.set_zlabel('Z Label')    
        plt.show()

    return LuvC,LuvF,NazC,NelC,NazF,NelF


def comp_direction_vectors_2d(Na,FOVa1,FOVa2,Ne,FOVe1,FOVe2,en_plot):

    N= Na*Ne
    
    x1= np.sin(np.deg2rad(FOVa1))
    x2= np.sin(np.deg2rad(FOVa2))
    y1= np.sin(np.deg2rad(FOVe1))
    y2= np.sin(np.deg2rad(FOVe2))
    
    x= np.linspace(x1,x2,Na)
    y= np.linspace(y1,y2,Ne)

    [X,Y]= np.meshgrid(x,y)
    
    L= np.zeros((N,3))
    
    xl= np.reshape(X,(N,1))
    yl= np.reshape(Y,(N,1))          
    Lun=np.hstack((xl,yl,np.ones((N,1))))
    L= Lun/np.linalg.norm(Lun,axis=1)[:,None]

    if (en_plot==1):
        from matplotlib import pyplot as plt
        plt.figure(8109764) 
        plt.plot(L[:,0],L[:,1],'o',alpha=0.4); plt.axis('equal')
        plt.grid('on')

    return L

def comp_direction_vectors_2d_beta(Na,FOVa1,FOVa2,Ne,FOVe1,FOVe2,en_plot):

    N= Na*Ne
    
    x1= np.sin(np.deg2rad(FOVa1))
    x2= np.sin(np.deg2rad(FOVa2))
    y1= np.sin(np.deg2rad(FOVe1))
    y2= np.sin(np.deg2rad(FOVe2))
    
    x= np.linspace(x1,x2,Na)
    y= np.linspace(y1,y2,Ne)

    [X,Y]= np.meshgrid(x,y)
    
    L= np.zeros((N,3))
    
    xl= np.reshape(X,(N,1))
    yl= np.reshape(Y,(N,1))          
    Lun=np.hstack((xl,yl,np.ones((N,1))))
    L= Lun/np.linalg.norm(Lun,axis=1)[:,None]

    if (en_plot==1):
        from matplotlib import pyplot as plt
        plt.figure(8109764) 
        plt.plot(L[:,0],L[:,1],'o',alpha=0.4); plt.axis('equal')
        plt.grid('on')

    return L,X,Y

        
def comp_FFBF(Luv,Ltx,Lrx,tx_pick,rx_pick,beta):
    
    Lag= np.zeros((0,3))
    for i in range(tx_pick.size):
        rxs= rx_pick[i]
        Lag= np.vstack((Lag,Ltx[tx_pick[i],:]+Lrx[rxs,:]))
    
    BF_FF= np.exp(-1j*beta*np.dot(Luv,Lag.T)).astype('complex64')    
    
    return BF_FF


def comp_NFBF(R,Luv,Ltx,Lrx,tx_pick,rx_pick,beta):
        
    Ndir,Nsen= Luv.shape[0],Ltx.shape[0]*Lrx.shape[0]
                     
    Ltxsq= np.linalg.norm(Ltx,axis=1)**2
    Lrxsq= np.linalg.norm(Lrx,axis=1)**2
    
    dot_tx= np.dot(Luv,Ltx.T)    
    dot_rx= np.dot(Luv,Lrx.T)    
            
    Eki= np.sqrt(R**2 + Ltxsq[None,:] - 2*R*dot_tx)
    Fkj= np.sqrt(R**2 + Lrxsq[None,:] - 2*R*dot_rx)
                
    p= np.zeros((Ndir,0))
    
    Ncases= tx_pick.size
    
    for i in range(Ncases):
        rxs= rx_pick[i]
        p=np.hstack((p,Fkj[:,rxs]+Eki[:,tx_pick[i]][:,None]))
        BF= np.exp(1j*(p-2*R)*beta).astype('complex64')
        
    return BF


def perform_FFBF(datain,BF,bfth,Np,RRes,Luv):

    ensig= np.linalg.norm(datain,axis=0)
    brxn= datain/ensig[None,:]
    bfout_ff= np.tensordot(BF,brxn,(1,0)) 
    Esignal= np.abs(bfout_ff)    
    inx= np.where(Esignal>bfth)
    
    PC= np.zeros((inx[0].size,4))        
    R= np.arange(Np)*RRes
    
    PC[:,0:3]= Luv[inx[0],:]*R[inx[1]][:,None]
    PC[:,3]= Esignal[inx]
    Esqen= (bfout_ff.real**2+bfout_ff.imag**2)*ensig[None,:]        
    PC[:,3]= Esqen[inx]*(R[inx[1]]**4)

    return PC,inx

def perform_FFBF_partial(datain,BF,bfth,Np,RRes,Luv):

    ensig= np.linalg.norm(datain,axis=0)
    brxn= datain/ensig[None,:]
    bfout_ff= np.tensordot(BF,brxn,(1,0)) 

    return bfout_ff


def extract_doppler_no_filtering(data,BF,bfth,RRes,Luv,Nchan,Np_valid,Nramp,fsslow,fc,c,Driving_Normal):

    bfout_per_ramp= np.zeros((Nramp,Luv.shape[0],Np_valid)).astype('complex64')
    
    for i in range(0,Nramp,1):
        bfout_per_ramp[i,:,:]= np.tensordot(BF[:,0+i*Nchan:Nchan+i*Nchan],data[0+i*Nchan:Nchan+i*Nchan,:],(1,0)) 
    
    bfout_alongramp= np.reshape(bfout_per_ramp,(-1,Np_valid*Luv.shape[0]))

    bfout_per_ramp1= np.copy(bfout_alongramp)
    
    fext1= sts_spectral_estimation.extract_single_frequency_fs_check(bfout_alongramp.T,fsslow[0])

#
    bfout_per_ramp= np.zeros((Nramp,Luv.shape[0],Np_valid)).astype('complex64')

    for i in range(Nramp,2*Nramp,1):
        bfout_per_ramp[i-Nramp,:,:]= np.tensordot(BF[:,0+i*Nchan:Nchan+i*Nchan],data[0+i*Nchan:Nchan+i*Nchan,:],(1,0)) 
    
    bfout_alongramp= np.reshape(bfout_per_ramp,(-1,Np_valid*Luv.shape[0]))

    bfout_per_ramp2= np.copy(bfout_alongramp)
    
    fext2= sts_spectral_estimation.extract_single_frequency_fs_check(bfout_alongramp.T,fsslow[1])
    
    return fext1,fext2,bfout_per_ramp1,bfout_per_ramp2


def extract_doppler(dataf_reshape,BF_FF,bfth,RRes,Luv,Nchan,Np_valid,Nramp,fsslow,fc,c,Driving_Normal):

    bfout_per_ramp= np.zeros((Nchan,Luv.shape[0],Np_valid)).astype('complex64')
    
    for i in range(Nramp):
        datain= dataf_reshape[i,:,:]        
        ensig= np.linalg.norm(datain,axis=0)
        brxn= datain/ensig[None,:]       
        bfout= perform_FFBF_partial(brxn,BF_FF[:,0+Nchan*i:Nchan+Nchan*i],bfth,Np_valid,RRes,Luv) # beam-form in groups of Nchan
        bfout_per_ramp[i,:,:]= bfout
            
    inx=np.where(np.abs(bfout_per_ramp[0,:,:])>bfth)

    bfout_valid_alongramp= bfout_per_ramp[:,inx[0],inx[1]].T
    
    fext= sts_spectral_estimation.extract_single_frequency_fs_check(bfout_valid_alongramp,fsslow)
    vext= (fext/fc)*(c/2)
    
    doppler_projection_factor= np.dot(Luv[inx[0]],Driving_Normal)
    vstatic_actual= vext/doppler_projection_factor
    Vehicle_velocity=stats.mode(vstatic_actual.round(1))[0][0]

    return Vehicle_velocity,fext,inx


def compute_doppler_correction(Vehicle_velocity,BF_FF,Luv,c,fc,Tslow,Nramp,Nchan):


    Vdoppler= np.array([0,0,Vehicle_velocity])
    #print(iframe,Vdoppler[2])
    Vprojected= np.dot(Luv,Vdoppler)
    fdoppler= (2*Vprojected/c)*fc
#    DCB= np.exp(-1j*2*np.pi*np.outer(fdoppler,np.arange(Nramp))*Tslow)
    DCB= np.exp(-1j*2*np.pi*np.outer(fdoppler,Tslow))

    DCM= np.repeat(DCB,Nchan,axis=1)    
    BF_FF_corrected= BF_FF*DCM
    
    return BF_FF_corrected


def perform_FFBF_for_moving(dataf_valid,BF_FF,Luv,inx,fext,Nramp,Nchan,Tslow,Np_valid,RRes,bfth):

    data_whole= dataf_valid[:,inx[1]].T
    ensig= np.linalg.norm(data_whole,axis=1)
    datan= data_whole/ensig[:,None]

    DCB= np.exp(-1j*2*np.pi*np.outer(fext,Tslow))
    DCM= np.repeat(DCB,Nchan,axis=1)
    BF_FF_Doppler_Corrected= BF_FF[inx[0],:]*DCM

    bfout= np.sum(BF_FF_Doppler_Corrected*datan,axis=1)
    
    Ebfout= np.abs(bfout)
    
    reinx= np.where(Ebfout>bfth)[0]
    inxd= inx[0][reinx]
    inxr= inx[1][reinx]

    PC= np.zeros((inxd.size,4))        
    R= np.arange(Np_valid)*RRes
    
    PC[:,0:3]= Luv[inxd,:]*R[inxr][:,None]
    PC[:,3]= Ebfout[reinx]
    Esqen= (bfout.real**2+bfout.imag**2)*ensig        
    PC[:,3]= Esqen[reinx]*(R[inxr]**4)

    return PC

    