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
from pylibs import sts_omp_module as sts_omp
from pylibs.sts_class_serial_data import get_data_tcp
import cv2 as cv
from scipy.signal import argrelextrema

#import json
import re
import os

def dump_ideal_bf_from_bdict(bdict,entry_defaults):

    Ltx2d= bdict['ANloctx'][bdict['txsworder'],:]
    Lrx2d= bdict['ANlocrx'][bdict['rxsworder'],:]
    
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
    cal_mat_flat_base= np.load(cal_folder+'//cal//cal_mat_flat.npy')
    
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


def Convert_Binary_Recording_wrapper(starting_count,ntotal,foldname):
    
    ####################################################################
    # Json loading
    ####################################################################
        
    json_fname= foldname+'ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)

    Njoin= int(entry_defaults['pFrameJoin'])
    
    if (Njoin==1):
        Convert_Binary_Recording(starting_count,ntotal,foldname)
    else:
        Convert_Binary_Recording_beta(foldname)        
    
    return        


def Convert_Binary_Recording(starting_count,ntotal,foldname):
    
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
    
    if (selPre=='half'):
        spsize= Nfft*Nchan*Nramp*4
    elif (selPre=='full'):
        spsize= Nfft*Nchan*Nramp*8
    elif (selPre=='compr'):
        spsize= Nfft*Nchan*Nramp*2
        
    mytcp= get_data_tcp(ipno,selPre) # tcp object
    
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


def Convert_Binary_Recording_beta(foldname):
    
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
        
    mytcp= get_data_tcp(ipno,selPre) # tcp object
    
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
        
    return

def Check_SNR_Range_Spurs(foldname):
    
    plt.close('all')
    plot_starting_no= 193085032
    
    json_fname= foldname+'ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)
        
    Nframes = entry_defaults['Nframes']
    
    dummy_data = np.load(foldname+'\\raw_data\\Radar_data_'+str(0)+'.npy')
    
    data_array= np.zeros((Nframes,dummy_data.shape[0],dummy_data.shape[1]))
    
    for i in range(Nframes):
        data = np.load(foldname+'\\raw_data\\Radar_data_'+str(i)+'.npy')
        data_array[i,:,:]= np.abs(data)**2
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

    return


def plot_phasemag_stability(foldname):
    
    import matplotlib as mpl
    params = {'legend.fontsize': 'small',
              'figure.figsize': (16, 9),
             'axes.labelsize': 'small',
             'axes.titlesize':'small',
             'xtick.labelsize':'small',
             'ytick.labelsize':'small'}
    mpl.rcParams.update(params)
        
    plot_starting_no= 183085032
    
    json_fname= foldname+'ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)
        
    Nframes = entry_defaults['Nframes']
        
    datasliced= np.zeros((Nframes,entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX']),dtype='complex64')
    
    Nnonrange= entry_defaults['Nramp']*entry_defaults['Nrx']
            
    for i in range(Nframes):
        data = np.load(foldname+'\\raw_data\\Radar_data_'+str(i)+'.npy')
        p3d= data.reshape(-1,Nnonrange//entry_defaults['Nrx'],entry_defaults['Nrx']) # 2d --> 3d, range, rest, Nrx  
        p4d= p3d.swapaxes(2,1).reshape(-1,entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX'])# 4d, range, Nrx, Ntx, NrampsperTX        
        datasliced[i,:,:,:]= p4d[entry_defaults['refbin'],:,:,:]
        print('Loading Data ',i, ' of ', Nframes)
        
    print(datasliced.shape)

############################################
#   plotting phase
############################################
            
    f0= plt.figure(plot_starting_no)
        
    datan= datasliced/datasliced[0,:,:,0][None,:,:,None]
    datan_normalized_to_t0= np.rad2deg(np.angle(datan))

    datan= datasliced/datasliced[:,:,:,0][:,:,:,None]
    datan_normalized_per_frame= np.rad2deg(np.angle(datan))

    plt.subplot(2,2,1)
    
    plt.hist(datan_normalized_to_t0.flatten(), density=True,stacked=True)
    plt.grid(True)
    plt.xlabel('Phase Deviation (degrees)')
    plt.ylabel('PDF')
    plt.title('All frame/long term stability')
    
    plt.subplot(2,2,2)

    plt.hist(datan_normalized_per_frame.flatten(), density=True,stacked=True)
    plt.grid(True)
    plt.xlabel('Phase Deviation (degrees)')
    plt.ylabel('PDF')
    plt.title('Per frame stability')
    
    plt.subplot(2,2,4)

    dataplot= datan_normalized_per_frame.swapaxes(3,0).reshape(entry_defaults['NrampperTX'],-1)
    plt.plot(dataplot,'o')
    plt.grid(True)
    #plt.title('Phase Deviation (degrees)')
    plt.ylabel('Degrees')
    plt.xlabel('Across Ramps')
    plt.axis([0,entry_defaults['NrampperTX'],-10,10])
    
    plt.subplot(2,2,3)

    dataplot= datan_normalized_to_t0.reshape(Nframes,-1)
    plt.plot(dataplot)
    plt.grid(True)
    #plt.title('Phase Deviation (degrees)')
    plt.ylabel('Degrees')
    plt.xlabel('Across Frames')
    plt.axis([0,Nframes,-90,90])
    
    f0.savefig(foldname+'cal\\Phase_Stability.png',dpi=200)
    
#    del f0
    del datan_normalized_to_t0,datan_normalized_per_frame

############################################
#   plotting magnitude
############################################
            
    f1= plt.figure(plot_starting_no+1)

    datan= datasliced/datasliced[0,:,:,0][None,:,:,None]
    datan_normalized_to_t0= 20*np.log10(np.abs(datan))

    datan= datasliced/datasliced[:,:,:,0][:,:,:,None]
    datan_normalized_per_frame= 20*np.log10(np.abs(datan))
    
    plt.subplot(2,2,1)        
    plt.hist(datan_normalized_to_t0.flatten(), density=True,stacked=True)
    plt.grid(True)
    plt.xlabel('Magnitude Deviation (dB20)')
    plt.ylabel('PDF')
    plt.title('All frame/long term stability')
    
    plt.subplot(2,2,2)

    plt.hist(datan_normalized_per_frame.flatten(), density=True,stacked=True)
    plt.grid(True)
    plt.xlabel('Magnitude Deviation (dB20)')
    plt.ylabel('PDF')
    plt.title('Per frame stability')
    
    plt.subplot(2,2,4)
    dataplot= datan_normalized_per_frame.swapaxes(3,0).reshape(entry_defaults['NrampperTX'],-1)
    plt.plot(dataplot)
    plt.grid(True)
    #plt.title('Phase Deviation (degrees)')
    plt.ylabel('dB20')
    plt.xlabel('Across Ramps')
    plt.axis([0,entry_defaults['NrampperTX'],-3,3])
    
    plt.subplot(2,2,3)
    dataplot= datan_normalized_to_t0.reshape(Nframes,-1)
    plt.plot(dataplot)
    plt.grid(True)
    #plt.title('Phase Deviation (degrees)')
    plt.ylabel('dB20')
    plt.xlabel('Across Frames')
    plt.axis([0,Nframes,-3,3])
    
    f1.savefig(foldname+'cal\\Mag_Stability.png',dpi=200)

    return


def plot_phasemag_stability_lite(foldname):
    
    import matplotlib as mpl
    params = {'legend.fontsize': 'small',
              'figure.figsize': (16, 9),
             'axes.labelsize': 'small',
             'axes.titlesize':'small',
             'xtick.labelsize':'small',
             'ytick.labelsize':'small'}
    mpl.rcParams.update(params)
        
    plot_starting_no= 183085032
    
    json_fname= foldname+'ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)
        
    Nframes = entry_defaults['Nframes']
        
    datasliced= np.zeros((Nframes,entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX']),dtype='complex64')
    
    Nnonrange= entry_defaults['Nramp']*entry_defaults['Nrx']
            
    for i in range(Nframes):
        data = np.load(foldname+'\\raw_data\\Radar_data_'+str(i)+'.npy')
        p3d= data.reshape(-1,Nnonrange//entry_defaults['Nrx'],entry_defaults['Nrx']) # 2d --> 3d, range, rest, Nrx  
        p4d= p3d.swapaxes(2,1).reshape(-1,entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX'])# 4d, range, Nrx, Ntx, NrampsperTX        
        datasliced[i,:,:,:]= p4d[entry_defaults['refbin'],:,:,:]
        print('Loading Data ',i, ' of ', Nframes)
        
    print(datasliced.shape)

############################################
#   plotting phase
############################################
            
    f0= plt.figure(plot_starting_no)
        
    datan= datasliced/datasliced[:,:,:,0][:,:,:,None]
    datan_normalized_per_frame= np.rad2deg(np.angle(datan))
    data_flat= datan_normalized_per_frame.flatten()

    plt.hist(data_flat-np.mean(data_flat), bins= 10000)
    plt.grid(True)
    plt.xlabel('Phase Deviation (degrees)')
    plt.ylabel('PDF')
    plt.title('Per frame stability. Sample size is '+str(datan_normalized_per_frame.size))
    plt.axis([-5,5,0,50000]) # modified the y scale
    f0.savefig(foldname+'cal\\Phase_Stability.png',dpi=600)
        
    del f0


    return


def plot_phasemag_stability_lite_with_breaks(foldname):
    
    import matplotlib as mpl
    params = {'legend.fontsize': 'small',
              'figure.figsize': (16, 9),
             'axes.labelsize': 'small',
             'axes.titlesize':'small',
             'xtick.labelsize':'small',
             'ytick.labelsize':'small'}
    mpl.rcParams.update(params)
        
    plot_starting_no= 183085032

#
    with open(foldname+'filenames.txt') as myfile:
        container = myfile.read()
    myfile.close()
    content= re.sub('[ \t]+', ' ',container)
        
    pall=[line for line in content.split('\n') if line.strip() != '']
        
    Nfiles= len(pall)
    
    json_fname= foldname+pall[1]+'\\ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)
    Nframes = entry_defaults['Nframes']
    Nnonrange= entry_defaults['Nramp']*entry_defaults['Nrx']
        
    datasliced= np.zeros((Nframes*(Nfiles-1),entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX']),dtype='complex64')
    
    for j in range(1,Nfiles,1):
                                
        for i in range(Nframes):
            data = np.load(foldname+pall[j]+'\\raw_data\\Radar_data_'+str(i)+'.npy')
            p3d= data.reshape(-1,Nnonrange//entry_defaults['Nrx'],entry_defaults['Nrx']) # 2d --> 3d, range, rest, Nrx  
            p4d= p3d.swapaxes(2,1).reshape(-1,entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX'])# 4d, range, Nrx, Ntx, NrampsperTX        
            k= i+Nframes*(j-1)
            datasliced[k,:,:,:]= p4d[entry_defaults['refbin'],:,:,:]
            print('Loading Data ',k,j,i, ' of ', Nframes)
    

    Nframes= entry_defaults['Nframes']*(Nfiles-1) # modifying Nframes with total frames for the back end.
        
    print(datasliced.shape)
    
############################################
#   plotting phase
############################################
            
    f0= plt.figure(plot_starting_no)
        
    datan= datasliced/datasliced[:,:,:,0][:,:,:,None]
    datan_normalized_per_frame= np.rad2deg(np.angle(datan))
    data_flat= datan_normalized_per_frame.flatten()

    plt.hist(data_flat-np.mean(data_flat), bins= 10000)
    plt.grid(True)
    plt.xlabel('Phase Deviation (degrees)')
    plt.ylabel('PDF')
    plt.title('Per frame stability. Sample size is '+str(datan_normalized_per_frame.size))
    plt.axis([-5,5,0,50000]) # modified the y scale
    f0.savefig(foldname+pall[1]+'\\cal\\Phase_Stability.png',dpi=600)
        
    del f0


    return


def plot_phasemag_stability_with_breaks(foldname):
# modified the base code to take a file with a list of folder names of each raw data
# Waymo/Neha
    
    import matplotlib as mpl
    params = {'legend.fontsize': 'small',
              'figure.figsize': (16, 9),
             'axes.labelsize': 'small',
             'axes.titlesize':'small',
             'xtick.labelsize':'small',
             'ytick.labelsize':'small'}
    mpl.rcParams.update(params)
        
    plot_starting_no= 183085032
    
#
    with open(foldname+'filenames.txt') as myfile:
        container = myfile.read()
    myfile.close()
    content= re.sub('[ \t]+', ' ',container)
        
    pall=[line for line in content.split('\n') if line.strip() != '']
        
    Nfiles= len(pall)
    
    json_fname= foldname+pall[1]+'\\ui_defaults.json'
    entry_defaults= load_json_setting_with_inputfile(json_fname)
    Nframes = entry_defaults['Nframes']
    Nnonrange= entry_defaults['Nramp']*entry_defaults['Nrx']
        
    datasliced= np.zeros((Nframes*(Nfiles-1),entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX']),dtype='complex64')
    
    for j in range(1,Nfiles,1):
                                
        for i in range(Nframes):
            data = np.load(foldname+pall[j]+'\\raw_data\\Radar_data_'+str(i)+'.npy')
            p3d= data.reshape(-1,Nnonrange//entry_defaults['Nrx'],entry_defaults['Nrx']) # 2d --> 3d, range, rest, Nrx  
            p4d= p3d.swapaxes(2,1).reshape(-1,entry_defaults['Nrx'],entry_defaults['Ntx'],entry_defaults['NrampperTX'])# 4d, range, Nrx, Ntx, NrampsperTX        
            k= i+Nframes*(j-1)
            datasliced[k,:,:,:]= p4d[entry_defaults['refbin'],:,:,:]
            print('Loading Data ',k,j,i, ' of ', Nframes)
    
#    

    Nframes= entry_defaults['Nframes']*(Nfiles-1) # modifying Nframes with total frames for the back end.
        
    print(datasliced.shape)

############################################
#   plotting phase
############################################
            
    f0= plt.figure(plot_starting_no)
        
    datan= datasliced/datasliced[0,:,:,0][None,:,:,None]
    datan_normalized_to_t0= np.rad2deg(np.angle(datan))

    datan= datasliced/datasliced[:,:,:,0][:,:,:,None]
    datan_normalized_per_frame= np.rad2deg(np.angle(datan))

    plt.subplot(2,2,1)
    
    plt.hist(datan_normalized_to_t0.flatten(), density=True,stacked=True)
    plt.grid(True)
    plt.xlabel('Phase Deviation (degrees)')
    plt.ylabel('PDF')
    plt.title('All frame/long term stability')
    
    plt.subplot(2,2,2)

    plt.hist(datan_normalized_per_frame.flatten(), density=True,stacked=True)
    plt.grid(True)
    plt.xlabel('Phase Deviation (degrees)')
    plt.ylabel('PDF')
    plt.title('Per frame stability')
    
    plt.subplot(2,2,4)

    dataplot= datan_normalized_per_frame.swapaxes(3,0).reshape(entry_defaults['NrampperTX'],-1)
    plt.plot(dataplot,'o')
    plt.grid(True)
    #plt.title('Phase Deviation (degrees)')
    plt.ylabel('Degrees')
    plt.xlabel('Across Ramps')
    plt.axis([0,entry_defaults['NrampperTX'],-10,10])
    
    plt.subplot(2,2,3)

    dataplot= datan_normalized_to_t0.reshape(Nframes,-1)
    plt.plot(dataplot)
    plt.grid(True)
    #plt.title('Phase Deviation (degrees)')
    plt.ylabel('Degrees')
    plt.xlabel('Across Frames')
    plt.axis([0,Nframes,-90,90])
    
    f0.savefig(foldname+pall[1]+'\\cal\\Phase_Stability.png',dpi=200)
    
#    del f0
    del datan_normalized_to_t0,datan_normalized_per_frame

############################################
#   plotting magnitude
############################################
            
    f1= plt.figure(plot_starting_no+1)

    datan= datasliced/datasliced[0,:,:,0][None,:,:,None]
    datan_normalized_to_t0= 20*np.log10(np.abs(datan))

    datan= datasliced/datasliced[:,:,:,0][:,:,:,None]
    datan_normalized_per_frame= 20*np.log10(np.abs(datan))
    
    plt.subplot(2,2,1)        
    plt.hist(datan_normalized_to_t0.flatten(), density=True,stacked=True)
    plt.grid(True)
    plt.xlabel('Magnitude Deviation (dB20)')
    plt.ylabel('PDF')
    plt.title('All frame/long term stability')
    
    plt.subplot(2,2,2)

    plt.hist(datan_normalized_per_frame.flatten(), density=True,stacked=True)
    plt.grid(True)
    plt.xlabel('Magnitude Deviation (dB20)')
    plt.ylabel('PDF')
    plt.title('Per frame stability')
    
    plt.subplot(2,2,4)
    dataplot= datan_normalized_per_frame.swapaxes(3,0).reshape(entry_defaults['NrampperTX'],-1)
    plt.plot(dataplot)
    plt.grid(True)
    #plt.title('Phase Deviation (degrees)')
    plt.ylabel('dB20')
    plt.xlabel('Across Ramps')
    plt.axis([0,entry_defaults['NrampperTX'],-3,3])
    
    plt.subplot(2,2,3)
    dataplot= datan_normalized_to_t0.reshape(Nframes,-1)
    plt.plot(dataplot)
    plt.grid(True)
    #plt.title('Phase Deviation (degrees)')
    plt.ylabel('dB20')
    plt.xlabel('Across Frames')
    plt.axis([0,Nframes,-3,3])
    
    f1.savefig(foldname+pall[1]+'\\cal\\Mag_Stability.png',dpi=200)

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
        del fig2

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
        del fig2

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
    del fig3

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
    del fig4
        
    return


def dump_A_beta(base_name):

    raw_data_path,cal_data_path,Naz,Nel,Azmax,Elmax,Nramp,Nsamp,Nrx,Nframes,Nrbins,NrampperTX,fwkey,Ntx= load_json_ext_vars(base_name)

    Nsen= Ntx*Nrx
    
    raw_data_folder= base_name+'raw_data'+'\\'
    cal_data_folder= base_name+'cal'+'\\'

    count=0
    Amat= np.zeros((Naz,Nel,Nsen),dtype='complex64')
    
    for i in range(Naz):
        zdata= np.zeros((Nel,Nsen),dtype='complex64')
        for j in range(Nel):
#            xdat= np.zeros((Nframes,Nrbins,Nrx,Ntx),dtype='complex64')
            xdat= np.zeros((Nframes,Nrbins,Nrx,Ntx),dtype='float32') # test to see not doing complex helps with nulls:  #range, rx, tx

            for k in range(Nframes):
                xff= np.load(raw_data_folder+'Radar_Data_'+str(count)+'_'+str(k)+'.npy')                
                xpp= xff.reshape(-1,Nramp,Nrx).swapaxes(2,1).reshape(-1,Nrx,Ntx,NrampperTX) #range, rx, tx, ramp                    
#                xdat[k,:,:,:]= np.fft.fft(xpp,axis=3)[:,:,:,0]
                xdat[k,:,:,:]= np.mean(np.abs(xpp)**2,axis=3) # test to see not doing complex helps with nulls:  #range, rx, tx
            
#            xdata= np.fft.fft(xdat,axis=0)[0,:,:,:]
            xdata= np.mean(xdat,axis=0) #frame,range, rx, tx
            
            ydata= xdata.swapaxes(2,1).reshape(-1,Nsen)
            en= np.linalg.norm(ydata,axis=1)
            maxinx= np.argmax(en)
            zdata[j,:]= ydata[maxinx,:]
            print(count,)              
            count +=1
        
        if (np.mod(i,2)==0):
            Amat[i,:,:]= zdata        
        elif (np.mod(i,2)==1):
            Amat[i,:,:]= np.flipud(zdata)
    
    # fixing the bore sight cal
    
    calpha= np.exp(-1j*np.angle(Amat[(Naz-1)//2,(Nel-1)//2,:]))
    
    Amatc= calpha[None,None,:]*Amat  
          
    np.save(cal_data_folder+'A_mat.npy', Amatc)
    np.save(cal_data_folder+'cal_mat_flat.npy', calpha)

    ###########################################
    # Cal Dump Format for C code
    ###########################################

    G= calpha.reshape(-1,Nsen)
    
    cdump_R= G.real
    cdump_I= G.imag # conjugation 
    
    np.savetxt(cal_data_folder+'d_cdump_R.txt',cdump_R,delimiter=',',fmt='%14.8f')
    np.savetxt(cal_data_folder+'d_cdump_I.txt',cdump_I,delimiter=',',fmt='%14.8f')
        
    return Amatc


def dump_A(fold_name,cal_session_name,Naz,Nel,Nframes,fwkey):

    foldname= fold_name+cal_session_name+'\\'

    count=0
    Amat= np.zeros((Naz,Nel,16),dtype='complex64')
    
    for i in range(Naz):
        zdata= np.zeros((Nel,16),dtype='complex64')
        for j in range(Nel):
            xdat= np.zeros((Nframes,5,4,4),dtype='complex64')
            for k in range(Nframes):
                xff= np.load(foldname+'Radar_Data_'+str(count)+'_'+str(k)+'.npy')
                
                if (fwkey=='fw035'):            
                    xpp= xff.reshape(-1,32,4).swapaxes(2,1).reshape(-1,4,4,8) #range, rx, tx, ramp
                elif (fwkey=='fw046'): 
                    xpp= xff.reshape(-1,128,4).swapaxes(2,1).reshape(-1,4,4,32) #range, rx, tx, ramp            
                
    
                xdat[k,:,:,:]= np.fft.fft(xpp,axis=3)[:,:,:,0]
#                xdat[k,:,:,:]= xpp[:,:,:,0]
            
            xdata= np.fft.fft(xdat,axis=0)[0,:,:,:]
#            xdata= np.sqrt(np.sum(np.abs(xdat)**2,axis=0))
            
            ydata= xdata.swapaxes(2,1).reshape(-1,16)
            en= np.linalg.norm(ydata,axis=1)
            maxinx= np.argmax(en)
            zdata[j,:]= ydata[maxinx,:]
            print(count,)              
            count +=1
        
        if (np.mod(i,2)==0):
            Amat[i,:,:]= zdata        
        elif (np.mod(i,2)==1):
            Amat[i,:,:]= np.flipud(zdata)
    
    # fixing the bore sight cal
    
    calpha= np.exp(-1j*np.angle(Amat[(Naz-1)//2,(Nel-1)//2,:]))
    
    Amatc= calpha[None,None,:]*Amat  
          
    np.save(foldname+cal_session_name+'_A.npy', Amatc)
    np.save(foldname+cal_session_name+'_bscal_A.npy', calpha)

    ###########################################
    # Cal Dump Format for C code
    ###########################################

    G= calpha.reshape(-1,4)
    
    cdump_R= G.real
    cdump_I= G.imag # conjugation 
    
    np.savetxt(foldname+'d_cdump_R.txt',cdump_R,delimiter=',',fmt='%14.8f')
    np.savetxt(foldname+'d_cdump_I.txt',cdump_I,delimiter=',',fmt='%14.8f')
        
    return Amatc


def verify_A_beta(base_name,Amatc):

    Nangles= 5
    
    raw_data_path,cal_data_path,Naz,Nel,Azmax,Elmax,Nramp,Nsamp,Nrx,Nframes,Nrbins,NrampperTX,fwkey,Ntx= load_json_ext_vars(base_name)

####################################
#    FFT spectrum verification
####################################

    Nskip= (Naz-1)//(Nangles-1)    
    Azang= np.linspace(-Azmax,Azmax,Naz)
    Azang_verif= np.linspace(-Azmax,Azmax,Nangles)    
            
    Nfft= 512 # No of FFT / fine points
    Nsen= 16 # No of sensors
    Nite= 10 # No of iterations for IAA
    dlambda=0.56
    
    spobj16= spest(Nsen,Nfft,Nite,dlambda) # spectral estimator object creation
    spobj32= spest(2*Nsen,Nfft,Nite,dlambda) # spectral estimator object creation
    fsig16= spobj16.gen_input_test_case_singletarget(Azmax,Nangles)
    fsig32= spobj32.gen_input_test_case_singletarget(Azmax,Nangles)

####################################
#    FFT spectrum verification
####################################

    cal_data_folder= base_name+'cal'+'\\'

    # re-ordering the RX per IC

    irx_reorder= np.tile(np.flipud(np.arange(4)),4)+np.repeat(np.arange(4),4)*4
    
    Nvir= Ntx*Nrx
    data_az= Amatc.reshape(np.prod(Amatc.shape[0:2]),Nvir,order='C')
    
    fsel= 1/0.58 # 0.56
    Niter= 30
    
    data_az1= data_az[:,0:16][:,irx_reorder]
    data_az2= data_az[:,16:32][:,irx_reorder]
    data_azx= np.hstack((data_az2,data_az1))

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
        plt.legend(['3dBpp BW= '+str(bw_3dBpp.round(1))+'deg'])
        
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
        plt.legend(['3dBpp BW= '+str(bw_3dBpp.round(1))+'deg'])

        plt.subplot(2,Nangles,1+i) # ideal
        plt.plot(spobj16.faxis,spectra_fft_16_ideal[i,:],'-',color='b',lw=3,alpha=0.5)

        plt.subplot(2,Nangles,1+i+Nangles) # ideal
        plt.plot(spobj32.faxis,spectra_fft_32_ideal[i,:],'-',color='b',lw=3,alpha=0.5)

    arraypat.savefig(cal_data_folder+'array_pattern.png',dpi=300)
        
    return 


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
        tx_order= np.array([0,2,4,5,6,7,8,9,10,11,12])
    elif (entry_defaults['pFWSelection']=='SRIR144'):
        tx_order= np.array([6,5,4,3,2,1,0])
        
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
    
    data= np.vstack((BW_across_Az1,BW_across_Az2)).T
    target= np.mean(data[38:43,:],axis=0)/np.cos(np.deg2rad(Azang[:,None]))
    
    plt.plot(Azang,data,'o')
    plt.plot(Azang,target,lw=3,alpha=0.5)
    plt.grid(True)
    plt.legend(['44 el array','74 el array'])
    plt.xlabel('Az (Degrees)')
    plt.ylabel('3dB BW / resolution (Degrees)')
    
    kayverif3.savefig(cal_data_folder+'AngRes_vs_Azimuth.png',dpi=300)

    return
#

def verify_A_AtnS_B_tessolve(base_name):

    Nangles= 5

    #base_name= 'C:\\Users\\User\\Documents\\steradian\\documents\\visteon\\measured_data\\40_1_10_1_bigCR\\'


    raw_data_path,cal_data_path,Naz,Nel,Azmax,Elmax,Nramp,Nsamp,Nrx,Nframes,Nrbins,NrampperTX,fwkey,Ntx= load_json_ext_vars(base_name)
    
    ####################################
    #    FFT spectrum verification
    ####################################
    
    Nskip= (Naz-1)//(Nangles-1)    
    Azang= np.linspace(-Azmax,Azmax,Naz)
    Azang_verif= np.linspace(-Azmax,Azmax,Nangles)    
            
    Nfft= 2048 # No of FFT / fine points
    Nsen1= 28 # No of sensors
    Nsen2= 42 # No of sensors
    
    Nite= 10 # No of iterations for IAA
    dlambda=0.52
    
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
    Amat4d= Amatc.reshape(Naz,Nel,9,16)
    irx_reorder= np.tile(np.flipud(np.arange(4)),4)+np.repeat(np.arange(4),4)*4
#    tx_order= np.array([7,5,4,3,2,1,0])
    tx_order= np.array([6,5,4,3,2,1,0])
    
    Amatn= Amat4d[:,:,:,irx_reorder][:,:,tx_order,:]
    
    Nvir= Ntx*Nrx
    data_az= Amatc.reshape(np.prod(Amatc.shape[0:2]),Nvir,order='C')
    
    fsel= 1/0.52 # 0.56
    Niter= 30
    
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
    
    data= np.vstack((BW_across_Az1,BW_across_Az2)).T
    target= np.mean(data[38:43,:],axis=0)/np.cos(np.deg2rad(Azang[:,None]))
    
    plt.plot(Azang,data,'o')
    plt.plot(Azang,target,lw=3,alpha=0.5)
    plt.grid(True)
    plt.legend(['44 el array','74 el array'])
    plt.xlabel('Az (Degrees)')
    plt.ylabel('3dB BW / resolution (Degrees)')
    
    kayverif3.savefig(cal_data_folder+'AngRes_vs_Azimuth.png',dpi=300)

    return
    

def verify_A(Amatc,Naz,Nel):

    # Azimuth AoA for Azimuth & Eelevation movements:
    
#    pdiff= np.mean(np.diff(np.unwrap(np.angle(Amatc[:,:,0:8]),axis=2),axis=2),axis=2)

    data_az= Amatc.reshape(np.prod(Amatc.shape[0:2]),16,order='C')
    
    fsel= 1/0.52
    Niter= 30
    faoa_az,temp1,temp2= sts_spectral_estimation.extract_single_dominant_aoa_freq(data_az[:,0:8],fsel,Niter)
    angest= np.rad2deg(np.arcsin(faoa_az)).reshape(Naz,Nel)

    points = [(0, -45), (80, 35), (80, 45), (0, -35), (0, -45)]
    spec_az = plt.Polygon(points, closed=True, fill=None, lw=4, edgecolor='m')

    spec_el = patches.Rectangle((0, -40), 20, 80,fill=False,lw=4,edgecolor='m')
    
    plt.figure(10001)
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

    # Radar patterns:

    plt.figure(10002)
    titlex= ['TX0/RX0','TX0/RX1','TX0/RX2','TX0/RX3',
     'TX3/RX0','TX3/RX1','TX3/RX2','TX3/RX3',
     'TX2/RX0','TX2/RX1','TX2/RX2','TX2/RX3',
     'TX1/RX0','TX1/RX1','TX1/RX2','TX1/RX3']
     
    for i in range(16):
        ax= plt.subplot(4,4,i+1)
        pdB= 20*np.log10(np.abs(Amatc[:,:,i].T))
        pdBn= pdB- np.amax(pdB)
        plt.imshow(pdBn,vmin=-10,vmax=0,cmap='jet',extent=[-40,40,-10,10])
        plt.grid(True)
        plt.title(titlex[i]+ ' Max Power= '+str(np.round(np.amax(pdB),1)))        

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

    