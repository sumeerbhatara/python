# -*- coding: utf-8 -*-
"""
Created on Tue Apr 10 14:06:15 2018

@author: stsuser
"""

import numpy as np
import matplotlib.pyplot as plt

def bytes_to_data_sdcard(fname,dt,nsamp,Real_index,Imag_index,sfact,Nrx,Nramp):
    
#    with open(fname, "rb") as f:
#        byte = f.read(1)
#        count=0
#        while(count<522752+8):
#            # Do stuff with byte.
#            byte = byte+ f.read(1)
#            count +=1

    fh = open(fname, 'rb') 
    byte = bytearray(fh.read())

    fh.close()
    
    xdata= np.frombuffer(byte[0:-8], dtype=dt).reshape(nsamp,-1,order='F') #[nsamp,2*Nrx*Nramp]

    ydata= xdata.reshape(-1,Nramp,2*Nrx,order='C') #[nsamp,Nramp,2*nRX]
                    
    ycutc= (ydata[:,:,Real_index]+1j*ydata[:,:,Imag_index])/16
    
    return ycutc


def bytes_to_data_offline(datain,Nrej1,Nrej2,nsamp,Real_index,Imag_index,sfact,Nrx,Nramp):
        
    xdata= datain.reshape(nsamp,-1,order='F') #[nsamp,2*Nrx*Nramp]

    ydata= xdata.reshape(-1,Nramp,2*Nrx,order='C') #[nsamp,Nramp,2*nRX]
    
    if (Nrej2==0):            
        xcut= ydata[Nrej1:,:,:]/16 # for fats mode 4 bit shift
    else:
        xcut= ydata[Nrej1:-Nrej2,:,:]/16 # for fats mode 4 bit shift
        
    ycut= xcut-np.mean(xcut,axis=0)[None,:,:]
    
    ycutc= ycut[:,:,Real_index]+1j*ycut[:,:,Imag_index]
    
    xwi= ycutc*2*np.hanning(ycutc.shape[0])[:,None,None]
    
    xwz= np.vstack((xwi,np.zeros((2048-xwi.shape[0],Nramp,Nrx))))
                
    xfft=np.fft.fft(xwz,axis=0)*sfact

    return xfft,xcut


def bytes_to_data(resR,dt,nsamp,Real_index,Imag_index,sfact,Nrx,Nramp):
        
    xdata= np.frombuffer(resR, dtype=dt).reshape(nsamp,-1,order='F') #[nsamp,2*Nrx*Nramp]

    ydata= xdata.reshape(-1,Nramp,2*Nrx,order='C') #[nsamp,Nramp,2*nRX]
                
    xcut= ydata[50:-10,:,:]/16 # for fats mode 4 bit shift
    
    ycut= xcut-np.mean(xcut,axis=0)[None,:,:]
    
    ycutc= ycut[:,:,Real_index]+1j*ycut[:,:,Imag_index]
    
    xwi= ycutc*2*np.hanning(ycutc.shape[0])[:,None,None]
    
    xwz= np.vstack((xwi,np.zeros((2048-xwi.shape[0],Nramp,Nrx))))
                
    xfft=np.fft.fft(xwz,axis=0)*sfact

    return xfft,xcut


def gen_interleaved_fs(fs,Np,Nquiet,Nslowt,inx_sta,inx_end):

    N= Nslowt
    TS= Np/fs
    M= Nquiet/fs
    TD= TS+M

    err= []
    
    for i in range(inx_sta,inx_end,1):
        T1= i/fs
        T2= ((N-1)*T1-2*TD)/(N-2)        
        T1x= np.arange(N)*T1
        T2x= np.arange(N)*T2+TD        
        dT21= 1e6*(T1x[1:]-(T2x[0:-1]+TS+M))
        dT12= 1e6*(T2x-(T1x+TS+M))
                
        fs1= 1/T1
        fs2= 1/T2
        
        err1= fs1-np.round(fs1)
        err2= fs2-np.round(fs2)
        errtot= np.abs(err1)+np.abs(err2)
        err.append(errtot)
        print(i,fs1,fs2,fs1/fs2,err1,err2,errtot)
    
    plt.figure(1)
    plt.plot(dT21,'-ro')
    plt.plot(dT12,'-bd')
    plt.grid('on')
    
    plt.figure(2)
    plt.plot(np.array(err))
    plt.grid('on')
    
    Tsamples=np.vstack((T1x,T2x)).flatten(order='F')
    Nsamples=Tsamples*fs
    
    wrte_string= str(T1)+','+str(T2)+'\n'+str(fs1)+','+str(fs2)+'\n'+str(i)+','+str(fs1/fs2)+'\n'

    kdel= np.append((np.diff(Nsamples)-Np),0).astype('int')
    
    print(kdel,hex(kdel[1]),kdel.shape)
    
    for i in range(2*N):
        k=Nsamples[i].astype('int')
        print(i)
        wrte_string= wrte_string+str(k)+','+hex(k)+','+str(kdel[i])+','+hex(kdel[i])+'\n'
#        wrte_string= wrte_string+str(k)+','+hex(k)+'\n'
    
    str_fs1= str(np.round(fs1).astype('int'))
    str_fs2= str(np.round(fs2).astype('int'))
    
    fname='interleaved_fs_'+str_fs1+'_'+str_fs2+'.csv'
    
    f = open(fname,"w")
    f.write(wrte_string)
    f.close()
        
    return Tsamples,T1x,T2x,fname


def rawdata_to_shaped(board_type,resR,Real_index,Imag_index,sfact):

    if (board_type=='stssys'):
        xff_uo,ydata= rawdata_to_shaped_stssys(resR,Real_index,Imag_index,sfact)    
    elif (board_type=='ststst'):
        xff_uo,ydata= rawdata_to_shaped_ststst(resR,Real_index,Imag_index,sfact)
            
    return xff_uo,ydata


def rawdata_to_shaped_ststst(resR,Real_index,Imag_index,sfact):

    xdata= np.asarray(resR.split(),dtype='int').reshape(-1,8) # split across TX
    inx= xdata>=2047
    xdata[inx]= xdata[inx]-4096

    ydata= xdata.reshape(4,-1,8,order='A').swapaxes(1,0) # time (2042), TX (4), RX (8)
                
    xcut= ydata[200:-1-10,:]
    
    ycut= xcut-np.mean(xcut,axis=0)[None,:]
    
    ycutc= ycut[:,:,Real_index]+1j*ycut[:,:,Imag_index]
    
    xwi= ycutc*2*np.hanning(ycutc.shape[0])[:,None,None]
    
    xwz= np.vstack((xwi,np.zeros((2048-xwi.shape[0],4,4))))
                
    xff_uo=np.fft.fft(xwz,axis=0)*sfact

    return xff_uo,xcut


def rawdata_to_shaped_stssys(resR,Real_index,Imag_index,sfact):

    xdata= np.asarray(resR.split(),dtype='int').reshape(-1,32) # split across TX
    inx= xdata>=2047
    xdata[inx]= xdata[inx]-4096
    
    ydata= xdata.reshape(16,-1,32,order='A').swapaxes(1,0) # time (2042), TX (4), RX (8)
                
#    xcut= ydata[350:-1-110,:]
    xcut= ydata[200:-1-10,:]
#    xcut= ydata
    
    ycut= xcut-np.mean(xcut,axis=0)[None,:]
    
    ycutc= ycut[:,:,Real_index]+1j*ycut[:,:,Imag_index]
    
    xwi= ycutc*2*np.hanning(ycutc.shape[0])[:,None,None]
    
    xwz= np.vstack((xwi,np.zeros((2048-xwi.shape[0],16,16))))
                
    xff_uo=np.fft.fft(xwz,axis=0)*sfact

    return xff_uo,xcut

def rawdata_to_shaped_stssys_1TX(resR,Real_index,Imag_index,sfact):

    xdata= np.asarray(resR.split(),dtype='int').reshape(-1,32) # split across TX
    inx= xdata>=2047
    xdata[inx]= xdata[inx]-4096
    
    ydata= xdata.reshape(1,-1,32,order='A').swapaxes(1,0) # time (2042), TX (4), RX (8)
                
#    xcut= ydata[350:-1-110,:]
    xcut= ydata[200:-1-10,:]
#    xcut= ydata
    
    ycut= xcut-np.mean(xcut,axis=0)[None,:]
    
    ycutc= ycut[:,:,Real_index]+1j*ycut[:,:,Imag_index]
    
    xwi= ycutc*2*np.hanning(ycutc.shape[0])[:,None,None]
    
    xwz= np.vstack((xwi,np.zeros((2048-xwi.shape[0],1,16))))
                
    xff_uo=np.fft.fft(xwz,axis=0)*sfact

    return xff_uo,xcut

def rawdata_to_shaped_stssys_2TX(resR,Real_index,Imag_index,sfact):

    xdata= np.asarray(resR.split(),dtype='int').reshape(-1,32) # split across TX
    inx= xdata>=2047
    xdata[inx]= xdata[inx]-4096
    
    ydata= xdata.reshape(2,-1,32,order='A').swapaxes(1,0) # time (2042), TX (4), RX (8)
                
#    xcut= ydata[350:-1-110,:]
    xcut= ydata[200:-1-10,:]
#    xcut= ydata
    
    ycut= xcut-np.mean(xcut,axis=0)[None,:]
    
    ycutc= ycut[:,:,Real_index]+1j*ycut[:,:,Imag_index]
    
    xwi= ycutc*2*np.hanning(ycutc.shape[0])[:,None,None]
    
    xwz= np.vstack((xwi,np.zeros((2048-xwi.shape[0],2,16))))
                
    xff_uo=np.fft.fft(xwz,axis=0)*sfact

    return xff_uo,xcut


def rawdata_to_shaped_stssys_nTX(resR,Real_index,Imag_index,sfact,nTX):

    xdata= np.asarray(resR.split(),dtype='int').reshape(-1,32) # split across TX
    inx= xdata>=2047
    xdata[inx]= xdata[inx]-4096
    
    ydata= xdata.reshape(nTX,-1,32,order='A').swapaxes(1,0) # time (2042), TX (4), RX (8)
                
#    xcut= ydata[350:-1-110,:]
    xcut= ydata[200:-1-10,:]
#    xcut= ydata
    
    ycut= xcut-np.mean(xcut,axis=0)[None,:]
    
    ycutc= ycut[:,:,Real_index]+1j*ycut[:,:,Imag_index]
    
    xwi= ycutc*2*np.hanning(ycutc.shape[0])[:,None,None]
    
    xwz= np.vstack((xwi,np.zeros((2048-xwi.shape[0],nTX,16))))
                
    xff_uo=np.fft.fft(xwz,axis=0)*sfact

    return xff_uo,xcut


def re_order_for_cal_full(board_type,xff,rainx,txinx,rxinx,dead_inx_acc,mag_corr_fact):

    brx_dat_sampled= xff[rainx,txinx,rxinx]
    
    if (dead_inx_acc.size!=0):        
        brx_dat_sampled[dead_inx_acc]= brx_dat_sampled[dead_inx_acc-1] # dead rx channels    
        mag_corr_fact[dead_inx_acc]= mag_corr_fact[dead_inx_acc-1]

    if (board_type=='stssys'):    
        qtmp=np.reshape(brx_dat_sampled*mag_corr_fact,(16,16)) # gain compensation & reshape by tx,rx    
        brx_dat_fft= np.hstack((qtmp[0:8,:],qtmp[8:,:])) # regroup to get 8X32 array
    elif (board_type=='ststst'):    
        qtmp=np.reshape(brx_dat_sampled*mag_corr_fact,(4,4)) # gain compensation & reshape by tx,rx    
        brx_dat_fft= np.hstack((qtmp[0:2,:],qtmp[2:,:])) # regroup to get 2X8 array
                
    dis_dBm= 20*np.log10(np.abs(xff))+10        

    return brx_dat_fft,dis_dBm


def re_order_for_cal_half(board_type,xff,rainx,txinx,rxinx,dead_inx_acc,mag_corr_fact):

    brx_dat_sampled= xff[rainx,txinx,rxinx]
    
    if (dead_inx_acc.size!=0):        
        brx_dat_sampled[dead_inx_acc]= brx_dat_sampled[dead_inx_acc-1] # dead rx channels    
        mag_corr_fact[dead_inx_acc]= mag_corr_fact[dead_inx_acc-1]

    if (board_type=='stssys'):    
        seg1=brx_dat_sampled[0:4,:]
        seg2=brx_dat_sampled[8:12,:]
        np.dstack((seg1,seg2))
        
    elif (board_type=='ststst'):    
        qtmp=np.reshape(brx_dat_sampled*mag_corr_fact,(4,4)) # gain compensation & reshape by tx,rx    
        brx_dat_fft= np.hstack((qtmp[0:2,:],qtmp[2:,:])) # regroup to get 2X8 array
                
    dis_dBm= 20*np.log10(np.abs(xff))+10        

    return brx_dat_fft,dis_dBm

def create_pic_index(board_type,ref_index):

    if (board_type=='stssys'):
         rxinx,txinx,rainx= create_pic_index_stssys(ref_index)    
    elif (board_type=='ststst'):
         rxinx,txinx,rainx= create_pic_index_ststst(ref_index)
            
    return  rxinx,txinx,rainx


def create_pic_index_ststst(ref_index):
    
    rxinx= np.tile(np.arange(4),4)
    txinx= np.repeat(np.arange(4),4)    
    rainx= np.repeat(np.array([ref_index]),16)    

    return  rxinx,txinx,rainx   


def create_pic_index_stssys():
    
#    rxinx= np.tile(np.arange(16),16)
#    txinx= np.repeat(np.arange(16),16)
#    
#    rainx1= np.tile(np.repeat(np.array([20,21,23,24]),4),4)
#    rainx2= np.tile(np.repeat(np.array([19,20,21,22]),4),4)
#    rainx3= np.tile(np.repeat(np.array([16,17,18,20]),4),4)
#    rainx4= np.tile(np.repeat(np.array([18,19,20,21]),4),4)
#    
#    rainx= np.hstack((rainx1,rainx2,rainx3,rainx4))    

    rxinx= np.tile(np.arange(16),16)
    txinx= np.repeat(np.arange(16),16)
    
    rainx1= np.tile(np.tile(np.repeat(np.array([5,6,7,9]),4),4),2)
    rainx2= np.tile(np.tile(np.repeat(np.array([9,10,12,13]),4),4),2)
    
    rainx= np.hstack((rainx1,rainx2))    

    return  rxinx,txinx,rainx,rainx1,rainx2   


def create_mag_compensation():
    
    corr_down= 10    
    mag_comp= np.load('..\\calibrations\\mag_comp.npy')
    
    inx=np.where(mag_comp>-55)[0]
    board_median= np.median(mag_comp[inx])
    mag_comp[mag_comp<(board_median-corr_down)]=board_median-corr_down
    mag_corr_fact= 10**(-(mag_comp-board_median)/20)

    return mag_corr_fact


def dead_channel_indexing(board_type):
    
    if (board_type=='stssys'):
        dead_inx_acc= dead_channel_indexing_stssys()    
    elif (board_type=='ststst'):
        dead_inx_acc= dead_channel_indexing_ststst()
    
    return dead_inx_acc

         
def dead_channel_indexing_ststst():
    
    dead_inx_acc= np.array([])

    return dead_inx_acc


def dead_channel_indexing_stssys():
    
    dead_inx= np.array([5,13])
    dead_inx_acc= np.zeros(0).astype('int')
    
    for i in range(8):
        dead_inx_acc= np.append(dead_inx_acc,dead_inx+i*8)

    return dead_inx_acc


def apply_bin_shift(datain,rainx,txinx,rxinx,Np_valid,Nsensors):
    
    rainxstart= rainx-np.amin(rainx)
    
    dout= np.zeros((Np_valid,Nsensors)).astype('complex64')
        
    for i in range(Nsensors):
        dout[:,i]= datain[rainxstart[i]:rainxstart[i]+Np_valid,txinx[i],rxinx[i]]
        
    return dout

def apply_bin_shift_2TX(datain,rainx,txinx,rxinx,Np_valid,Nsensors):
    
    rano= np.append(np.arange(16),np.arange(16)+128)
    txsel= np.repeat(np.array([0,1]),16)
        
    rainxstart= rainx-np.amin(rainx)
    
    dout= np.zeros((Np_valid,Nsensors)).astype('complex64')
        
    for i in range(Nsensors):
        #print(i,txinx[rano[i]],rxinx[rano[i]],rainxstart[rano[i]])
        dout[:,i]= datain[rainxstart[rano[i]]:rainxstart[rano[i]]+Np_valid,txsel[i],rxinx[rano[i]]]
        
    return dout


def apply_simple_loss(board_type):

    cal_folder= '..\\calibrations\\'
    
    if (board_type=='stssys'):
         
        # tx compensation        
        #tx_comp= np.loadtxt('..\\calibrations\\tx_routing_losses.txt')
        tx_comp= np.loadtxt(cal_folder+'tx_routing_losses_extra_upper.txt')        
        tx_corr_full= np.repeat(np.tile(tx_comp,2),16)
    
        # rx compensation
        
        rx_comp= np.ones(16)    
        rx_comp[0]= 10**(6/20)
        rx_comp[2]= 10**(6/20)    
        rx_corr_full= np.tile(rx_comp,16)    
        mag_corr_fact= tx_corr_full*rx_corr_full

    elif (board_type=='ststst'):
        
        cal_file_phz= np.load(cal_folder+'good_01_calmat_02042018_3_inside.npy')
        cal_loss_mag= np.loadtxt(cal_folder+'ststest_txrx_loss.txt')    
        tx_mag= cal_loss_mag[0:4]
        rx_mag= cal_loss_mag[4:8]*10**(np.array([0,3,6,3])/20)
        mag_corr_fact= np.outer(tx_mag,rx_mag).flatten()

    
    return mag_corr_fact


def detect_bad_data(xdata):

    xdata_abs= np.abs(xdata)
    xdatd_abs= np.abs(np.diff(xdata,axis=0))

    log_no_satur= np.amax(xdata_abs) < 2047 # time series exceeds 95% of 2048
    log_no_glitc= np.amax(xdatd_abs) < 80 # delta in time series exceeds 60
       
    sat_inx=np.unravel_index(np.argmax(xdata_abs),xdata_abs.shape)   
    gli_inx=np.unravel_index(np.argmax(xdatd_abs),xdatd_abs.shape)

    return log_no_satur,log_no_glitc,sat_inx,gli_inx


def create_pic_index_stssys_flat(Nvalid,Nsensor,rainx1,rainx2):
             
    rainx= np.hstack((rainx1,rainx1))    

    
    indx_sen= np.repeat(np.arange(Nsensor),Nvalid)
    
    indx_tim=np.zeros(0).astype('int')
    
    ind_shi= rainx-np.amin(rainx)
    
    inx= np.arange(Nvalid)
        
    for i in range(Nsensor):
        indx_tim= np.append(indx_tim,inx+ind_shi[i])
    
    indx_list=[]
    indx_list.append(indx_sen)
    indx_list.append(indx_tim)

    return  indx_list


def pattern_equalization(key,fname,Luv,Gmax_no):
    from scipy import interpolate
        
    pat_file= np.loadtxt('..\\calibrations\\'+fname)
    ang= np.deg2rad(np.arange(-90,100,10))
    az_pat= pat_file[:,1::2]
    f = interpolate.interp1d(ang,az_pat,axis=0,kind='cubic')
    xnew= np.arctan(Luv[:,0]/Luv[:,2])

    if (key==1):
        ynew= f(xnew)
        ynorm= ynew-np.amax(ynew,axis=0)
        ygain= 10**(-ynorm/20)        
        ygain[ygain>Gmax_no]= Gmax_no
    elif (key==0):
        
        alpha=(Gmax_no-1)/np.amax(xnew)**2
        ygain= alpha*xnew**2+1
                
    return xnew,ygain


def dump_rawdata_npy_to_c(p,iframe,Nramps):

    filename= 'data_c_'+str(iframe)+'.txt'
    q= p.reshape(-1,Nramps,4)
    
    qz= np.dstack((q,np.zeros((q.shape[0],q.shape[1],16-q.shape[2]),dtype='complex128')))
    qz2d= qz.reshape(q.shape[0]*q.shape[1],16)
    np.savetxt(filename, qz2d.view(np.float64), delimiter=',', newline='\n')
    
    return

      