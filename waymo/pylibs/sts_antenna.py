# -*- coding: utf-8 -*-
"""
Created on Sat Oct  7 09:10:07 2017

@author: Apu
"""
import numpy as np
from pylibs import sts_passive
from pylibs import sts_matplotlib
from pylibs import sts_vector as st
import matplotlib.pyplot as plt
from pylibs import sts_spectral_estimation
import math

def comp_taylornb(Nd,ds,SLL,nb,Zmax):

    lenx= (Nd-1)*ds # total length
    
    OSR= 100 # oversampling factor for continous distribution 
    
    d= ds/OSR
    N= np.round(lenx/d+1).astype('int')
    z= np.linspace(-lenx/2,+lenx/2,N)
    zd= np.linspace(-lenx/2,+lenx/2,Nd)
        
    R= 10**(np.abs(SLL)/20)    
    A= (1/np.pi)*np.arccosh(R)    
    sigm= nb/np.sqrt(A**2+(nb-0.5)**2)
        
    SF= np.zeros(nb)
    
    for p in range(0,nb,1):    
        a1= (math.factorial(nb-1))**2    
        b1= math.factorial(nb-1+p)
        b2= math.factorial(nb-1-p)    
        alpha= a1/(b1*b2)
    
        sumx= 1    
    
        for m in range(1,nb,1):
            um= sigm*np.sqrt(A**2+(m-0.5)**2)     
            term= 1-(p/um)**2
            sumx= sumx*term
        
        SF[p]= sumx*alpha
    
    p= np.arange(nb)[1:]
    temp= np.cos(2*np.pi*np.outer(p,z/lenx))
    
    wt= (2*np.dot(temp.T,SF[1:])+1)/lenx
    wtx= np.abs(wt)/np.amax(np.abs(wt))

    wtd= np.interp(zd,z,wtx)
            
    return wtd,z,wtx    
    
    
def comp_taylor(N,SLL):
# ref 21.10 Taylor One-Parameter Source (Orifanidis-ewa)
    
    R= np.abs(SLL)
    piB= 0.76609*(R-13.26)**0.4+0.09834*(R-13.26)
    
    if (np.mod(N,2)==0):
        M= N//2
        m= np.linspace(1,M,M)
        k= np.i0(piB*np.sqrt(1-(m/(N//2))**2))
        wt= np.hstack((np.flipud(k),k))
    else:
        print('I am odd')
        M= (N-1)//2
        m= np.linspace(0,M,M+1)
        k= np.i0(piB*np.sqrt(1-(m/(N//2))**2))
        wt= np.hstack((np.flipud(k[1:]),k))

    return wt


def flatten_rx_on_tx(Lrx,Ltx):

    Lrxflat= np.zeros((0,3))
    for i in range(Ltx.shape[0]):
        Lrxflat= np.vstack((Lrxflat,Ltx[i,:]+Lrx))

    return Lrxflat


def get_pattern_comp(Luv,tiltx,plot_key):

    ang=np.arcsin(Luv[:,0]/Luv[:,2])
    gainx= np.abs(np.cos(ang-tiltx)**2)
    gaininv= 1/gainx
    gaindB= 20*np.log10(gainx)

    if (plot_key==1):
        ax = plt.subplot(121, projection='polar')  
        ax.plot(ang,gaindB,'-', color='r', linewidth=2,alpha=0.6)     
        ax.set_theta_offset(np.pi/2) 
        ax.set_theta_direction(-1) 
        ax.set_rmax(0) 
        ax.set_ylim(-30,00) 
        ax.set_yticks(range(-30, 0, 5)) 
        ax.set_xticks(np.arange(0,390,30)/180*np.pi)   
        ax.grid(True) 
        ax.set_title("TXSA, phi=0", va='bottom')
    
    return gaindB,gaininv


def comp_distance_matrix(Ltx,Lrx,Lob,c):

    Ntx= Ltx.shape[0]
    Nrx= Lrx.shape[0]
    
    dtx= np.linalg.norm(Ltx-Lob,axis=1)
    drx= np.linalg.norm(Lrx-Lob,axis=1)

    T= np.zeros((Ntx,Nrx))
    d= np.zeros((Ntx,Nrx))
    
    for i in range(Ntx):
         dto= dtx[i]+drx
         T[i,:]= dto/c
         d[i,:]= dto

    Td= T.flatten()
    
    return Td,d.flatten()


def comp_rx_sub_array(Wpatch,Lpatch,hsub,freq,lamo,tmetal,epsr,alpha,Wlinec,Dlinec,No,Npatch,lamref):
        
    # Build the ABCD of pieces:
    
    Yp= sts_passive.comp_ms_patch_gjb(Wpatch,Lpatch,hsub,freq,lamo)
    Ts= sts_passive.create_shunt_comp(Yp)
    
    effP,Zop= sts_passive.Z0_microstrip(Wpatch, tmetal, hsub, epsr)
    betag= sts_passive.beta_microstrip(freq,effP)
    
    GammaP= alpha+1j*betag
    Tp= sts_passive.create_tline_comp(GammaP,Lpatch,Zop)
    
    effL,Zol= sts_passive.Z0_microstrip(Wlinec, tmetal, hsub, epsr)
    betag= sts_passive.beta_microstrip(freq,effL)
    
    GammaL= alpha+1j*betag
    Tl= sts_passive.create_tline_comp(GammaL,Dlinec,Zol)
    
    
    # Cascade all
    
    Tstart= Ts
    Vexc=[]
    Vexc.append(1+0*freq)
    
    for i in range(Npatch):
        Tx= sts_passive.cascade_abcd(Tp,Tstart)
        Ty= sts_passive.cascade_abcd(Ts,Tx)
        Vexc.append(Ty[0,0,:])
        
        Tx= sts_passive.cascade_abcd(Tl,Ty)
        Ty= sts_passive.cascade_abcd(Ts,Tx)    
        Vexc.append(Ty[0,0,:])
        Tstart= np.copy(Ty)
    
    # Post processing - s parameters
    
    Zin= Tx[0,0,:]/Tx[1,0,:]
    S11= (Zin-Zol)/(Zin+Zol)
    S11_dB= 20*np.log10(np.abs(S11))
    
    # Plot the S11

    sts_matplotlib.plot_s11(freq,S11,S11_dB,Zol,9999)

    # Post processing - pattern
    
    LRXMA= np.zeros(2*Npatch)
    
    sumx=0
    for i in range(2*Npatch):
        LRXMA[i]= sumx
        if (np.mod(i,2)==0):
            sumx= sumx+Lpatch
        else:
            sumx= sumx+Dlinec
    
    Nthe=1001
    Nphi=3
    
    Rfar= 1
    Lsc,angt= st.gen_points_pattern_cut(Rfar,Nthe,Nphi)
    
    un= np.array([0,0,1])
    beta= 2*np.pi/lamref
    CRXSA= np.zeros((2*Npatch,3))
    CRXSA[:,1]= LRXMA
    PaRX=0
    
    EP_RX= comp_mspatch_EP(Lsc,un,PaRX,beta,hsub)
    w=np.array(Vexc)[0:2*Npatch,No]
    P_eRX= comp_mspatch_SA_weights(Lsc,w,CRXSA,beta)
    
    bpat= P_eRX*EP_RX
    bpat_1d= np.reshape(bpat,(Nthe,Nphi),order='F')
    
    bpat_1d_dB= 20*np.log10(np.abs(bpat_1d))
    bpat_1d_dB=bpat_1d_dB-np.amax(bpat_1d_dB) 
    
    sts_matplotlib.plot_pattern_polar_simple(angt,bpat_1d_dB,1234)
    
    return


def set_sensor_and_sequence_sts_system_board_ClarionSRR_alpha(lamo,Tx_yRef,Rx_yRef):

    # No of IC, RX, TX
    
    Nic= 6
    ic_xpitch= 8.8 #milli-meter
    
    Ntx= Nic*4
    Nrx= Nic*4

    # Element & substrate
    
    hsub= 10*25.4e-6
    PaRX=np.array([1221.74,993.14])*1e-6
    PaTX=np.array([1221.74,993.14])*1e-6

    DTXMA= np.array([0,1900])*1e-6/lamo # not used
    NTXMA= np.array([2,8]) # not used
    
    DRXMA= np.array([0.5,0]) # set the RXMA pitch
    NRXMA= np.array([Nrx,1])
    
    NTXSA= np.array([1, 6]) # TX sub-array grid
    NRXSA= np.array([1, 6]) # RX sub-array grid
    DTXSA= np.array([0,2134])*1e-6/lamo # TX sub-array pitch   
    DRXSA= np.array([0,2134])*1e-6/lamo # RX sub-array pitch

    CTXSA,CRXSA= compute_sa_locations(NTXSA,DTXSA,NRXSA,DRXSA) #sub-array locations
    LTXMX,LRXMA= compute_sa_locations(NTXMA,DTXMA,NRXMA,DRXMA) #RX main-array locations

    LRXMA= LRXMA+np.array([0,Rx_yRef*1e-3/lamo-NRXSA[1]*DRXSA[1]*1.00,0])

    TX0= np.array([0,Tx_yRef*1e-3/lamo+NTXSA[1]*DTXSA[1]*1.00,0])
    
    TX_px1= 0.5
    TX_py1= 0

    TX_px2= 0.5
    TX_py2= 1.0

    TX_px3= 0.5
    TX_py3= 0
        
    LTXMA= np.zeros((Ntx,3))    
    TXselx= np.arange(Ntx)    
#    TXsely= np.hstack((np.zeros(4,dtype='int'),np.arange(Ntx-8)+1,np.zeros(4,dtype='int')))
    TXsely= np.hstack((np.zeros(4,dtype='int'),np.repeat(np.arange(0,Ntx-8,2),2)+2,np.zeros(4,dtype='int')))
        
    for i in range(0,4,1):
        LTXMA[i,:]= TX0+np.array([TX_px1*TXselx[i],TX_py1*TXsely[i],0])

    for i in range(4,20,1):
        LTXMA[i,:]= TX0+np.array([TX_px2*TXselx[i],TX_py2*TXsely[i],0])

    for i in range(20,Ntx,1):
        LTXMA[i,:]= TX0+np.array([(Nrx-20)*TX_px1+TX_px3*TXselx[i],TX_py3*TXsely[i],0])
    
    LTX_center= (np.amax(LTXMA,axis=0)-np.amin(LTXMA,axis=0))*0.5
    
    LTXMA= LTXMA-np.amin(LTXMA,axis=0)*np.array([1,0,0])-LTX_center*np.array([1,0,0])
        
    return Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA


def set_sensor_and_sequence_sts_system_board_ClarionLRR_alpha(lamo,Tx_yRef,Rx_yRef):

    # No of IC, RX, TX
    
    Nic= 6
#    ic_xpitch= 8.8 #milli-meter
    ic_xpitch= 8.8+1.5 #milli-meter
    
    Ntx= Nic*4
    Nrx= Nic*4

    # Element & substrate
    
    hsub= 10*25.4e-6
    PaRX=np.array([1221.74,993.14])*1e-6
    PaTX=np.array([1221.74,993.14])*1e-6

    DTXMA= np.array([0,1900])*1e-6/lamo # not used
    NTXMA= np.array([2,8]) # not used
    
    DRXMA= np.array([0.6,0]) # set the RXMA pitch
    NRXMA= np.array([Nrx,1])
    
    NTXSA= np.array([1, 6]) # TX sub-array grid
    NRXSA= np.array([1, 6]) # RX sub-array grid
    DTXSA= np.array([0,2134])*1e-6/lamo # TX sub-array pitch   
    DRXSA= np.array([0,2134])*1e-6/lamo # RX sub-array pitch

    CTXSA,CRXSA= compute_sa_locations(NTXSA,DTXSA,NRXSA,DRXSA) #sub-array locations
    LTXMX,LRXMA= compute_sa_locations(NTXMA,DTXMA,NRXMA,DRXMA) #RX main-array locations

    LRXMA= LRXMA+np.array([0,Rx_yRef*1e-3/lamo-NRXSA[1]*DRXSA[1]*1.00,0])

    TX0= np.array([0,Tx_yRef*1e-3/lamo+NTXSA[1]*DTXSA[1]*1.00,0])
    
    TX_px1= 0.6
    TX_py1= 0

    TX_px2= 0.6
    TX_py2= 2.0

    TX_px3= 0.6
    TX_py3= 0
        
    LTXMA= np.zeros((Ntx,3))    
    TXselx= np.arange(Ntx)    
#    TXsely= np.hstack((np.zeros(4,dtype='int'),np.arange(Ntx-8)+1,np.zeros(4,dtype='int')))
    TXsely= np.hstack((np.zeros(4,dtype='int'),np.repeat(np.arange(0,Ntx-8,2),2)+2,np.zeros(4,dtype='int')))
        
    for i in range(0,4,1):
        LTXMA[i,:]= TX0+np.array([TX_px1*TXselx[i],TX_py1*TXsely[i],0])

    for i in range(4,20,1):
        LTXMA[i,:]= TX0+np.array([TX_px2*TXselx[i],TX_py2*TXsely[i],0])

    for i in range(20,Ntx,1):
        LTXMA[i,:]= TX0+np.array([(Nrx-20)*TX_px1+TX_px3*TXselx[i],TX_py3*TXsely[i],0])
    
    LTX_center= (np.amax(LTXMA,axis=0)-np.amin(LTXMA,axis=0))*0.5
    
    LTXMA= LTXMA-np.amin(LTXMA,axis=0)*np.array([1,0,0])-LTX_center*np.array([1,0,0])
        
    return Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA


def set_sensor_and_sequence_sts_system_board_System_4IC_ver1(lamo,Tx_yRef,Rx_yRef):

    # No of IC, RX, TX
    
    Nic= 4
    ic_xpitch= 8.8 #milli-meter
    
    Ntx= Nic*4
    Nrx= Nic*4

    # Element & substrate
    
    hsub= 10*25.4e-6
    PaRX=np.array([1221.74,993.14])*1e-6
    PaTX=np.array([1221.74,993.14])*1e-6

    DTXMA= np.array([0,1900])*1e-6/lamo # not used
    NTXMA= np.array([2,8]) # not used
    
    DRXMA= np.array([0.5,0]) # set the RXMA pitch
    NRXMA= np.array([Nrx,1])
    
    NTXSA= np.array([1, 6]) # TX sub-array grid
    NRXSA= np.array([1, 6]) # RX sub-array grid
    DTXSA= np.array([0,2134])*1e-6/lamo # TX sub-array pitch   
    DRXSA= np.array([0,2134])*1e-6/lamo # RX sub-array pitch

    CTXSA,CRXSA= compute_sa_locations(NTXSA,DTXSA,NRXSA,DRXSA) #sub-array locations
    LTXMX,LRXMA= compute_sa_locations(NTXMA,DTXMA,NRXMA,DRXMA) #RX main-array locations

    LRXMA= LRXMA+np.array([0,Rx_yRef*1e-3/lamo-NRXSA[1]*DRXSA[1]*1.00,0])

    TX0= np.array([0,Tx_yRef*1e-3/lamo+NTXSA[1]*DTXSA[1]*1.00,0])
    
    TX_px1= 0.5
    TX_py1= 0

    TX_px2= 0.5
    TX_py2= 0.50

    TX_px3= 0.5
    TX_py3= 0
        
    LTXMA= np.zeros((Ntx,3))    
    TXselx= np.arange(Ntx)    
    TXsely= np.hstack((np.zeros(4,dtype='int'),np.arange(Ntx-8)+1,np.zeros(4,dtype='int')))
    
    for i in range(0,4,1):
        LTXMA[i,:]= TX0+np.array([TX_px1*TXselx[i],TX_py1*TXsely[i],0])

    for i in range(4,12,1):
        LTXMA[i,:]= TX0+np.array([TX_px2*TXselx[i],TX_py2*TXsely[i],0])

    for i in range(12,Ntx,1):
        LTXMA[i,:]= TX0+np.array([(Nrx-12)*TX_px1+TX_px3*TXselx[i],TX_py3*TXsely[i],0])
    
    LTX_center= (np.amax(LTXMA,axis=0)-np.amin(LTXMA,axis=0))*0.5
    
    LTXMA= LTXMA-np.amin(LTXMA,axis=0)*np.array([1,0,0])-LTX_center*np.array([1,0,0])
        
    return Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA


def set_sensor_and_sequence_sts_system_board_ClarionSRR(lamo,Tx_yRef,Rx_yRef):

    # No of IC, RX, TX
    
    Nic= 6
    ic_xpitch= 8.8 #milli-meter
    
    Ntx= Nic*4
    Nrx= Nic*4

    # Element & substrate
    
    hsub= 10*25.4e-6
    PaRX=np.array([1221.74,993.14])*1e-6
    PaTX=np.array([1221.74,993.14])*1e-6

    DTXMA= np.array([0,1900])*1e-6/lamo # not used
    NTXMA= np.array([2,8]) # not used
    
    DRXMA= np.array([0.5,0]) # set the RXMA pitch
    NRXMA= np.array([Nrx,1])
    
    NTXSA= np.array([1, 6]) # TX sub-array grid
    NRXSA= np.array([1, 6]) # RX sub-array grid
    DTXSA= np.array([0,2134])*1e-6/lamo # TX sub-array pitch   
    DRXSA= np.array([0,2134])*1e-6/lamo # RX sub-array pitch

    CTXSA,CRXSA= compute_sa_locations(NTXSA,DTXSA,NRXSA,DRXSA) #sub-array locations
    LTXMX,LRXMA= compute_sa_locations(NTXMA,DTXMA,NRXMA,DRXMA) #RX main-array locations

    LRXMA= LRXMA+np.array([0,Rx_yRef*1e-3/lamo-NRXSA[1]*DRXSA[1]*1.00,0])

    TX0= np.array([0,Tx_yRef*1e-3/lamo+NTXSA[1]*DTXSA[1]*1.00,0])
    
    TX_px1= 0.5
    TX_py1= 0

    TX_px2= 0.5
    TX_py2= 0.84

    TX_px3= 0.5
    TX_py3= 0
        
    LTXMA= np.zeros((Ntx,3))    
    TXselx= np.arange(Ntx)    
    TXsely= np.hstack((np.zeros(4,dtype='int'),np.arange(Ntx-8)+1,np.zeros(4,dtype='int')))
    
    for i in range(0,4,1):
        LTXMA[i,:]= TX0+np.array([TX_px1*TXselx[i],TX_py1*TXsely[i],0])

    for i in range(4,20,1):
        LTXMA[i,:]= TX0+np.array([TX_px2*TXselx[i],TX_py2*TXsely[i],0])

    for i in range(20,Ntx,1):
        LTXMA[i,:]= TX0+np.array([(Nrx-20)*TX_px1+TX_px3*TXselx[i],TX_py3*TXsely[i],0])
    
    LTX_center= (np.amax(LTXMA,axis=0)-np.amin(LTXMA,axis=0))*0.5
    
    LTXMA= LTXMA-np.amin(LTXMA,axis=0)*np.array([1,0,0])-LTX_center*np.array([1,0,0])
        
    return Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA


def set_sensor_and_sequence_sts_system_board_ClarionLRR(lamo,Tx_yRef,Rx_yRef):

    # No of IC, RX, TX
    
    Nic= 6
    ic_xpitch= 8.8+1.5 #milli-meter
    
    Ntx= Nic*4
    Nrx= Nic*4

    # Element & substrate
    
    hsub= 10*25.4e-6
    PaRX=np.array([1221.74,993.14])*1e-6
    PaTX=np.array([1221.74,993.14])*1e-6

    DTXMA= np.array([0,1900])*1e-6/lamo # not used
    NTXMA= np.array([2,8]) # not used
    
    DRXMA= np.array([0.6,0]) # set the RXMA pitch
    NRXMA= np.array([Nrx,1])
    
    NTXSA= np.array([1, 6]) # TX sub-array grid
    NRXSA= np.array([1, 6]) # RX sub-array grid
    DTXSA= np.array([0,2134])*1e-6/lamo # TX sub-array pitch   
    DRXSA= np.array([0,2134])*1e-6/lamo # RX sub-array pitch

    CTXSA,CRXSA= compute_sa_locations(NTXSA,DTXSA,NRXSA,DRXSA) #sub-array locations
    LTXMX,LRXMA= compute_sa_locations(NTXMA,DTXMA,NRXMA,DRXMA) #RX main-array locations

    LRXMA= LRXMA+np.array([0,Rx_yRef*1e-3/lamo-NRXSA[1]*DRXSA[1]*1.00,0])

    TX0= np.array([0,Tx_yRef*1e-3/lamo+NTXSA[1]*DTXSA[1]*1.00,0])
    
    TX_px1= 0.6
    TX_py1= 0

    TX_px2= 0.6
    TX_py2= 1.58

    TX_px3= 0.6
    TX_py3= 0
        
    LTXMA= np.zeros((Ntx,3))    
    TXselx= np.arange(Ntx)    
    TXsely= np.hstack((np.zeros(4,dtype='int'),np.arange(Ntx-8)+1,np.zeros(4,dtype='int')))
    
    for i in range(0,4,1):
        LTXMA[i,:]= TX0+np.array([TX_px1*TXselx[i],TX_py1*TXsely[i],0])

    for i in range(4,20,1):
        LTXMA[i,:]= TX0+np.array([TX_px2*TXselx[i],TX_py2*TXsely[i],0])

    for i in range(20,Ntx,1):
        LTXMA[i,:]= TX0+np.array([(Nrx-20)*TX_px1+TX_px3*TXselx[i],TX_py3*TXsely[i],0])
    
    LTX_center= (np.amax(LTXMA,axis=0)-np.amin(LTXMA,axis=0))*0.5
    
    LTXMA= LTXMA-np.amin(LTXMA,axis=0)*np.array([1,0,0])-LTX_center*np.array([1,0,0])
        
    return Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA


def set_sensor_and_sequence_sts_test_board_ststest1p0_rev2(lamo,Tx_yRef,Rx_yRef):

    #Tx_yRef= +12.04-2.36-5.46-0.5
    #Rx_yRef= -12.04+2.36+5.46+0.5
    # No of IC, RX, TX
    
    Nic= 1
    ic_xpitch= 8.8 #milli-meter
    
    Ntx= Nic*4
    Nrx= Nic*4

    # Element & substrate
    
    hsub= 10*25.4e-6
    PaRX=np.array([1221.74,993.14])*1e-6
    PaTX=np.array([1221.74,993.14])*1e-6

    DTXMA= np.array([0,1900])*1e-6/lamo # not used
    NTXMA= np.array([2,8]) # not used
    
    DRXMA= np.array([2000,0])*1e-6/lamo # set the RXMA pitch
    NRXMA= np.array([Nrx,1])
    
    NTXSA= np.array([1, 4]) # TX sub-array grid
    NRXSA= np.array([1, 4]) # RX sub-array grid
    DTXSA= np.array([0,2080])*1e-6/lamo # TX sub-array pitch   
    DRXSA= np.array([0,2080])*1e-6/lamo # RX sub-array pitch

    CTXSA,CRXSA= compute_sa_locations(NTXSA,DTXSA,NRXSA,DRXSA) #sub-array locations
    LTXMX,LRXMA= compute_sa_locations(NTXMA,DTXMA,NRXMA,DRXMA) #RX main-array locations

    LRXMA= LRXMA+np.array([0,Rx_yRef*1e-3/lamo-NRXSA[1]*DRXSA[1]*1.00,0])

    TX0= np.array([0,Tx_yRef*1e-3/lamo+NTXSA[1]*DTXSA[1]*1.00,0])
    
    TX_px1= 2000*1e-6/lamo
    TX_py1= 0

    TX_px2= 2000*1e-6/lamo
    TX_py2= 2000*1e-6/lamo

    TX_px3= 2000*1e-6/lamo
    TX_py3= 0
        
    LTXMA= np.zeros((Ntx,3))    
    TXselx= np.arange(Ntx)    
    TXsely= np.hstack((np.zeros(1,dtype='int'),np.arange(Ntx-2)+1,np.zeros(1,dtype='int')))
    
    for i in range(0,1,1):
        LTXMA[i,:]= TX0+np.array([TX_px1*TXselx[i],TX_py1*TXsely[i],0])

    for i in range(1,3,1):
        LTXMA[i,:]= TX0+np.array([TX_px2*TXselx[i],TX_py2*TXsely[i],0])

    for i in range(3,Ntx,1):
        LTXMA[i,:]= TX0+np.array([(Nrx-3)*TX_px1+TX_px3*TXselx[i],TX_py3*TXsely[i],0])
    
    LTX_center= (np.amax(LTXMA,axis=0)-np.amin(LTXMA,axis=0))*0.5
    
    LTXMA= LTXMA-np.amin(LTXMA,axis=0)*np.array([1,0,0])-LTX_center*np.array([1,0,0])
        
    return Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA


def set_sensor_and_sequence_sts_test_board_ststest1p0_rev4(lamo,Tx_yRef,Rx_yRef):

    #Tx_yRef= +12.04-2.36-5.46-0.5
    #Rx_yRef= -12.04+2.36+5.46+0.5
    # No of IC, RX, TX
    
    Nic= 1
    ic_xpitch= 8.8 #milli-meter
    
    Ntx= Nic*4
    Nrx= Nic*4

    # Element & substrate
    
    hsub= 10*25.4e-6
    PaRX=np.array([1221.74,993.14])*1e-6
    PaTX=np.array([1221.74,993.14])*1e-6

    DTXMA= np.array([0,1900])*1e-6/lamo # not used
    NTXMA= np.array([2,8]) # not used
    
    DRXMA= np.array([2000,0])*1e-6/lamo # set the RXMA pitch
    NRXMA= np.array([Nrx,1])
    
    NTXSA= np.array([1, 4]) # TX sub-array grid
    NRXSA= np.array([1, 4]) # RX sub-array grid
    DTXSA= np.array([0,2080])*1e-6/lamo # TX sub-array pitch   
    DRXSA= np.array([0,2080])*1e-6/lamo # RX sub-array pitch

    CTXSA,CRXSA= compute_sa_locations(NTXSA,DTXSA,NRXSA,DRXSA) #sub-array locations
    LTXMX,LRXMA= compute_sa_locations(NTXMA,DTXMA,NRXMA,DRXMA) #RX main-array locations

    LRXMA= LRXMA+np.array([0,Rx_yRef*1e-3/lamo-NRXSA[1]*DRXSA[1]*1.00,0])

    TX0= np.array([0,Tx_yRef*1e-3/lamo+NTXSA[1]*DTXSA[1]*1.00,0])
    
    TX_px1= 2000*1e-6/lamo
    TX_py1= 0

    TX_px2= 2000*1e-6/lamo
    TX_py2= 2000*1e-6/lamo

    TX_px3= (4.0/2.0)*2000*1e-6/lamo
    TX_py3= 0

    TX_px4= (8.0/3.0)*2000*1e-6/lamo
    TX_py4= 0
    
        
    LTXMA= np.zeros((Ntx,3))    
    TXselx= np.arange(Ntx)    
    TXsely= np.hstack((np.zeros(1,dtype='int'),np.arange(Ntx-3)+1,np.zeros(1,dtype='int'),np.zeros(1,dtype='int')))
    
    for i in range(0,1,1):
        LTXMA[i,:]= TX0+np.array([TX_px1*TXselx[i],TX_py1*TXsely[i],0])

    for i in range(1,2,1):
        LTXMA[i,:]= TX0+np.array([TX_px2*TXselx[i],TX_py2*TXsely[i],0])

    for i in range(2,3,1):
        LTXMA[i,:]= TX0+np.array([TX_px3*TXselx[i],TX_py3*TXsely[i],0])

    for i in range(3,Ntx,1):
        LTXMA[i,:]= TX0+np.array([TX_px4*TXselx[i],TX_py4*TXsely[i],0])
    
    LTX_center= (np.amax(LTXMA,axis=0)-np.amin(LTXMA,axis=0))*0.5
    
    LTXMA= LTXMA-np.amin(LTXMA,axis=0)*np.array([1,0,0])-LTX_center*np.array([1,0,0])
        
    return Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA


def set_sensor_and_sequence_sts_system_board_Zoox_Az(lamo,Tx_yRef,Rx_yRef):

    #Tx_yRef= +12.04-2.36-5.46-0.5
    #Rx_yRef= -12.04+2.36+5.46+0.5
    # No of IC, RX, TX
    
    Nic= 1
    ic_xpitch= 8.8 #milli-meter
    
    Ntx= Nic*4
    Nrx= Nic*4

    # Element & substrate
    
    hsub= 10*25.4e-6
    PaRX=np.array([1221.74,993.14])*1e-6
    PaTX=np.array([1221.74,993.14])*1e-6

    DTXMA= np.array([0,1900])*1e-6/lamo # not used
    NTXMA= np.array([2,8]) # not used
    
    DRXMA= np.array([2000,0])*1e-6/lamo # set the RXMA pitch
    NRXMA= np.array([Nrx,1])
    
    NTXSA= np.array([1, 4]) # TX sub-array grid
    NRXSA= np.array([1, 4]) # RX sub-array grid
    DTXSA= np.array([0,2080])*1e-6/lamo # TX sub-array pitch   
    DRXSA= np.array([0,2080])*1e-6/lamo # RX sub-array pitch

    CTXSA,CRXSA= compute_sa_locations(NTXSA,DTXSA,NRXSA,DRXSA) #sub-array locations
    LTXMX,LRXMA= compute_sa_locations(NTXMA,DTXMA,NRXMA,DRXMA) #RX main-array locations

    LRXMA= LRXMA+np.array([0,Rx_yRef*1e-3/lamo-NRXSA[1]*DRXSA[1]*1.00,0])

    TX0= np.array([0,Tx_yRef*1e-3/lamo+NTXSA[1]*DTXSA[1]*1.00,0])
    
    TX_px1= 4*2000*1e-6/lamo
    TX_py1= 0
        
    LTXMA= np.zeros((Ntx,3))    
    
    for i in range(0,4,1):
        LTXMA[i,:]= TX0+np.array([i*TX_px1,TX_py1,0])
    
    LTX_center= (np.amax(LTXMA,axis=0)-np.amin(LTXMA,axis=0))*0.5
    
    LTXMA= LTXMA-np.amin(LTXMA,axis=0)*np.array([1,0,0])-LTX_center*np.array([1,0,0])
        
    return Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA


def set_sensor_and_sequence_sts_system_board_Zoox_El(lamo,Tx_yRef,Rx_yRef):

    #Tx_yRef= +12.04-2.36-5.46-0.5
    #Rx_yRef= -12.04+2.36+5.46+0.5
    # No of IC, RX, TX
    
    Nic= 1
    ic_xpitch= 8.8 #milli-meter
    
    Ntx= Nic*4
    Nrx= Nic*4

    # Element & substrate
    
    hsub= 10*25.4e-6
    PaRX=np.array([1221.74,993.14])*1e-6
    PaTX=np.array([1221.74,993.14])*1e-6

    DTXMA= np.array([0,1900])*1e-6/lamo # not used
    NTXMA= np.array([2,8]) # not used
    
    DRXMA= np.array([2000,0])*1e-6/lamo # set the RXMA pitch
    NRXMA= np.array([Nrx,1])
    
    NTXSA= np.array([1, 4]) # TX sub-array grid
    NRXSA= np.array([1, 4]) # RX sub-array grid
    DTXSA= np.array([0,2080])*1e-6/lamo # TX sub-array pitch   
    DRXSA= np.array([0,2080])*1e-6/lamo # RX sub-array pitch

    CTXSA,CRXSA= compute_sa_locations(NTXSA,DTXSA,NRXSA,DRXSA) #sub-array locations
    LTXMX,LRXMA= compute_sa_locations(NTXMA,DTXMA,NRXMA,DRXMA) #RX main-array locations

    LRXMA= LRXMA+np.array([0,Rx_yRef*1e-3/lamo-NRXSA[1]*DRXSA[1]*1.00,0])

    TX0= np.array([0,Tx_yRef*1e-3/lamo+NTXSA[1]*DTXSA[1]*1.00,0])
    
    TX_px1= 2000*1e-6/lamo
    TX_py1= 4*(0.50/0.50)*2000*1e-6/lamo/3
    TX_en= np.array([0,0,0,1])
        
    LTXMA= np.zeros((Ntx,3))    
    
    for i in range(0,4,1):
        LTXMA[i,:]= TX0+np.array([i*TX_px1+TX_en[i]*TX_px1,i*TX_py1*TX_en[i],0])

    RX0= np.array([0,Rx_yRef,0])

    RX_px1= 2000*1e-6/lamo
    RX_py1= (0.50/0.50)*2000*1e-6/lamo

    for i in range(0,4,1):
        LRXMA[i,:]= RX0+np.array([i*RX_px1,(i-3)*RX_py1,0])

    LRX_center= (np.amax(LRXMA,axis=0)-np.amin(LRXMA,axis=0))*0.5
    LRXMA= LRXMA-np.amin(LRXMA,axis=0)*np.array([1,0,0])-LRX_center*np.array([1,0,0])
    
    LTX_center= (np.amax(LTXMA,axis=0)-np.amin(LTXMA,axis=0))*0.5
    
    LTXMA= LTXMA-np.amin(LTXMA,axis=0)*np.array([1,0,0])-LTX_center*np.array([1,0,0])
        
    return Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA


def set_sensor_and_sequence_sts_system_board_Visteon_El(lamo,Tx_yRef,Rx_yRef):

    #Tx_yRef= +12.04-2.36-5.46-0.5
    #Rx_yRef= -12.04+2.36+5.46+0.5
    # No of IC, RX, TX
    
    Nic= 1
    ic_xpitch= 8.8 #milli-meter
    
    Ntx= Nic*4
    Nrx= Nic*4

    # Element & substrate
    
    hsub= 10*25.4e-6
    PaRX=np.array([1221.74,993.14])*1e-6
    PaTX=np.array([1221.74,993.14])*1e-6

    DTXMA= np.array([0,1900])*1e-6/lamo # not used
    NTXMA= np.array([2,8]) # not used
    
    DRXMA= np.array([2000,4000])*1e-6/lamo # set the RXMA pitch
    NRXMA= np.array([Nrx,1])
    
    NTXSA= np.array([1, 4]) # TX sub-array grid
    NRXSA= np.array([1, 4]) # RX sub-array grid
    DTXSA= np.array([0,2080])*1e-6/lamo # TX sub-array pitch   
    DRXSA= np.array([0,2080])*1e-6/lamo # RX sub-array pitch

    CTXSA,CRXSA= compute_sa_locations(NTXSA,DTXSA,NRXSA,DRXSA) #sub-array locations
    LTXMX,LRXMA= compute_sa_locations(NTXMA,DTXMA,NRXMA,DRXMA) #RX main-array locations

#    LRXMA= LRXMA+np.array([0,Rx_yRef*1e-3/lamo-NRXSA[1]*DRXSA[1]*1.00,0])
    LRXMA= LRXMA+np.array([0,Rx_yRef*1e-3/lamo-NRXSA[1]*DRXSA[1]*1.00,0])

    TX0= np.array([0,Tx_yRef*1e-3/lamo+NTXSA[1]*DTXSA[1]*1.00,0])
    
    TX_px1= 2000*1e-6/lamo
    TX_py1= 4*(0.50/0.50)*2000*1e-6/lamo/3
    TX_en= np.array([0,0,0,0])
        
    LTXMA= np.zeros((Ntx,3))    
    
    for i in range(0,4,1):
        LTXMA[i,:]= TX0+np.array([i*TX_px1+TX_en[i]*TX_px1,i*TX_py1*TX_en[i],0])

    RX0= np.array([0,Rx_yRef,0])

    RX_px1= 2000*1e-6/lamo
    RX_py1= (1.00/0.50)*2000*1e-6/lamo

    for i in range(0,4,1):
        LRXMA[i,:]= RX0+np.array([i*RX_px1,(i-3)*RX_py1,0])

    LRX_center= (np.amax(LRXMA,axis=0)-np.amin(LRXMA,axis=0))*0.5
    LRXMA= LRXMA-np.amin(LRXMA,axis=0)*np.array([1,0,0])-LRX_center*np.array([1,0,0])
    
    LTX_center= (np.amax(LTXMA,axis=0)-np.amin(LTXMA,axis=0))*0.5
    
    LTXMA= LTXMA-np.amin(LTXMA,axis=0)*np.array([1,0,0])-LTX_center*np.array([1,0,0])
        
    return Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA


def set_sensor_and_sequence_sts_test_board_ststest1p4(lamo,Tx_yRef,Rx_yRef):

    #Tx_yRef= +12.04-2.36-5.46-0.5
    #Rx_yRef= -12.04+2.36+5.46+0.5
    # No of IC, RX, TX
    
    # 158.700, -139.860 (TX)
    # 158.698, -162.574 (RX)
    
    Nic= 1
    ic_xpitch= 8.8 #milli-meter
    
    Ntx= Nic*4
    Nrx= Nic*4

    # Element & substrate
    
    hsub= 10*25.4e-6
    PaRX=np.array([1221.74,993.14])*1e-6
    PaTX=np.array([1221.74,993.14])*1e-6

    DTXMA= np.array([0,1900])*1e-6/lamo # not used
    NTXMA= np.array([2,8]) # not used
    
    DRXMA= np.array([2200,0])*1e-6/lamo # set the RXMA pitch
    NRXMA= np.array([Nrx,1])
    
    NTXSA= np.array([1, 4]) # TX sub-array grid
    NRXSA= np.array([1, 4]) # RX sub-array grid
    DTXSA= np.array([0,2080])*1e-6/lamo # TX sub-array pitch   
    DRXSA= np.array([0,2080])*1e-6/lamo # RX sub-array pitch

    CTXSA,CRXSA= compute_sa_locations(NTXSA,DTXSA,NRXSA,DRXSA) #sub-array locations
    LTXMX,LRXMA= compute_sa_locations(NTXMA,DTXMA,NRXMA,DRXMA) #RX main-array locations

    LRXMA= LRXMA+np.array([0,Rx_yRef*1e-3/lamo-NRXSA[1]*DRXSA[1]*1.00,0])

    TX0= np.array([0,Tx_yRef*1e-3/lamo+NTXSA[1]*DTXSA[1]*1.00,0])
    
    TX_px1= 2200*1e-6/lamo
    TX_py1= 0

    TX_px2= 2200*1e-6/lamo
    TX_py2= 4000*1e-6/lamo

    TX_px3= 2200*1e-6/lamo
    TX_py3= 0
        
    LTXMA= np.zeros((Ntx,3))    
    TXselx= np.arange(Ntx)    
    TXsely= np.hstack((np.zeros(1,dtype='int'),np.arange(Ntx-2)+1,np.zeros(1,dtype='int')))
    
    for i in range(0,1,1):
        LTXMA[i,:]= TX0+np.array([TX_px1*TXselx[i],TX_py1*TXsely[i],0])

    for i in range(1,3,1):
        LTXMA[i,:]= TX0+np.array([TX_px2*TXselx[i],TX_py2*TXsely[i],0])

    for i in range(3,Ntx,1):
        LTXMA[i,:]= TX0+np.array([(Nrx-4)*TX_px1+TX_px3*TXselx[i],TX_py3*TXsely[i],0])
    
    LTX_center= (np.amax(LTXMA,axis=0)-np.amin(LTXMA,axis=0))*0.5
    
    LTXMA= LTXMA-np.amin(LTXMA,axis=0)*np.array([1,0,0])-LTX_center*np.array([1,0,0])
        
    return Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA

    
def set_antenna_geometry(platform_key,lamo,Tx_yRef,Rx_yRef):
    """ Setting Antenna Parameters based on UI    
    """
                       
    if (platform_key== 'SRR_F_MA_C_18_1020'):
        Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA= set_sensor_and_sequence_sts_system_board_ClarionSRR(lamo,Tx_yRef,Rx_yRef)
    elif (platform_key== 'LRR_F_SC_C_18_319'):
        Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA= set_sensor_and_sequence_sts_system_board_ClarionLRR(lamo,Tx_yRef,Rx_yRef)        
    elif (platform_key== 'MRR_F_SC_C_18_323'):
        Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA= set_sensor_and_sequence_sts_system_board_ClarionSRR(lamo,Tx_yRef,Rx_yRef)              
    elif (platform_key== 'ststest1p4'):
        Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA= set_sensor_and_sequence_sts_test_board_ststest1p4(lamo,Tx_yRef,Rx_yRef)        
    elif (platform_key== 'ststest1p0_rev2'):
        Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA= set_sensor_and_sequence_sts_test_board_ststest1p0_rev2(lamo,Tx_yRef,Rx_yRef)
    elif (platform_key== 'ststest1p0_rev4'):
        Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA= set_sensor_and_sequence_sts_test_board_ststest1p0_rev4(lamo,Tx_yRef,Rx_yRef)        
    elif (platform_key== 'System_4IC_ver1'):
        Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA= set_sensor_and_sequence_sts_system_board_System_4IC_ver1(lamo,Tx_yRef,Rx_yRef)
    elif (platform_key== 'Zoox_Az'):
        Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA= set_sensor_and_sequence_sts_system_board_Zoox_Az(lamo,Tx_yRef,Rx_yRef)
    elif (platform_key== 'Zoox_El'):
#        Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA= set_sensor_and_sequence_sts_system_board_Zoox_El(lamo,Tx_yRef,Rx_yRef)
        Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA= set_sensor_and_sequence_sts_system_board_Visteon_El(lamo,Tx_yRef,Rx_yRef)

                        
#   Mils to meter conversion
        
    return Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA


def create_antenna_frame(LTXMA,LRXMA):

    Np=101
    
    LTXRX= np.vstack((LTXMA,LRXMA))
    Lmin= np.amin(LTXRX,axis=0)
    Lmax= np.amax(LTXRX,axis=0)
    
    Ldel= Lmax-Lmin
    
    Lext= Ldel*4
    
    Lll= Lmin-Lext
    Lul= Lmax+Lext
    
    xval= np.linspace(Lll[0],Lul[0],Np)
    yval= np.linspace(Lll[1],Lul[1],Np)
    
    L1= np.hstack((xval[:,None],Lll[1]*np.ones((Np,1)),np.zeros((Np,1))))
    L2= np.hstack((Lul[0]*np.ones((Np,1)),yval[:,None],np.zeros((Np,1))))
    L3= np.hstack((xval[:,None],Lul[1]*np.ones((Np,1)),np.zeros((Np,1))))
    L4= np.hstack((Lll[0]*np.ones((Np,1)),yval[:,None],np.zeros((Np,1))))

    Ant_Frame= np.vstack((L1,L2,L3,L4))    

    return Ant_Frame    

    
def create_antenna_shapes(NRXSA,NTXSA,LRXMA,LTXMA,DRXSA,DTXSA,PaTX,PaRX,lamo):
    """ Compute Antenna Patch co-ordianates    
    """

    aTX= np.array([[0,0],[PaTX[0],0],[PaTX[0],PaTX[1]],[0,PaTX[1]],[0,0]])-PaTX/2
    aRX= np.array([[0,0],[PaRX[0],0],[PaRX[0],PaRX[1]],[0,PaRX[1]],[0,0]])-PaRX/2
    
    LRXSA= np.zeros((5,2,NRXSA.prod()))
    LTXSA= np.zeros((5,2,NTXSA.prod()))
    LRXMAs= LRXMA*lamo
    LTXMAs= LTXMA*lamo

    NTXo= (NTXSA-1)/2
    NRXo= (NRXSA-1)/2
             
    k=0
    for i in range(NRXSA[1]):
        for j in range(NRXSA[0]):
            LRXSA[:,:,k]= np.array([aRX[:,0]+(j-NRXo[0])*DRXSA[0]*lamo,aRX[:,1]+(i-NRXo[1])*DRXSA[1]*lamo]).T
            k +=1

    k=0
    for i in range(NTXSA[1]):
        for j in range(NTXSA[0]):
            LTXSA[:,:,k]= np.array([aTX[:,0]+(j-NTXo[0])*DTXSA[0]*lamo,aTX[:,1]+(i-NTXo[1])*DTXSA[1]*lamo]).T
            k +=1

    Ant_TX_Shapes= np.zeros((0,2))
    Ant_RX_Shapes= np.zeros((0,2))
    
    for k in range(LTXMA.shape[0]):
        for i in range(NTXSA.prod()):
            TX_patches= np.vstack((LTXSA[:,0,i]+LTXMAs[k,0],LTXSA[:,1,i]+LTXMAs[k,1])).T
            Ant_TX_Shapes= np.vstack((Ant_TX_Shapes,TX_patches))
            
    for k in range(LRXMA.shape[0]):
        for i in range(NRXSA.prod()):
            RX_patches= np.vstack((LRXSA[:,0,i]+LRXMAs[k,0],LRXSA[:,1,i]+LRXMAs[k,1])).T
            Ant_RX_Shapes= np.vstack((Ant_RX_Shapes,RX_patches))
                                
    return Ant_TX_Shapes,Ant_RX_Shapes


def compute_sa_locations(NTXSA,DTXSA,NRXSA,DRXSA):
        
    CRX= np.zeros((0,3))
    CTX= np.zeros((0,3))
         
    for i in range(NRXSA[1]):
        for j in range(NRXSA[0]):
            CRX= np.vstack((CRX,np.array([j*DRXSA[0],i*DRXSA[1],0]).T))

    for i in range(NTXSA[1]):
        for j in range(NTXSA[0]):
            CTX= np.vstack((CTX,np.array([j*DTXSA[0],i*DTXSA[1],0]).T))
     
    CTXSA= CTX-np.mean(CTX,axis=0)
    CRXSA= CRX-np.mean(CRX,axis=0)

    return CTXSA,CRXSA


def compute_antenna_pattern(Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,lamo):
           
    Nthe,Nphi,beta= 1001,3,2*np.pi/lamo
    theo,phio= np.array([0,0])

    LTXMA,LRXMA,CTXSA,CRXSA=lamo*LTXMA,lamo*LRXMA,lamo*CTXSA,lamo*CRXSA 
            
    Rfar= 1
    Lsc,angt= st.gen_points_pattern_cut(Rfar,Nthe,Nphi)

    un= np.array([0,0,1])

    f= prepare_EP_interp()
        
    EP_TX= comp_mspatch_EP_emprical(f,Lsc,un)
    EP_RX= comp_mspatch_EP_emprical(f,Lsc,un)
        
    P_eTX= comp_mspatch_SA(Lsc,CTXSA,beta)
    P_eRX= comp_mspatch_SA(Lsc,CRXSA,beta)
            
    tho= np.deg2rad(theo); pho= np.deg2rad(phio)    
    Lrefdir= np.array([np.sin(tho)*np.cos(pho),np.sin(tho)*np.sin(pho),np.cos(tho)])    
    
    pat_tx= comp_array_pattern(Lsc,Lrefdir,LTXMA,beta)
    pat_rx= comp_array_pattern(Lsc,Lrefdir,LRXMA,beta)
    pat_mo=  pat_tx*pat_rx
        
    P_tota= pat_mo*(P_eTX*P_eRX)*(EP_RX*EP_TX)

    P_TXSA= P_eTX*EP_TX
    P_RXSA= P_eRX*EP_RX

    Patt_Matrix= pattern_normalize(P_tota,angt,Nthe,Nphi)
    TXSA_Matrix= pattern_normalize(P_TXSA,angt,Nthe,Nphi)
    RXSA_Matrix= pattern_normalize(P_RXSA,angt,Nthe,Nphi)
                
    return Patt_Matrix,TXSA_Matrix,RXSA_Matrix


def compute_antenna_pattern_with_ADBF(Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,sts_vars):
           
    Nthe,Nphi,beta,lamo= sts_vars['Nthe'],sts_vars['Nphi'],sts_vars['beta'],sts_vars['lamo']
    theo,phio= sts_vars['ScanAngle'][0],sts_vars['ScanAngle'][1]
    thex,phix= sts_vars['ScanAngleSA'][0],sts_vars['ScanAngleSA'][1]

    LTXMA,LRXMA,CTXSA,CRXSA=lamo*LTXMA,lamo*LRXMA,lamo*CTXSA,lamo*CRXSA 

    tho= np.deg2rad(theo); pho= np.deg2rad(phio)    
    Lrefdir= np.array([np.sin(tho)*np.cos(pho),np.sin(tho)*np.sin(pho),np.cos(tho)])    

    tho= np.deg2rad(thex); pho= np.deg2rad(phix)    
    Lrefdirsa= np.array([np.sin(tho)*np.cos(pho),np.sin(tho)*np.sin(pho),np.cos(tho)])    
            
    Rfar= 1
    Lsc,angt= st.gen_points_pattern_cut(Rfar,Nthe,Nphi)

    un= np.array([0,0,1])

    f= prepare_EP_interp()
        
    EP_TX= comp_mspatch_EP_emprical(f,Lsc,un)
    EP_RX= comp_mspatch_EP_emprical(f,Lsc,un)
            
    w= np.ones(CTXSA.shape[0])
    P_eTX= comp_array_pattern_sa_abf(Lsc,Lrefdirsa,CTXSA,w,beta)
    Lrefdirsa= np.array([0,0,1])
    P_eRX= comp_array_pattern_sa_dbf(Lsc,Lrefdirsa,CRXSA,w,beta)
                
    pat_tx= comp_array_pattern(Lsc,Lrefdir,LTXMA,beta)
    pat_rx= comp_array_pattern(Lsc,Lrefdir,LRXMA,beta)
    pat_mo=  pat_tx*pat_rx

    np.save('pat_mo.npy',pat_mo)

#    print(pat_tx.shape,LTXMA.shape,LRXMA.shape,Lsc.shape)
        
    P_tota= pat_mo*(P_eTX*P_eRX)*(EP_RX*EP_TX)

    P_TXSA= P_eTX*EP_TX
    P_RXSA= P_eRX*EP_RX

    Patt_Matrix= pattern_normalize(P_tota,angt,Nthe,Nphi)
    TXSA_Matrix= pattern_normalize(P_TXSA,angt,Nthe,Nphi)
    RXSA_Matrix= pattern_normalize(P_RXSA,angt,Nthe,Nphi)
                
    return Patt_Matrix,TXSA_Matrix,RXSA_Matrix


def compute_antenna_pattern_mutual_coupling(Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,sts_vars,s21):
           
    Nthe,Nphi,beta,lamo= sts_vars['Nthe'],sts_vars['Nphi'],sts_vars['beta'],sts_vars['lamo']
    theo,phio= sts_vars['ScanAngle'][0],sts_vars['ScanAngle'][1]
    En_Plots= sts_vars['En_Plots']

    LTXMA,LRXMA,CTXSA,CRXSA=lamo*LTXMA,lamo*LRXMA,lamo*CTXSA,lamo*CRXSA 
            
    Rfar= 1
    Lsc,angt= st.gen_points_pattern_cut(Rfar,Nthe,Nphi)

    un= np.array([0,0,1])
        
    EP_TX= comp_mspatch_EP(Lsc,un,PaTX,beta,hsub)
    EP_RX= comp_mspatch_EP(Lsc,un,PaRX,beta,hsub)
    P_eTX= comp_mspatch_SA(Lsc,CTXSA,beta)
    P_eRX= comp_mspatch_SA(Lsc,CRXSA,beta)
            
    tho= np.deg2rad(theo); pho= np.deg2rad(phio)    
    Lrefdir= np.array([np.sin(tho)*np.cos(pho),np.sin(tho)*np.sin(pho),np.cos(tho)])    
    
    pat_tx= comp_array_pattern_with_mutual_coupling(Lsc,Lrefdir,LTXMA,beta,s21)
    pat_rx= comp_array_pattern_with_mutual_coupling(Lsc,Lrefdir,LRXMA,beta,s21)
    pat_mo=  pat_tx*pat_rx

    print(pat_tx.shape,LTXMA.shape,LRXMA.shape,Lsc.shape)
        
#    P_tota= pat_mo*(P_eTX*P_eRX)*(EP_RX*EP_TX)
    P_tota= pat_rx

    P_TXSA= P_eTX*EP_TX
    P_RXSA= P_eRX*EP_RX

    Patt_Matrix= pattern_normalize(P_tota,angt,Nthe,Nphi)
    TXSA_Matrix= pattern_normalize(P_TXSA,angt,Nthe,Nphi)
    RXSA_Matrix= pattern_normalize(P_RXSA,angt,Nthe,Nphi)
                
    return Patt_Matrix,TXSA_Matrix,RXSA_Matrix


def comp_array_pattern_with_mutual_coupling(Ldirvec,Lrefdir,Lant,beta,s21,winf):    

    s11= 1
    
    N= Lant.shape[0]
    d= s11*np.ones(N)
    u= s21*np.ones(N-1)
    l= s21*np.ones(N-1)
        
    M= st.create_tridiag(d,u,l)
    
    w= np.dot(M,np.random.random(N)*0.3+0.7)*0+1
    
    dpat= np.dot(Ldirvec,Lant.T)
    dref= np.dot(Lrefdir,Lant.T)

    cpat= np.exp(-1j*beta*dpat)
    cref= np.exp(+1j*beta*dref)
    wlpa= (w*cref)*winf

    patx= np.sum(wlpa[None,:]*cpat,axis=1)

    return patx


def comp_array_pattern(Ldirvec,Lrefdir,Lant,beta):

    dpat= np.dot(Ldirvec,Lant.T)
    dref= np.dot(Lrefdir,Lant.T)

    cpat= np.exp(-1j*beta*dpat)
    cref= np.exp(+1j*beta*dref)
    
    cs= cpat.shape

    patx= np.sum(cref[None,:]*cpat,axis=1)

    return patx#,cs

def comp_array_pattern_weights(Ldirvec,Lrefdir,Lant,beta,w):

    dpat= np.dot(Ldirvec,Lant.T)
    dref= np.dot(Lrefdir,Lant.T)

    cpat= np.exp(-1j*beta*dpat)
    cref= np.exp(+1j*beta*dref)
    
    cs= cpat.shape

    patx= np.sum(w[None,:]*cref[None,:]*cpat,axis=1)

    return patx,cs


def pattern_normalize(P_tot,angt,Nthe,Nphi):

    bpat_dB = 20*np.log10(np.abs(P_tot)); bpat_dBn= bpat_dB-np.max(bpat_dB)*0    
    bpat_dBn_rs= np.reshape(bpat_dBn,(Nthe,Nphi),order='F')    
    Pat_Matrix= np.hstack((np.reshape(angt,(angt.size,1)),bpat_dBn_rs))
    
    return Pat_Matrix
    

def comp_mspatch_EP(Lsc,un,PS,beta,h):
    """ Create Microstrip Patch Antena element pattern
        Simpler model which does not implement the closed form expression from Balanis
        Refer: 3rd Edition, 14.2.1
        Uses cos(theta) from antenna normal vector
    """

    Patch_Gain= 1.77 # 4.95 dBi is patch gain  
   
    EP= np.dot(un,Lsc.T)*Patch_Gain
    
    return np.abs(EP)


def comp_mspatch_EP_simple(Lsc,un):
    """ Create Microstrip Patch Antena element pattern
        Simpler model which does not implement the closed form expression from Balanis
        Refer: 3rd Edition, 14.2.1
        Uses cos(theta) from antenna normal vector
    """

    Patch_Gain= 1.77 # 4.95 dBi is patch gain  
   
    EP= np.dot(un,Lsc.T)*Patch_Gain
    
    return np.abs(EP)


def prepare_EP_interp_gen_table():
    
#    Antenna_Azimuth_Gain_HFSS= '\\\\192.168.1.116\\share\\system\\antenna\\pattern\\'
#    Antenna_Azimuth_Gain_HFSS= 'C:\\Users\\Apu\\Documents\\Steradian\\system\\Radar_Data\\'
    Antenna_Azimuth_Gain_HFSS= '.\\'
    
    GdBref= -9
    angref= 75
    angx= np.linspace(-90,90,101)
    GdBc= angx**2/(angref*angref)*GdBref
    Ant_Az_G= np.vstack((angx,GdBc)).T    

    np.savetxt(Antenna_Azimuth_Gain_HFSS+'rx_antenna_gain_ref_model.csv',Ant_Az_G,delimiter=',')

    return    


def prepare_EP_interp():
    from scipy import interpolate

#    Antenna_Azimuth_Gain_HFSS= '\\\\192.168.1.116\\share\\system\\antenna\\pattern\\'
    Antenna_Azimuth_Gain_HFSS= '.\\'
    
    Ant_Az_G= np.loadtxt(Antenna_Azimuth_Gain_HFSS+'rx_antenna_gain_ref_model.csv',delimiter=',') #Calibrated to prepare_EP_interp_gen_table above
#    Ant_Az_G= np.loadtxt(Antenna_Azimuth_Gain_HFSS+'rx_antenna_gain_ref.csv',delimiter=',') #HFSS sims pattern

    thetax= np.deg2rad(Ant_Az_G[:,0])
    gainx= Ant_Az_G[:,1]
    Ant_Az_Gn= 10**((gainx-np.amax(gainx))/20)*1.77
    
    f = interpolate.interp1d(thetax,Ant_Az_Gn,bounds_error=False,fill_value=(Ant_Az_Gn[0]/2,Ant_Az_Gn[-1]/2))
    
    return f


def comp_mspatch_EP_emprical(f,Lsc,un):
    """ Create Microstrip Patch Antena element pattern
        Simpler model which does not implement the closed form expression from Balanis
        Refer: 3rd Edition, 14.2.1
        Uses cos(theta) from antenna normal vector
    """

    angx= np.arccos(np.dot(Lsc,un))
    EP= f(angx)
    
    return np.abs(EP)

    
def comp_mspatch_EP_retired(Lsc,PS,beta,h):
    """ Create Microstrip Patch Antena element pattern    
    """
    
    eps=1e-6
    
    sinT= np.linalg.norm(Lsc[:,1:3],axis=1)
    cosT= Lsc[:,0]
    sinP= Lsc[:,1]
    cosP= Lsc[:,2]
    
    X= (beta*h/2)*sinT*cosP
    Z= beta*PS[0]/2*cosT
    G= (beta*PS[1]/2)*sinT*sinP
    
    EP= sinT*(np.sin(X+eps)/(X+eps))*(np.sin(Z+eps)/(Z+eps))*np.cos(G)
    
    return np.abs(EP)


def comp_array_pattern_sa_dbf(Ldirvec,Lrefdir,Lant,w,beta):

    dpat= np.dot(Ldirvec,Lant.T)
    dref= np.dot(Lrefdir,Lant.T)

    cpat= np.exp(-1j*beta*dpat)
    cref= np.exp(+1j*beta*dref)
    
    patx= np.sum(cref[None,:]*cpat*w[None,:],axis=1)/np.sqrt(Lant.shape[0])

    return np.abs(patx)


def comp_array_pattern_sa_abf(Ldirvec,Lrefdir,Lant,w,beta):

    dpat= np.dot(Ldirvec,Lant.T)
    dref= np.dot(Lrefdir,Lant.T)

    cpat= np.exp(-1j*beta*dpat)
    cref= np.exp(+1j*beta*dref)
    
    patx= np.sum(cref[None,:]*cpat*w[None,:],axis=1)

    return np.abs(patx)

def comp_array_pattern_sa_abf_exp(Ldirvec,Lrefdir,Lant,w,beta):

    dpat= np.dot(Ldirvec,Lant.T)
    dref= np.dot(Lrefdir,Lant.T)

    cpat= np.exp(-1j*beta*dpat)
    cref= np.exp(+1j*beta*dref)
    
    patx= np.sum(cref[None,:]*cpat*w[None,:],axis=1)

    return patx


def comp_array_pattern_sa_abf_scan(Ldirvec,Lrefdir,Lant,w,beta):
    
    dpat= np.dot(Ldirvec,Lant.T)
    dref= np.dot(Lrefdir,Lant.T)

    cpat= np.exp(-1j*beta*dpat)
    cref= np.exp(+1j*beta*dref)
    
    patx= np.sum(cref[:,None,:]*cpat[None,:,:]*w[None,None,:],axis=2)

    return patx


def comp_array_pattern_scan(Ldirvec,Lrefdir,Lant,w,beta):

    Nel= np.shape(Lant)[0]
    
    dpat= np.dot(Ldirvec,Lant.T)
    dref= np.dot(Lrefdir,Lant.T)

    cpat= np.exp(-1j*beta*dpat)
    cref= np.exp(+1j*beta*dref)
    
    patx= np.sum(cref*cpat*w[None,:],axis=1)/np.sqrt(Nel)

    return patx

def comp_array_pattern_scan_general(Ldirvec,Lrefdir,Lant,w,beta):

    Nel= np.shape(Lant)[0]
    
    dpat= np.dot(Ldirvec,Lant.T)
    dref= np.dot(Lrefdir,Lant.T)

    cpat= np.exp(-1j*beta*dpat)
    cref= np.exp(+1j*beta*dref)
    
    patx= np.sum(cref[:,None,:]*cpat[None,:,:]*w[None,None,:],axis=2)/np.sqrt(Nel)

    return patx


def comp_mspatch_SA(Luv,CSA,beta):
    """ Create Antenna sub-array pattern using Far field assumption
        No amplitude scaling
        No sqrt calculations - just inner product
    """
    
    deltaD= np.dot(CSA,Luv.T)
    TF= np.exp(1j*deltaD*beta)
    TFall=np.sum(TF,axis=0)/np.sqrt(TF.shape[0])
    
    return np.abs(TFall)

def comp_mspatch_SA_weights(Luv,w,CSA,beta):
    """ Create Antenna sub-array pattern using Far field assumption
        No amplitude scaling
        No sqrt calculations - just inner product
    """
    
    deltaD= np.dot(CSA,Luv.T)
    TF= np.exp(1j*deltaD*beta)
    TFall=np.sum(TF*w[:,None],axis=0)
    
    return np.abs(TFall)
    

def comp_mspatch_SA_retired(Lsc,CSA,beta):
    """ Create Antenna sub-array pattern    
    """    

    R12, Me= st.comp_distance_matrix_full(Lsc,CSA,beta)
    EP= np.sum(Me,axis=1)
       
    return np.abs(EP)

def comp_cheby(N,SLL):
    import scipy.signal
    Nc=N-1
    R= 10**(SLL/20)
    jc= complex(0,1)
    xo= np.cosh(1/Nc*np.arccosh(R))
    k=np.linspace(1,Nc,Nc);
    z1= [+np.cos((2*k-1)*np.pi/(2*Nc))];
    z2=np.exp(jc*2*np.arccos(z1/xo));
    z3= np.reshape(z2,Nc)
    [b,a]=scipy.signal.zpk2tf([], z3, 1)
    return a.real


def comp_antenna_pattern(Nic,ic_xpitch,Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA,lamo,En_Plots):
    
    Nphi=3    
    Ant_TX_Shapes,Ant_RX_Shapes= create_antenna_shapes(NRXSA,NTXSA,LRXMA,LTXMA,DRXSA,DTXSA,PaTX,PaRX,lamo)        
    Patt_Matrix,TXSA_Matrix,RXSA_Matrix= compute_antenna_pattern(Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,lamo)
    
    sant= {}
    sant['Ant_RX_Shapes']= Ant_RX_Shapes
    sant['Ant_TX_Shapes']= Ant_TX_Shapes
    sant['Ant_RX_Center']= LRXMA[:,0:2]*lamo
    sant['Ant_TX_Center']= LTXMA[:,0:2]*lamo
    all_pat= np.hstack((TXSA_Matrix[:,0:3],RXSA_Matrix[:,1:3],Patt_Matrix[:,1:3]))
    sant['TXSA_RXSA_Allpat']= all_pat

    if (En_Plots=='Y'):        
        sts_matplotlib.plot_antenna_direct(sant,Nic,ic_xpitch,1712)
        sts_matplotlib.plot_pattern_rect(Nphi,sant,1713)
        sts_matplotlib.plot_pattern_polar(sant,1714)
    return sant            


def cost_msarray_model(Npatch,Wpatch,Lpatch,Wlinec,Dlinec,hsub,tmetal,epsr,freqo,BW,Nfreq):
    
    #########################################
    # Frequency sweep
    #########################################
    
    freq= np.linspace(freqo-BW/2,freqo+BW/2,Nfreq)
    No= np.argmin(np.abs((freq/freqo)-1))
    
    lamo= 3e8/freq
    alpha= 0
    lamref= 3e8/freqo 
    
    #########################################
    # Build the patch & line models
    #########################################
    
    Ts_list=[]
    Tp_list=[]
    
    for i in range(Npatch):    
        Yp= sts_passive.comp_ms_patch_gjb(Wpatch[i],Lpatch[i],hsub,freq,lamo)
        Ts= sts_passive.create_shunt_comp(Yp)
        Ts_list.append(Ts)
    
    Yp= 1e-10*np.ones(Nfreq)
    Tsopen= sts_passive.create_shunt_comp(Yp)
    Ts_list.append(Tsopen)
    
    for i in range(Npatch):        
        effP,Zop= sts_passive.Z0_microstrip(Wpatch[i], tmetal, hsub, epsr)
        betag= sts_passive.beta_microstrip(freq,effP)
        GammaP= alpha+1j*betag
        Tp= sts_passive.create_tline_comp(GammaP,Lpatch[i],Zop)
        Tp_list.append(Tp)
    
    
    Tl_list= []
    for i in range(Npatch):        
        effL,Zol= sts_passive.Z0_microstrip(Wlinec[i], tmetal, hsub, epsr)
        betag= sts_passive.beta_microstrip(freq,effL)
        GammaL= alpha+1j*betag
        Tx= sts_passive.create_tline_comp(GammaL,Dlinec[i],Zol)
        Tl_list.append(Tx)
    
    # Cascade all
    
    Tstart= Ts_list[0]
    Vexc=[]
    Vexc.append(1+0*freq)
    
    for i in range(Npatch):
        Tx= sts_passive.cascade_abcd(Tp_list[i],Tstart)
        Ty= sts_passive.cascade_abcd(Ts_list[i],Tx)
        Vexc.append(Ty[0,0,:])
        
        Tx= sts_passive.cascade_abcd(Tl_list[i],Ty)
        Ty= sts_passive.cascade_abcd(Ts_list[i+1],Tx)
    
        Vexc.append(Ty[0,0,:])
    
        Tstart= np.copy(Ty)
    
    # Post processing - s parameters
    
    Zin= Tx[0,0,:]/Tx[1,0,:]
    S11= (Zin-Zol)/(Zin+Zol)
    S11_dB= 20*np.log10(np.abs(S11))
        
    sumx= np.cumsum(np.append(0,np.vstack((Lpatch,Dlinec)).flatten(order='F')))
    LTXMA= sumx[0:2*Npatch]
    
    Nthe=51
    Nphi=3
    
    Rfar= 1
    Lsc,angt= st.gen_points_pattern_cut(Rfar,Nthe,Nphi)
    
    un= np.array([0,0,1])
    beta= 2*np.pi/lamref
    CTXSA= np.zeros((2*Npatch,3))
    CTXSA[:,1]= LTXMA
    
    wfinal=(np.array(Vexc)[0:2*Npatch,No]*1+0)/1
    
    Lrefdir= np.array([0,0,1])
    
    P_eTX= comp_array_pattern_sa_dbf(Lsc,Lrefdir,CTXSA,wfinal,beta)
    
    un= np.array([0,0,1])
    
    f= prepare_EP_interp()
        
    EP_any= comp_mspatch_EP_emprical(f,Lsc,un)
    
    Pat_data_TX= pattern_normalize(P_eTX*EP_any,angt,Nthe,Nphi)

    pat= Pat_data_TX[:,2]

    inx= sts_spectral_estimation.extract_first_n_local_peaks(pat,3)
    patf= pat[inx]
    
    sll1= patf[1]-patf[0]
    sll2= patf[2]-patf[0]
    sll= max(sll1,sll2)
    s11= np.amax(S11_dB)
    objfun= sll+0.5*s11
    
    return Pat_data_TX,S11_dB,freq,objfun


def objcost_msarray_model(x,*args):

    # x= np.hstack((Wpatch,Lpatch,Dlinec))

    Wlinex,Npatch,hsub,tmetal,epsr,freqo,BW,Nfreq= args
    
    Wpatch= x[0:Npatch]*1e-6
    Lpatch= x[Npatch:2*Npatch]*1e-6
    Dlinec= x[2*Npatch:3*Npatch]*1e-6
    Wlinec= Wlinex*1e-6
    
    #print(Wlinex,Npatch,hsub,tmetal,epsr,freqo,BW,Nfreq)
    
    #########################################
    # Frequency sweep
    #########################################
    
    freq= np.linspace(freqo-BW/2,freqo+BW/2,Nfreq)
    No= np.argmin(np.abs((freq/freqo)-1))
    
    lamo= 3e8/freq
    alpha= 0
    lamref= 3e8/freqo 
    
    #########################################
    # Build the patch & line models
    #########################################
    
    Ts_list=[]
    Tp_list=[]
    
    for i in range(Npatch):    
        Yp= sts_passive.comp_ms_patch_gjb(Wpatch[i],Lpatch[i],hsub,freq,lamo)
        Ts= sts_passive.create_shunt_comp(Yp)
        Ts_list.append(Ts)
    
    Yp= 1e-10*np.ones(Nfreq)
    Tsopen= sts_passive.create_shunt_comp(Yp)
    Ts_list.append(Tsopen)
    
    for i in range(Npatch):        
        effP,Zop= sts_passive.Z0_microstrip(Wpatch[i], tmetal, hsub, epsr)
        betag= sts_passive.beta_microstrip(freq,effP)
        GammaP= alpha+1j*betag
        Tp= sts_passive.create_tline_comp(GammaP,Lpatch[i],Zop)
        Tp_list.append(Tp)
    
    
    Tl_list= []
    for i in range(Npatch):        
        effL,Zol= sts_passive.Z0_microstrip(Wlinec[i], tmetal, hsub, epsr)
        betag= sts_passive.beta_microstrip(freq,effL)
        GammaL= alpha+1j*betag
        Tx= sts_passive.create_tline_comp(GammaL,Dlinec[i],Zol)
        Tl_list.append(Tx)
    
    # Cascade all
    
    Tstart= Ts_list[0]
    Vexc=[]
    Vexc.append(1+0*freq)
    
    for i in range(Npatch):
        Tx= sts_passive.cascade_abcd(Tp_list[i],Tstart)
        Ty= sts_passive.cascade_abcd(Ts_list[i],Tx)
        Vexc.append(Ty[0,0,:])
        
        Tx= sts_passive.cascade_abcd(Tl_list[i],Ty)
        Ty= sts_passive.cascade_abcd(Ts_list[i+1],Tx)
    
        Vexc.append(Ty[0,0,:])
    
        Tstart= np.copy(Ty)
    
    # Post processing - s parameters
    
    Zin= Tx[0,0,:]/Tx[1,0,:]
    S11= (Zin-Zol)/(Zin+Zol)
    S11_dB= 20*np.log10(np.abs(S11))
        
    sumx= np.cumsum(np.append(0,np.vstack((Lpatch,Dlinec)).flatten(order='F')))
    LTXMA= sumx[0:2*Npatch]
    
    Nthe=51
    Nphi=3
    
    Rfar= 1
    Lsc,angt= st.gen_points_pattern_cut(Rfar,Nthe,Nphi)
    
    un= np.array([0,0,1])
    beta= 2*np.pi/lamref
    CTXSA= np.zeros((2*Npatch,3))
    CTXSA[:,1]= LTXMA
    
    wfinal=(np.array(Vexc)[0:2*Npatch,No]*1+0)/1
    
    Lrefdir= np.array([0,0,1])
    
    P_eTX= comp_array_pattern_sa_dbf(Lsc,Lrefdir,CTXSA,wfinal,beta)
    
    un= np.array([0,0,1])
    
    f= prepare_EP_interp()
        
    EP_any= comp_mspatch_EP_emprical(f,Lsc,un)
    
    Pat_data_TX= pattern_normalize(P_eTX*EP_any,angt,Nthe,Nphi)

    pat= Pat_data_TX[:,2]

    inx= sts_spectral_estimation.extract_first_n_local_peaks(pat,4)
    
    #np.save('pat.npy',pat)
    
    patf= pat[inx]
    
    if (inx.size>2):
        sll1= patf[1]-patf[0]
        sll2= patf[2]-patf[0]
        #print(inx)
        sll= max(sll1,sll2)
    else:
        sll= 10
        
    s11= np.amax(S11_dB)
    objfun= sll+0.5*s11

    print(objfun,x)
    
#    return objfun
    return Pat_data_TX,S11_dB,freq,objfun,wfinal
