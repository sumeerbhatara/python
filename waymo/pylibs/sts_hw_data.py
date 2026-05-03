# -*- coding: utf-8 -*-
"""
Created on Sun Nov 12 18:29:34 2017

@author: Apu
"""

# This module contains all HW specific parameters:
# Antenna switching, scanning
# Parameters for modulation
# Thresholding

import numpy as np
from scipy import signal
from scipy import interpolate

def set_switching_sequence(ant_type,keyx):
    
    if (keyx=='switched'):
        if (ant_type=='module2'):
            inx1= np.arange(0,16,2)
            inx2= np.vstack((inx1,inx1+1))
            inx3= np.vstack((inx2,inx2+16))
            inx5= np.tile(inx3,(8,1))
            RXseq= inx5
            TXseq= np.repeat(np.arange(8),4)
        elif (ant_type=='system'):
            inx1= np.arange(0,16,1)
            RXseq= np.tile(inx1,(16,1))
            TXseq= np.arange(16)
        elif (ant_type=='system_half'):
            inx1= np.arange(0,16,1)
            RXseq= np.tile(inx1,(16,1))
            TXseq= np.array([0,1,2,3,0,1,2,3,8,9,10,11,8,9,10,11])
        elif (ant_type=='system_quarter'):
            inx1= np.arange(0,16,1)
            RXseq= np.tile(inx1,(16,1))
            TXseq= np.array([0,1,2,3,0,1,2,3,0,1,2,3,0,1,2,3])            
        elif (ant_type=='system_sameTX'):
            inx1= np.arange(0,16,1)
            RXseq= np.tile(inx1,(16,1))
            TXseq= np.arange(16)*0+0
        elif (ant_type=='system_high_fov'):
            inx1= np.arange(0,16,1)
            RXseq= np.tile(inx1,(16,1))
            TXseq= np.arange(16)
        elif (ant_type=='system_TXasRX_1p3b'):
            inx1= np.arange(0,16,1)
            RXseq= np.tile(inx1,(16,1))
            TXseq= np.arange(16)
        elif (ant_type=='system_TX0climbTX'):
            inx1= np.arange(0,16,1)
            RXseq= np.tile(inx1,(16,1))
            TXseq= np.append(np.zeros(8),np.zeros(8)).astype('int')            
        elif (ant_type=='Clarion'):
            inx1= np.arange(0,16,1)
            RXseq= np.tile(inx1,(16,1))
            TXseq= np.append(np.zeros(8),np.zeros(8)+15).astype('int')            
        elif (ant_type=='rfchar'):
            inx1= np.arange(0,4,1)
            RXseq= np.tile(inx1,(4,1))
            TXseq= np.array([0,1,2,3])
        elif (ant_type=='rfchar_tf'):
            inx1= np.arange(0,4,1)
            RXseq= np.tile(inx1,(16,1))
            TXseq= np.array([0,1,0,1,0,1,0,1,2,3,2,3,2,3,2,3])
        elif (ant_type=='ststest1p4'):
            inx1= np.arange(0,4,1)[::-1]
            RXseq= np.tile(inx1,(18,1))
#            RXseq= np.tile(inx1,(32,1))            
            TXseq= np.hstack((np.zeros(8,dtype='int')+3,np.zeros(8,dtype='int'),np.zeros(1,dtype='int')+1,np.zeros(1,dtype='int')+2))
#            TXseq= np.hstack((np.tile(np.array([3,0]),8),np.zeros(1,dtype='int')+1,np.zeros(1,dtype='int')+2))            
#            TXseq= np.tile(np.array([3,0]),16)            
        elif (ant_type=='ststest1p0_rev2'):
            inx1= np.arange(0,4,1)[::-1]
            RXseq= np.tile(inx1,(32,1))
            TXseq= np.hstack((np.zeros(8,dtype='int')+3,np.zeros(8,dtype='int'),np.zeros(8,dtype='int')+1,np.zeros(8,dtype='int')+2))
        elif (ant_type=='ststest1p0_rev4'):
            inx1= np.arange(0,4,1)[::-1]
            RXseq= np.tile(inx1,(18,1))
            TXseq= np.hstack((np.zeros(8,dtype='int')+3,np.zeros(8,dtype='int'),np.zeros(1,dtype='int')+1,np.zeros(1,dtype='int')+2))
        elif ((ant_type=='Zoox_Az')|(ant_type=='Zoox_El')):
            inx1= np.arange(0,4,1)[::-1]
            RXseq= np.tile(inx1,(18,1))
            TXseq= np.hstack((np.zeros(8,dtype='int')+3,np.zeros(8,dtype='int'),np.zeros(1,dtype='int')+1,np.zeros(1,dtype='int')+2))            
        elif (ant_type=='system_re'):
            inx1= np.arange(0,16,1)
            RXseq= np.tile(inx1,(41,1))
            TXseq= np.append(np.zeros(16,dtype='int')+12,np.zeros(16,dtype='int'))
            TXseq= np.append(TXseq,np.arange(3,12,1))            
        elif (ant_type=='system_fpga'):
            inx1= np.arange(0,16,1)
            RXseq= np.tile(inx1,(16,1))
            TXseq= np.append(np.zeros(8,dtype='int')+12,np.zeros(8,dtype='int'))
            #TXseq= np.append(TXseq,np.arange(3,12,1))            
        elif (ant_type=='ststest1p4'):
            inx1= np.arange(0,16,1)[::-1]
            RXseq= np.tile(inx1,(16,1))            
            TXseq= np.hstack((np.zeros(8,dtype='int')+12,np.zeros(8,dtype='int')))
    elif (keyx=='notswitched'):
        inx1= np.arange(0,16,2)
        RXseq= np.tile(inx1,(32,1))
        TXseq= np.zeros(32,dtype='int')    
        
    return  RXseq,TXseq  


def set_switching_sequence_beta(platform_key):

    if (platform_key=='ststest1p4'):

        inxrx= np.arange(0,4,1)[::-1]

        TXseq= []
        TXabf= []

        for i in range(8): #fs1            
            TXseq.append(np.array([3]))
            TXabf.append(0)                                
        for i in range(8): #fs2            
            TXseq.append(np.array([0]))
            TXabf.append(0)

        TXseq.append(np.array([1])) # elevation
        TXabf.append(0)

        TXseq.append(np.array([2])) # elevation
        TXabf.append(0)
            
        RXseq= np.tile(inxrx,(len(TXseq),1))

    elif (platform_key=='ststest1p0_rev2'):

        inxrx= np.arange(0,4,1)[::-1]

        TXseq= []
        TXabf= []

        for i in range(8): #fs1            
            TXseq.append(np.array([3]))
            TXabf.append(0)                                
        for i in range(8): #fs2            
            TXseq.append(np.array([0]))
            TXabf.append(0)

        TXseq.append(np.array([1])) # elevation
        TXabf.append(0)

        TXseq.append(np.array([2])) # elevation
        TXabf.append(0)
            
        RXseq= np.tile(inxrx,(len(TXseq),1))
        
    elif (platform_key=='LRR_F_SC_C_18_319'):

        inxrx= np.arange(0,24,1)[::-1]

        TXseq= []
        TXabf= []

        for i in range(16): #txabf fs1            
            TXseq.append(np.array([21,22,23]))
            TXabf.append(0)
        for i in range(16): #txabf fs2           
            TXseq.append(np.array([0,1,2]))
            TXabf.append(0)
        for i in range(18): #txabf elevation           
            TXseq.append(np.array([3+i]))
            TXabf.append(0)
        for i in range(16): # high FOV            
            TXseq.append(np.array([22]))
            TXabf.append(0)
        for i in range(16): # high FOV           
            TXseq.append(np.array([1]))
            TXabf.append(0)

        RXseq= np.tile(inxrx,(len(TXseq),1))

    elif (platform_key=='SRR_F_MA_C_18_1020'):

        inxrx= np.arange(0,16,1)[::-1]

        TXseq= []
        TXabf= []
        RAfsv= []

        for i in range(16): #scan  +/-90, txabf fs1            
            TXseq.append(np.array([16,17,18,19,20,21,22,23]))
            TXabf.append(90)
            RAfsv.append(0)
        for i in range(16): #scan  +/-90, txabf fs2           
            TXseq.append(np.array([0,1,2,3,4,5,6,7]))
            TXabf.append(90)
            RAfsv.append(1)
        for i in range(8): #elevation           
            TXseq.append(np.array([8+i]))
            TXabf.append(0)
            RAfsv.append(1)
        for i in range(16): #scan  +/-90, txabf fs1            
            TXseq.append(np.array([16,17,18,19]))
            TXabf.append(50)
            RAfsv.append(1)
        for i in range(16): #scan  +/-90, txabf fs2           
            TXseq.append(np.array([0,1,2,3]))
            TXabf.append(50)
        for i in range(16): #scan  +/-90, txabf fs1            
            TXseq.append(np.array([16,17,18,19]))
            TXabf.append(-50)
        for i in range(16): #scan  +/-90, txabf fs2           
            TXseq.append(np.array([0,1,2,3]))
            TXabf.append(-50)                
        for i in range(16): #scan  +/-90, txabf fs1            
            TXseq.append(np.array([16,17]))
            TXabf.append(0)
        for i in range(16): #scan  +/-90, txabf fs2           
            TXseq.append(np.array([0,1]))
            TXabf.append(0)

        RXseq= np.tile(inxrx,(len(TXseq),1))
        
    else:

        print('Undefined/wrong platform key: ', platform_key)
            
    return  RXseq,TXseq,TXabf  


def set_initial_thresholding_curve(thresh_params,Rinx):

#	thresh_params=np.array([53,60,25.0]) # Range Index beyond which flat thresold, flat threshold value, delta increase from 0 to Rflat
    
    R= np.copy(Rinx)
    
    R[Rinx>thresh_params[0]]= thresh_params[0]
    fth= thresh_params[2]*(1-np.sin(0.5*np.pi*R/thresh_params[0]))+thresh_params[1]    
    fthno= 10**(fth/10)
    
    return fthno


def set_algo_params(platform_key):

    if (platform_key== 'ststest1p4'):    

        fc= 76.2e9 # carrier frequency
        
        Nsamp= 2042 # number of raw time samples
        Nfft= 2048 # number of points for range FFT
        Nrej1= 140 # number of samples to reject in the beginning
        Nrej2= 10 # number of samples to reject in the end
        Nchan= 4 # number of simulatnous receivers
        Np_valid= 1024 # number of range bins processed
        Nramp= 8 # number of ramps in fs1 or fs2
        fsadc= 12.5e6 # adc (fast) sampling rate
        
        c= 3e8 # velocity of light
        BW= 2e9 # modulation BW
        FOVx= 30 # FOV azimuth to reconstruct
        FOVy= 10 # FOV elevation to reconstruct
        Naz= 16 # Azimuth FFT target number of points
        RRes= c/(2*BW) # range resolution
        
        Ts1= 183.92e-6 # fs1 sampling interval
        Ts2= 193.20e-6 # fs2 sampling interval
        
        RX_MA_Pitch= 2200e-6 # RX main array pitch
        
        fsslow1= 1/Ts1
        fsslow2= 1/Ts2
        
        fsslow= np.array([fsslow1,fsslow2])        
        Tchirp_accum= np.cumsum(np.hstack((np.ones(Nramp)*Ts1,np.ones(Nramp)*Ts2,np.ones(2)*Ts2)))
        
        Rinx= np.arange(Np_valid)

    elif ((platform_key== 'ststest1p0_rev2')|(platform_key== 'ststest1p0_rev4')|(platform_key== 'Zoox_Az')|(platform_key== 'Zoox_El')):    

        fc= 76.2e9 # carrier frequency
        
        Nsamp= 2042 # number of raw time samples
        Nfft= 2048 # number of points for range FFT
        Nrej1= 140 # number of samples to reject in the beginning
        Nrej2= 10 # number of samples to reject in the end
        Nchan= 4 # number of simulatnous receivers
        Np_valid= 1024 # number of range bins processed
        Nramp= 8 # number of ramps in fs1 or fs2
        fsadc= 18e6 # adc (fast) sampling rate
        
        c= 3e8 # velocity of light
        BW= 2e9 # modulation BW
        FOVx= 30 # FOV azimuth to reconstruct
        FOVy= 10 # FOV elevation to reconstruct
        Naz= 16 # Azimuth FFT target number of points
        RRes= c/(2*BW) # range resolution
        
        Ts1= 183.92e-6 # fs1 sampling interval
        Ts2= 193.20e-6 # fs2 sampling interval
        
        RX_MA_Pitch= 2000e-6 # RX main array pitch
        
        fsslow1= 1/Ts1
        fsslow2= 1/Ts2
        
        fsslow= np.array([fsslow1,fsslow2])        
        Tchirp_accum= np.cumsum(np.hstack((np.ones(Nramp)*Ts1,np.ones(Nramp)*Ts2,np.ones(Nramp)*Ts2,np.ones(Nramp)*Ts2)))
        
        Rinx= np.arange(Np_valid)
        
    elif (platform_key== 'LRR_F_SC_C_18_319'):

        fc= 76.2e9 # carrier frequency
        
        Nsamp= 2048 # number of raw time samples
        Nfft= 2048 # number of points for range FFT
        Nrej1= 140 # number of samples to reject in the beginning
        Nrej2= 0 # number of samples to reject in the end
        Nchan= 24 # number of simulatnous receivers
        Np_valid= 1024 # number of range bins processed
        Nramp= 16 # number of ramps in fs1 or fs2
        fsadc= 80e6 # adc (fast) sampling rate
        
        c= 3e8 # velocity of light
        BW= 0.5e9 # modulation BW
        FOVx= 50 # FOV azimuth to reconstruct
        FOVy= 10 # FOV elevation to reconstruct
        Naz= 16 # Azimuth FFT target number of points
        RRes= c/(2*BW) # range resolution
        
        Ts1= 1/26317.0 # 26317 & 27369 are co-primes 37.99825us
        Ts2= 1/27369.0

        RX_MA_Pitch= 2000e-6 # RX main array pitch
        
        fsslow1= 1/Ts1
        fsslow2= 1/Ts2
        
        fsslow= np.array([fsslow1,fsslow2])        
        Tchirp_accum= np.cumsum(np.append(np.ones(Nramp)*Ts1,np.ones(Nramp)*Ts2))
        
        Rinx= np.arange(Np_valid)

    elif (platform_key== 'SRR_F_MA_C_18_1020'):

        fc= 76.2e9 # carrier frequency
        
        Nsamp= 2048 # number of raw time samples
        Nfft= 2048 # number of points for range FFT
        Nrej1= 140 # number of samples to reject in the beginning
        Nrej2= 0 # number of samples to reject in the end
        Nchan= 16 # number of simulatnous receivers
        Np_valid= 1024 # number of range bins processed
        Nramp= 16 # number of ramps in fs1 or fs2
        fsadc= 80e6 # adc (fast) sampling rate
        
        c= 3e8 # velocity of light
        BW= 1.5e9 # modulation BW
        FOVx= 80 # FOV azimuth to reconstruct
        FOVy= 15 # FOV elevation to reconstruct
        Naz= 16 # Azimuth FFT target number of points
        RRes= c/(2*BW) # range resolution
        
        Ts1= 1/26317.0 # 26317 & 27369 are co-primes 37.99825us
        Ts2= 1/27369.0

        RX_MA_Pitch= 1950e-6 # RX main array pitch
        
        fsslow1= 1/Ts1
        fsslow2= 1/Ts2
        
        fsslow= np.array([fsslow1,fsslow2])        
        Tchirp_accum= np.cumsum(np.append(np.ones(Nramp)*Ts1,np.ones(Nramp)*Ts2))
        
        Rinx= np.arange(Np_valid)

    elif (platform_key== 'MRR_F_SC_C_18_323'):

        fc= 76.2e9 # carrier frequency
        
        Nsamp= 2048 # number of raw time samples
        Nfft= 2048 # number of points for range FFT
        Nrej1= 140 # number of samples to reject in the beginning
        Nrej2= 0 # number of samples to reject in the end
        Nchan= 16 # number of simulatnous receivers
        Np_valid= 1024 # number of range bins processed
        Nramp= 16 # number of ramps in fs1 or fs2
        fsadc= 80e6 # adc (fast) sampling rate
        
        c= 3e8 # velocity of light
        BW= 0.75e9 # modulation BW
        FOVx= 80 # FOV azimuth to reconstruct
        FOVy= 15 # FOV elevation to reconstruct
        Naz= 16 # Azimuth FFT target number of points
        RRes= c/(2*BW) # range resolution
        
        Ts1= 1/26317.0 # 26317 & 27369 are co-primes 37.99825us
        Ts2= 1/27369.0

        RX_MA_Pitch= 1950e-6 # RX main array pitch
        
        fsslow1= 1/Ts1
        fsslow2= 1/Ts2
        
        fsslow= np.array([fsslow1,fsslow2])        
        Tchirp_accum= np.cumsum(np.append(np.ones(Nramp)*Ts1,np.ones(Nramp)*Ts2))

        Rinx= np.arange(Np_valid)

    elif (platform_key== 'System_4IC_ver1'):

        fc= 76.2e9 # carrier frequency
        
        Nsamp= 2048 # number of raw time samples
        Nfft= 2048 # number of points for range FFT
        Nrej1= 140 # number of samples to reject in the beginning
        Nrej2= 0 # number of samples to reject in the end
        Nchan= 24 # number of simulatnous receivers
        Np_valid= 1024 # number of range bins processed
        Nramp= 16 # number of ramps in fs1 or fs2
        fsadc= 50e6 # adc (fast) sampling rate
        
        c= 3e8 # velocity of light
        BW= 0.5e9 # modulation BW
        FOVx= 50 # FOV azimuth to reconstruct
        FOVy= 10 # FOV elevation to reconstruct
        Naz= 16 # Azimuth FFT target number of points
        RRes= c/(2*BW) # range resolution
        
        Ts1= 1/26317.0 # 26317 & 27369 are co-primes 37.99825us
        Ts2= 1/27369.0

        RX_MA_Pitch= 2000e-6 # RX main array pitch
        
        fsslow1= 1/Ts1
        fsslow2= 1/Ts2
        
        fsslow= np.array([fsslow1,fsslow2])        
        Tchirp_accum= np.cumsum(np.append(np.ones(Nramp)*Ts1,np.ones(Nramp)*Ts2))
        
        Rinx= np.arange(Np_valid)


#   AAF evaluation:
    
    En_Plot=0
    Su = BW/Ts1
    filt_order= 3
    passRipple= 0.5
    stopAtten= 50
#    fpole_3dB= 1.3*fsadc/3*0.86
    fpole_3dB= fsadc/4
    
    faac,temp= comp_aaf(Su,c,filt_order,passRipple,fsadc,fpole_3dB,stopAtten,En_Plot)

#   link budget & ADC:

    CNF= 10 # Chain Noise Figure (dB)
    GBB= 43 # BB Gain (dB20)
    PTX= 10 # Single TX output power (dBm)
    ADCscale= 2**11 # ADC Max scale one sided (integer)

#   Basic calculations
    
    lamo= c/fc
    beta= 2*np.pi/lamo
    Tfast= (Nsamp-1)/fsadc
    tfast= np.arange(Nsamp)/fsadc

    Su= BW/Tfast
    dist= np.arange(Nsamp)*RRes
    
    GADC= 20*np.log10(ADCscale)
    L1= -174+CNF+GBB+GADC*1+10*np.log10(fsadc)
    FEn= 10**((L1-10)/20)/np.sqrt(2)
    
    FEtdBm= PTX+10*np.log10(1/(4*np.pi))+10*np.log10((lamo**2)/(4*np.pi))+10*np.log10(1/(4*np.pi))+GBB+GADC
    
    FEt= 10**((FEtdBm-10)/20)

    return  fc,Nsamp,Nfft,Nrej1,Nrej2,Nchan,Np_valid,Nramp,fsadc,c,BW,FOVx,FOVy,Naz,RRes,Ts1,Ts2,RX_MA_Pitch,fsslow1,fsslow2,fsslow,Tchirp_accum,Rinx,faac,lamo,beta,Tfast,Su,dist,FEn,FEt,tfast


def comp_aaf(Su,c,filt_order,passRipple,fsadc,fpole_3dB,stopAtten,En_Plot):
        
    Npoints= 1000
    fmin= np.log10(1000e3)
    fmax= np.ceil(np.log10(fsadc))
        
    b, a = signal.ellip(filt_order,passRipple,stopAtten,fpole_3dB,'low',analog=True)        
    w, h = signal.freqs(b, a, worN=np.logspace(fmin,fmax,Npoints))
    
    Rangex= w*(c/(2*Su))
    
    faac = interpolate.interp1d(Rangex,np.abs(h),fill_value='extrapolate')
    
    newRangex= np.arange(1,2000,1)
    
    newf= faac(newRangex)
    
    if (En_Plot==1):
        import matplotlib.pyplot as plt
        plt.semilogx(Rangex, 20 * np.log10(abs(h)),'-b')
        plt.semilogx(newRangex, 20 * np.log10(abs(newf)),'ro',alpha=0.1)
        
        plt.title('Elliptic filter frequency response')
        plt.xlabel('Distance (m)')
        plt.ylabel('Amplitude [dB]')
        plt.margins(0, 0.1)
        plt.grid(which='both', axis='both')
        plt.grid(True)
        #plt.axvline(fpole_3dB*(c/(2*Su)), color='green') # cutoff frequency
        plt.axhline(-40, color='green') # rs
        plt.axhline(-3, color='green') # rp
        plt.show()
        
    return faac,w


def comp_rx_tx_antenna_offset(platform_key):
    
    if (platform_key== 'SRR_F_MA_C_18_1020'):
        Tx_yRef= +10-1.35 #SRR & MRR
        Rx_yRef= -10+1.35 #SRR & MRR
        angtxabf=np.array([-55,0,55])
    elif (platform_key== 'MRR_F_SC_C_18_323'):
        Tx_yRef= +10-1.35 #SRR & MRR
        Rx_yRef= -10+1.35 #SRR & MRR
        angtxabf=np.array([0,0])
    elif (platform_key== 'LRR_F_SC_C_18_319'):
        Tx_yRef= +11-1.35
        Rx_yRef= -11+1.35
        angtxabf=np.array([0,0])
    elif (platform_key== 'ststest1p0_rev2'): # do not edit
        Tx_yRef= +12.04-2.36-5.13583
#        Rx_yRef= -12.04+2.36+5.46+0.5
        Rx_yRef= -12.04+4
        angtxabf=np.array([0,0])
    elif (platform_key== 'ststest1p0_rev4'):
        Tx_yRef= +12.04+3
        Rx_yRef= -12.04+4
        angtxabf=np.array([0,0])        
    elif (platform_key== 'Zoox_Az'):
        Tx_yRef= +12.04+3
        Rx_yRef= -12.04+4
        angtxabf=np.array([0,0])
    elif (platform_key== 'Zoox_El'):
        Tx_yRef= +12.04-5
        #Rx_yRef= -12.04-1
        Rx_yRef= -12.04-7        
        angtxabf=np.array([0,0])        
    elif (platform_key== 'ststest1p4'):
        Tx_yRef= +10-18.32+11.357
        Rx_yRef= -(10-18.32+11.357)
        angtxabf=np.array([0,0])
    elif (platform_key== 'System_4IC_ver1'):
        Tx_yRef= +10-1.35 #SRR & MRR
        Rx_yRef= -10+1.35 #SRR & MRR
        angtxabf=np.array([-55,0,55])

    return Tx_yRef,Rx_yRef,angtxabf
      