# -*- coding: utf-8 -*-
"""
Created on Sun Jan 21 20:08:54 2018

@author: Apu
"""
import sys

sys.path.append("..")
import numpy as np
from scipy.linalg import toeplitz
import scipy.signal as scsig
from scipy.sparse import diags
from pylibs import sts_clustering

def gen_psuedo_spectra(Nres,delta,U):
    
    Nsamples= U.shape[0]
    
    phasex= np.linspace(-np.pi+delta,np.pi-delta,Nres)
    cphase= np.exp(-1j*phasex)
    P= np.vander(cphase,Nsamples,increasing=True)
    
    Psp= np.linalg.norm(np.dot(P,U),axis=1)
    Psp_dB= 20*np.log10(np.abs(Psp))
    
    return Psp, Psp_dB,phasex


def sts_correlate(x):
    N= x.shape[1]
    y= np.hstack((x,np.zeros_like(x)))
    xfft=np.fft.fft(y,axis=1)
    corout= np.fft.ifft(xfft*np.conj(xfft),axis=1)[:,0:N]    
    return corout


def vtoeplitz(toprow):

    Npts= toprow.shape[1]
    Nrow= toprow.shape[0]
    
    ACM= np.zeros((Nrow,Npts,Npts)).astype('complex64')
    
    for i in range(Npts):
        ACM[:,i,i:]= toprow[:,0:Npts-i].conj()
        ACM[:,i:,i]= toprow[:,0:Npts-i]
    
    return ACM


def extract_maxeigenv(ACM,Niter):
    
    counter=0
    
    x= np.random.randn(ACM.shape[0],ACM.shape[2])
    
    while (counter<Niter):
        b= np.einsum('ijk,ik->ij', ACM, x)
        en= np.linalg.norm(b,axis=1)
        x= b/en[:,None]
        
        counter +=1

    return x,en


def extract_single_dominant_frequency(xdata,fs,Niter):

    corout= sts_correlate(xdata)
    ACM= vtoeplitz(corout)
    evec,evalx= extract_maxeigenv(ACM,Niter)
    fext= extract_single_frequency_fs_check(evec,fs)
    
    return fext,evalx


def extract_single_dominant_aoa(xdata,fs,Niter):

    corout= sts_correlate(xdata)
    ACM= vtoeplitz(corout)
    evec,evalx= extract_maxeigenv(ACM,Niter)
    fext= extract_single_frequency_fs_check(evec,fs)
    faoa= np.rad2deg(np.arcsin(fext))
    
    return faoa,evalx


def sts_premusic(x,fs):
    
    N= x.shape[0]
    domev= np.empty_like(x)
    domex= np.zeros(x.shape[1])
    
    for i in range(N):      
        ACmat=toeplitz(x[i,:])
        w,v= np.linalg.eig(ACmat)
        domev[i,:]=v[:,0]
        domex[i]= np.abs(w[0])

    fmus= extract_single_frequency_fs_check(domev,fs)

    return fmus,domex

def comp_kay_weights(N):
    t= np.arange(N-1)    
    w= (3/2)*N/(N**2-1) * ( 1-((t-((N/2)-1))/(N/2))**2 )
        
    return w

def extract_single_frequency_calibration(f,fs):
    
    N= f.shape[1]   
    
    t= np.arange(N-1)    
    w= (3/2)*N/(N**2-1) * ( 1-((t-((N/2)-1))/(N/2))**2 )

    xd= np.angle(np.conj(f[:,0:-1])*f[:,1:])        
    fext= np.dot(xd,w)*(fs/(2*np.pi))
                    
    return fext


def extract_integer_parts(d_OSR,fval1,fval2,fsslow,tol):
    
    nsweep= np.arange(-d_OSR,d_OSR+1,1)
    freq1=fval1[:,None]+fsslow[0]*nsweep[None,:]
    p=(freq1-fval2[:,None])/fsslow[1]
    u=np.argmin(np.abs(p-np.round(p)),axis=1)
    freq= nsweep[u]*fsslow[0]+fval1

    return freq

def extract_integer_parts_wrong(d_OSR,fval1,fval2,fsslow,tol):
    
    nsweep= np.arange(-d_OSR,d_OSR+1,1)
    freq1=fval1[:,None]+fsslow[0]*nsweep[None,:]
    p=(freq1-fval2[:,None])/fsslow[1]
    u=np.argmin(np.abs(p-np.round(p)),axis=1)
    freq= nsweep[u]*fsslow[1]+fval2

    return freq


def extract_integer_parts_direct(d_OSR,fval1,fval2,fsslow,tol):
    
    N= -(fval1-fval2)/(fsslow[0]-fsslow[1])
    
    freq= N*fsslow[0]+fval1

    return freq


#def extract_integer_parts_twoways(d_OSR,fval1,fval2,fsslow,tol):
#    
#    nsweep= np.arange(-d_OSR,d_OSR+1,1)
#    freq1=fval1[:,None]+fsslow[0]*nsweep[None,:]
#    p2=(freq1-fval2[:,None])/fsslow[1]
#
#    freq2=fval2[:,None]+fsslow[1]*nsweep[None,:]
#    p1=(freq2-fval1[:,None])/fsslow[0]
#
#    p1err= np.abs(p1-np.round(p1))
#    p2err= np.abs(p2-np.round(p2))
#
#    p1inx=np.argmin(p1err,axis=1)
#    p2inx=np.argmin(p2err,axis=1)
#    
#    freq= nsweep[u]*fsslow[1]+fval2
#
#    return freq


def extract_single_frequency_fs_check_uweights(f,fs):
# Kay, A Fast and Accurate Single Frequency Estimator
# IEEE Transactions on Acoustics, Speech, and Signal Processing ( Volume: 37, Issue: 12, Dec 1989 )
# Vectorized to extract many rows
# Added fs/2 detection and fix
    
    angth= (2.0/3.0)*np.pi # if the angle change exceeds this, fs/2 is added to process this frequency around DC   
    
    N= f.shape[1]   
    
    t= np.arange(N-1)    
    w= (3/2)*N/(N**2-1) * ( 1-((t-((N/2)-1))/(N/2))**2 )
    w= np.ones(N-1)/(N-1)

#   detection for fs/2 occurance:
    
    xd= np.angle(np.conj(f[:,0:-1])*f[:,1:])    
    phavg= np.mean(np.abs(xd),axis=1)

    phrot=np.ones(f.shape).astype('complex64')
    
    inx=np.where(phavg>angth)[0]

#   reduce the phase
    
    phrot[inx,:]= np.exp(1j*np.pi*np.arange(N))

#   extract frequency (Kay)
    
    frot= phrot*f
    xd= np.angle(np.conj(frot[:,0:-1])*frot[:,1:])        
    fo= np.dot(xd,w)*(fs/(2*np.pi))

#   detect sign of the extracted frequency in the exception group
    
    inx_neg= np.where(fo[inx]<0)[0]
    inx_pos= np.where(fo[inx]>0)[0]

    fext= np.copy(fo)
    
    fext[inx[inx_neg]]= fo[inx][inx_neg]+fs/2
    fext[inx[inx_pos]]= fo[inx][inx_pos]-fs/2
                    
    return fext


def extract_single_frequency_fs_check(f,fs):
# Kay, A Fast and Accurate Single Frequency Estimator
# IEEE Transactions on Acoustics, Speech, and Signal Processing ( Volume: 37, Issue: 12, Dec 1989 )
# Vectorized to extract many rows
# Added fs/2 detection and fix
    
    angth= (2.0/3.0)*np.pi # if the angle change exceeds this, fs/2 is added to process this frequency around DC   
    
    N= f.shape[1]   
    
    t= np.arange(N-1)    
    w= (3/2)*N/(N**2-1) * ( 1-((t-((N/2)-1))/(N/2))**2 )

#   detection for fs/2 occurance:
    
    xd= np.angle(np.conj(f[:,0:-1])*f[:,1:])    
    phavg= np.mean(np.abs(xd),axis=1)

    phrot=np.ones(f.shape).astype('complex64')
    
    inx=np.where(phavg>angth)[0]

#   reduce the phase
    
    phrot[inx,:]= np.exp(1j*np.pi*np.arange(N))

#   extract frequency (Kay)
    
    frot= phrot*f
    xd= np.angle(np.conj(frot[:,0:-1])*frot[:,1:])        
    fo= np.dot(xd,w)*(fs/(2*np.pi))

#   detect sign of the extracted frequency in the exception group
    
    inx_neg= np.where(fo[inx]<0)[0]
    inx_pos= np.where(fo[inx]>0)[0]

    fext= np.copy(fo)
    
    fext[inx[inx_neg]]= fo[inx][inx_neg]+fs/2
    fext[inx[inx_pos]]= fo[inx][inx_pos]-fs/2
                    
    return fext


def extract_single_frequency_fft(f,fs):
    
    Nfft=256
    Next= Nfft-f.shape[1]
    
    fzpad= np.pad(f,((0,0),(0,Next)),'constant')

    fzfft= np.fft.fftshift(np.fft.fft(fzpad,axis=1),axes=1)
    
    fzfabs= np.abs(fzfft)
    
    inx= np.argmax(fzfabs,axis=1)
    
    flookup= np.linspace(-fs/2,fs/2,Nfft)
    
    fext= flookup[inx]
                    
    return fext


def extract_single_frequency_fs_check_RTL(f,fs):
# Kay, A Fast and Accurate Single Frequency Estimator
# IEEE Transactions on Acoustics, Speech, and Signal Processing ( Volume: 37, Issue: 12, Dec 1989 )
# Vectorized to extract many rows
# Added fs/2 detection and fix
    
    angth= (2.0/3.0)*np.pi # if the angle change exceeds this, fs/2 is added to process this frequency around DC   
    
    N= f.shape[1]   
    
    t= np.arange(N-1)    
    w= (3/2)*N/(N**2-1) * ( 1-((t-((N/2)-1))/(N/2))**2 )

#   detection for fs/2 occurance:
    
    xd= np.angle(np.conj(f[:,0:-1])*f[:,1:])    
    phavg= np.mean(np.abs(xd),axis=1)

    phrot=np.ones(f.shape).astype('complex64')
    
    inx=np.where(phavg>angth)[0]

#   reduce the phase
    
    phrot[inx,:]= np.exp(1j*np.pi*np.arange(N))

#   extract frequency (Kay)
    
    frot= phrot*f
    xd= np.angle(np.conj(frot[:,0:-1])*frot[:,1:])        
    fo= np.dot(xd,w)

#   detect sign of the extracted frequency in the exception group
    
    inx_neg= np.where(fo[inx]<0)[0]
    inx_pos= np.where(fo[inx]>0)[0]

    fext= np.copy(fo)
    
    fext[inx[inx_neg]]= fo[inx][inx_neg]+np.pi
    fext[inx[inx_pos]]= fo[inx][inx_pos]-np.pi
                    
    return fext


def extract_single_frequency_tf_version(f,fs):
# Kay, A Fast and Accurate Single Frequency Estimator
# IEEE Transactions on Acoustics, Speech, and Signal Processing ( Volume: 37, Issue: 12, Dec 1989 )
# Vectorized to extract many rows
# Added fs/2 detection and fix
    
    angth= (2.0/3.0)*np.pi # if the angle change exceeds this, fs/2 is added to process this frequency around DC   
    
    N= f.shape[1]   
    
    t= np.arange(N-1)    
    w= (3/2)*N/(N**2-1) * ( 1-((t-((N/2)-1))/(N/2))**2 )

#   detection for fs/2 occurance:
    
    xd= np.angle(np.conj(f[:,0:-1])*f[:,1:])    
#    phavg= np.mean(np.abs(xd),axis=1)
    phavg= np.sum(np.abs(xd*w[None,:]),axis=1)
    

    phrot= np.ones(f.shape[0])
    
    inx=np.where(phavg>angth)[0]

#   reduce the phase
    
    phrot[inx]= -1

#   extract frequency (Kay)
        
    fco=np.conj(f[:,0:-1])*f[:,1:]*phrot[:,None]
    
    xd= np.arctan2(fco.imag,fco.real)        
    fo= np.dot(xd,w)*(fs/(2*np.pi))

#   detect sign of the extracted frequency in the exception group
    
    inx_neg= np.where(fo[inx]<0)[0]
    inx_pos= np.where(fo[inx]>0)[0]

    fext= np.copy(fo)
    
    fext[inx[inx_neg]]= fo[inx][inx_neg]+fs/2
    fext[inx[inx_pos]]= fo[inx][inx_pos]-fs/2
                    
    return fext



def extract_single_frequency_fs_check_retired(f,fs):
# Kay, A Fast and Accurate Single Frequency Estimator
# IEEE Transactions on Acoustics, Speech, and Signal Processing ( Volume: 37, Issue: 12, Dec 1989 )
# Vectorized to extract many rows
    
    N= f.size   

    xd= np.angle(np.conj(f[:,0:-1])*f[:,1:])  
    
    t= np.arange(N-1)    
    w= (3/2)*N/(N**2-1) * ( 1-((t-((N/2)-1))/(N/2))**2 )

    fo= np.dot(xd,w)*(fs/(2*np.pi))
        
    return fo

    
def extract_single_frequency(f,fs):
# Kay, A Fast and Accurate Single Frequency Estimator
# IEEE Transactions on Acoustics, Speech, and Signal Processing ( Volume: 37, Issue: 12, Dec 1989 )
# Vectorized to extract many rows
    
    N= f.shape[1]   

    xd= np.angle(np.conj(f[:,0:-1])*f[:,1:])  
    
    t= np.arange(N-1)    
    w= (3/2)*N/(N**2-1) * ( 1-((t-((N/2)-1))/(N/2))**2 )

    fo= np.dot(xd,w)*(fs/(2*np.pi))
        
    return fo


def extract_single_frequency_kay(f,fs):
# Kay, A Fast and Accurate Single Frequency Estimator
# IEEE Transactions on Acoustics, Speech, and Signal Processing ( Volume: 37, Issue: 12, Dec 1989 )
    
    N= f.size    
#    xd= np.diff(x)

    xd=np.angle(np.conj(f[0:-1])*f[1:])
    
    t= np.arange(N-1)    
    w= (3/2)*N/(N**2-1) * ( 1-((t-((N/2)-1))/(N/2))**2 )

    fo_kay= np.dot(w,xd)*(fs/(2*np.pi))
        
    return fo_kay


def extract_single_frequency_sts(f,fs):
# Extract the slope of the phase by fitting a line
    
    Norder=1
    
    phasx= np.unwrap(np.angle(f))
    
    pcoef,pcor= fit_poly(phasx,Norder)
    
    fo_sts= pcoef[1]*(fs/(2*np.pi))
    
    return fo_sts
    

def fit_poly(f,Norder):

    Nsamples= f.size
    A= np.ones(Nsamples)
    inxa= np.linspace(0,Nsamples-1,Nsamples)
    inx= np.copy(inxa)
    
    for i in range(Norder):
        A= np.vstack((A,inxa))
        inxa= inxa*inx
    
    pcoef,tmp1,tmp2,tmp3=np.linalg.lstsq(A.T,f)
    pcor= f-np.dot(A.T,pcoef)
    
    return pcoef,pcor

def gen_optimal_fs(N1start,fs,fact,Ndel,fname,pno):

    import math
    import matplotlib.pyplot as plt
        
    datax=[]
    
    for i in range(N1start,N1start+Ndel,1):
        N2start= np.round(i*fact).astype('int')
        for j in range(N2start,N2start+Ndel,1):
            Ts1= i/fs
            Ts2= j/fs
            fs1= 1/Ts1*1e6
            fs2= 1/Ts2*1e6
            fs1x= np.round(fs1*100).astype('int')
            fs2x= np.round(fs2*100).astype('int')        
            gcdno= math.gcd(fs1x,fs2x)
            #print(i,j,fs1,fs2,fs1/fs2,gcdno)        
    
        
            err1= np.abs(fs1-np.round(fs1))
            err2= np.abs(fs2-np.round(fs2))
    
            if ((err1<0.01)&(err2<0.01)&(gcdno==1)):
                datax.append(np.array([Ts1,Ts2,fs1,fs2,fs1/fs2,err1,err2,gcdno,i,j]))
            
    yval=np.array(datax)
    N= yval.shape[0]
    inx= np.arange(N)
    
    plt.figure(pno)    
    plt.subplot(4,1,1)
    plt.plot(inx,yval[:,0:2],'-o')
    plt.legend(['Ts1(us)','Ts2(us)'])
    plt.grid('on')
    plt.subplot(4,1,2)
    plt.plot(inx,yval[:,4],'-o')
    plt.legend(['fs ratio'])
    plt.grid('on')
    plt.subplot(4,1,3)
    plt.plot(inx,yval[:,7],'-o')
    plt.legend(['gcd'])
    plt.grid('on')
    plt.subplot(4,1,4)
    plt.plot(inx,yval[:,5:7],'-o')
    plt.legend(['err1_frac','err2_frac'])
    plt.grid('on')
        
    np.savetxt(fname,yval,header="Ts1,Ts2,fs1,fs2,fs1/fs2,err1,err2,gcdno,i,j", delimiter=',')
    
    return yval


def extract_single_dominant_aoa_freq(xdata,fs,Niter):

    corout= sts_correlate(xdata)
    ACM= vtoeplitz(corout)
    evec,evalx= extract_maxeigenv(ACM,Niter)
    fext= extract_single_frequency_fs_check(evec,fs)
    faoa= np.rad2deg(np.arcsin(fext))
    
    return fext,faoa,evalx


def extract_first_n_local_peaks(datin,Npeaks):

    inx=scsig.argrelextrema(datin,np.greater,mode='wrap')[0]
    inxsort= np.argsort(datin[inx])[::-1]
    inxNpeaks= inx[inxsort[0:Npeaks]]
        
    return inxNpeaks


def gen_complextone_aoa(Np,key_SNR,key_MC,key_Cal,SNR,S21,pCalmax,ftone,mtone,d):

    pterm= np.deg2rad(pCalmax)*(np.random.rand(Np)-0.5)*2
    
    m21= 10**(S21/20)
    
    t= np.arange(Np)    
    fcexp= np.exp(1j*2*np.pi*d*np.outer(np.sin(np.deg2rad(ftone)),t))
    
    fsig= np.dot(mtone,fcexp)
    
    if (key_SNR=='SingleTone'):
        en= np.linalg.norm(mtone[np.array([0])])
    else:
        en= np.linalg.norm(mtone)
            
    S= 20*np.log10(en)+10    
    V= S-SNR-10*np.log10(1/Np)
    L= 10**((V-10)/20) # noise scaling factor
    
    N= L*(np.random.randn(Np)+1j*np.random.randn(Np))/np.sqrt(2)

    diagonals=[np.ones(Np),np.exp(1j*4*np.pi*(np.random.rand(Np-1)-0.5))*m21,np.exp(1j*4*np.pi*(np.random.rand(Np-1)-0.5))*m21]
    M= diags(diagonals, [0, -1, 1]).toarray()
                    
    if (key_MC==1):
        ftot= np.dot(M,fsig)
    else:
        ftot= fsig

    if (key_Cal==1):
        ftox= ftot*np.exp(1j*pterm)
    else:
        ftox= ftot
            
    fret= ftox+N        
            
    return fret


def gen_complextone_aoa_vector(Np,Ncases,key_SNR,key_MC,key_Cal,SNR,S21,pCalmax,ftone,mtone,d):

    pterm= np.deg2rad(pCalmax)*(np.random.rand(Np)-0.5)*2
    
    m21= 10**(S21/20)
    
    t= np.arange(Np)    
    fcexp= np.exp(1j*2*np.pi*d*np.outer(np.sin(np.deg2rad(ftone)),t))
    
    fsig= np.dot(mtone,fcexp)
    
    if (key_SNR=='SingleTone'):
        en= np.linalg.norm(mtone[np.array([0])])
    else:
        en= np.linalg.norm(mtone)
            
    S= 20*np.log10(en)+10    
    V= S-SNR-10*np.log10(1/Np)
    L= 10**((V-10)/20) # noise scaling factor
    
    N= L*(np.random.randn(Ncases,Np)+1j*np.random.randn(Ncases,Np))/np.sqrt(2)

    diagonals=[np.ones(Np),np.exp(1j*4*np.pi*(np.random.rand(Np-1)-0.5))*m21,np.exp(1j*4*np.pi*(np.random.rand(Np-1)-0.5))*m21]
    M= diags(diagonals, [0, -1, 1]).toarray()
                    
    if (key_MC==1):
        ftot= np.dot(M,fsig)
    else:
        ftot= fsig

    if (key_Cal==1):
        ftot= ftot*np.exp(1j*pterm)
    
    ftot= ftot[None,:]+N        
            
    return ftot


def gen_complextone(Np,SNR,ftone,mtone):
    
    t= np.arange(Np)    
    fcexp= np.exp(1j*2*np.pi/Np*np.outer(ftone,t))
    
    fsig= np.dot(mtone,fcexp)
    
    S= 20*np.log10(np.linalg.norm(mtone))+10    
    V= S-SNR-10*np.log10(1/Np)
    L= 10**((V-10)/20) # noise scaling factor
    
    N= L*(np.random.randn(Np)+1j*np.random.randn(Np))/np.sqrt(2)
    
    ftot= fsig+N
        
    return ftot
 

def AoA_2D(Data_Matrix,Wavelength,Num_Climbing_Tx,TX_MA_Pitch_Y,Num_Rx,RX_MA_Pitch):
    ''' Data_Matrix should be of size (Total_Num_Rx*Num_Climbing_Tx,Number_Objects)
    
    '''
    Niter = 10
    Number_Objects = Data_Matrix.shape[1]
    fs_aoa= Wavelength/RX_MA_Pitch
    fs_Tx_vertical = Wavelength/TX_MA_Pitch_Y
    elevation_chirp_index_array = range(0,Data_Matrix.shape[0],Num_Rx) 
    Azimuth_Angle_Array = np.zeros((Num_Climbing_Tx,Number_Objects)) # For Tx1,2,3 and every range bin
    Azimuth_Frequency_Array = np.zeros((Num_Climbing_Tx,Number_Objects)) # For Tx1,2,3 and every range bin
    count_Tx_elevation = 0 # Count for each elevation Tx
    RangeVector_acrossRx = np.zeros((Num_Rx,Num_Climbing_Tx,Number_Objects),dtype='complex64')
    #Estimate the azimuth 
    for chirp_index in elevation_chirp_index_array:
        count_object = 0 # Count for every range bin
        for range_index in np.arange(Number_Objects):
            data_aoa= Data_Matrix[chirp_index:chirp_index+Num_Rx,np.array([range_index])].T
            RangeVector_acrossRx[:,count_Tx_elevation,count_object] = data_aoa.T[:,0]
            freq,faoa,evalx= extract_single_dominant_aoa_freq(data_aoa,fs_aoa,Niter)
            Azimuth_Frequency_Array[count_Tx_elevation,count_object] = np.asscalar(freq)
            Azimuth_Angle_Array[count_Tx_elevation,count_object] = np.asscalar(faoa)
            count_object += 1
        count_Tx_elevation += 1
    
    CoherentAvg_Azimuth = np.zeros((Num_Climbing_Tx,Number_Objects),dtype='complex64')
    Elevation_Angle_Array = np.zeros((Number_Objects))
    Elevation_Frequency_Array_Hz = np.zeros((Number_Objects))
    # Estimate the elevation from the coherently averaged data
    for range_bin_index in np.arange(0,Azimuth_Frequency_Array.shape[1]): 
        count=0
        for azimuth_angle_index in np.arange(0,Azimuth_Frequency_Array.shape[0]):
            Vandermond_Vector = np.e**(-1j*2*np.pi*Azimuth_Frequency_Array[azimuth_angle_index,range_bin_index]*np.arange(count,Num_Rx+count)*(1/fs_aoa)).reshape(1,Num_Rx) # Vandermond vector to correct for the phase
            CoherentAvg_Azimuth[azimuth_angle_index,range_bin_index] = np.dot(Vandermond_Vector.squeeze(),RangeVector_acrossRx[:,azimuth_angle_index,range_bin_index]) #Coherent averaging across receivers
            count+=1
        freq_elevation,faoa_elevation,evalx = extract_single_dominant_aoa_freq(CoherentAvg_Azimuth[:,range_bin_index].reshape((1,Num_Climbing_Tx)),fs_Tx_vertical,Niter)
        Elevation_Angle_Array[range_bin_index] = faoa_elevation
        Elevation_Frequency_Array_Hz[range_bin_index] = freq_elevation
    #Elevation_Frequency_Array_Radians = Elevation_Frequency_Array_Hz*2*np.pi/fs_aoa_elevation
    epsillon_azimuth = 1e-2 # Threshold for azimuth frequency 
    epsillon_elevation = 1e-2 # # Threshold for elevation frequency 
    Theta_est_rad = np.zeros((Number_Objects))
    Phi_est_rad = np.zeros((Number_Objects))
    # Take the mean of the azimuth frequencies for each of the staggered Txs and use this as the azimuth frequency
    Azimuth_Frequency_Array = np.mean(Azimuth_Frequency_Array,axis=0)[None,:] # Comment out this line if you want to choose any one of the elevation Txs for computation
    StaggeredTx_Azimuth = 0 # Indicates which of the staggered Txs to consider for Azimuth angle/frequency (Since each of the staggered Txs give the same azimuth information)
    for Obj in np.arange(Number_Objects):
        if np.absolute(Azimuth_Frequency_Array[StaggeredTx_Azimuth,Obj]) <= epsillon_azimuth and np.absolute(Elevation_Frequency_Array_Hz[Obj]) <= epsillon_elevation:
            Theta_est_rad[Obj] = 0
            Phi_est_rad[Obj] = 0
        elif np.absolute(Azimuth_Frequency_Array[StaggeredTx_Azimuth,Obj]) <= epsillon_azimuth and np.absolute(Elevation_Frequency_Array_Hz[Obj]) >= epsillon_elevation:
            Phi_est_rad[Obj] = np.pi/2
            Theta_est_rad[Obj] = np.arcsin(Elevation_Frequency_Array_Hz[Obj]/np.sin(Phi_est_rad[Obj]))
        elif np.absolute(Azimuth_Frequency_Array[StaggeredTx_Azimuth,Obj]) >= epsillon_azimuth and np.absolute(Elevation_Frequency_Array_Hz[Obj]) <= epsillon_elevation:
            Phi_est_rad[Obj]  = 0
            Theta_est_rad[Obj] = np.arcsin(Azimuth_Frequency_Array[StaggeredTx_Azimuth,Obj]/np.cos(Phi_est_rad[Obj]))
        else:
            Phi_est_rad[Obj] = np.arctan(np.divide(Elevation_Frequency_Array_Hz[Obj],Azimuth_Frequency_Array[StaggeredTx_Azimuth,Obj]))
            Theta_est_rad[Obj] = np.arcsin(Azimuth_Frequency_Array[StaggeredTx_Azimuth,Obj]/np.cos(Phi_est_rad[Obj]))
            
    
    
    Phi_est_deg = Phi_est_rad*180/np.pi
    Theta_est_deg = np.rad2deg(Theta_est_rad)
    Theta_est_deg = -Theta_est_deg
    Azimuth_Frequency_Array = -Azimuth_Frequency_Array
    Elevation_Frequency_Array_Hz = -Elevation_Frequency_Array_Hz
    
    return Phi_est_deg, Theta_est_deg, Azimuth_Frequency_Array, Elevation_Frequency_Array_Hz


def fft_to_pointcloud(fs_aoa,Nchan,Nramp,inxd,cgain,Ts,lamo,RRes):
    
    sinthx= (inxd[3]-Nchan//2)*(fs_aoa/Nchan)
    
    inxv= np.abs(sinthx)>1    
    sinthx[inxv]= np.sign(sinthx)[inxv]
    
    costhx= np.sqrt(1-sinthx**2)
    fdopa= (inxd[2]-4)/(Nramp*Ts)
    vdopa= fdopa*(lamo/2)*3.6 # doppler in km/h
    scats= cgain[inxd]
    R= inxd[0]*RRes
    PCpts= R*np.vstack((-sinthx,sinthx*0,costhx))
    PCaux= np.vstack((R,scats,vdopa,inxd[1]))    
    PC= np.vstack((PCpts,PCaux)).T
        
    return PC,sinthx


def extract_pc_via_fft(datr,Np_valid,Nramp,Nrampe,Nrx,Nrxe,Ndcomb,bfth_sqr,fs_aoa,Ts1,lamo,RRes):

    dcomb= np.exp(-1j*(2*np.pi/Ndcomb)*np.arange(Ndcomb)).astype('complex64')
        
    xff= datr[:,0:2*Nramp*Nrx].reshape(-1,2*Nramp,Nrx)
     
    xff_uo= xff[0:Np_valid,:,:]#*cal_mat[None,:,:] # cal application

    pxc1= xff_uo[:,0:Nramp,:] # take the first 8 ramp
    pxc2= xff_uo[:,Nramp:2*Nramp,:] # take the next 8 ramp
            
    pxzp1= np.pad(pxc1,((0,0),(0,Nrampe-Nramp),(0,Nrxe-Nrx)), 'constant') # zeropad the sensor axis
    pxzp2= np.pad(pxc2,((0,0),(0,Nrampe-Nramp),(0,Nrxe-Nrx)), 'constant') # zeropad the sensor axis

    pxbf1= np.fft.fft(pxzp1,axis=2) # fft along sensor axis
    pxbf2= np.fft.fft(pxzp2,axis=2) # fft along sensor axis

    pxbfst1= np.fft.fft(pxbf1,axis=1) # fft along slow time/doppler
    pxbfst2= np.fft.fft(pxbf2,axis=1) # fft along slow time/doppler

    pxbfst12= pxbfst1[:,None,:,:]+dcomb[None,:,None,None]*pxbfst2[:,None,:,:] # combine the data with phase shifts
    
    Einp= np.sum(xff_uo.real**2+xff_uo.imag**2,(1,2)) # input energy
    Eout= pxbfst12.real**2+pxbfst12.imag**2 # output energy

    cgain= Eout/Einp[:,None,None,None] # correlation gain 
    Gainx= np.fft.fftshift(cgain,axes=(2,3))

    inx= np.where(Gainx>bfth_sqr[:,None,None,None])
    
    Gainy= np.zeros_like(Gainx)
    Gainy[inx]= Gainx[inx]
    
    datax= np.amax(Gainx,axis=(1,2,3))
        
    inxa= sts_clustering.detect_local_minima(-Gainy) # more accurate but gives less points
 
    PC,xcomp= fft_to_pointcloud(fs_aoa,Nrxe,Nramp,inxa,Gainx,Ts1,lamo,RRes)
    
    return PC,datax
    