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
    
    # instead of random initial seed, using fixed seed (seed is real no: 1+j*0)
    #x= np.random.randn(ACM.shape[0],ACM.shape[2])
    x = np.ones((ACM.shape[0],ACM.shape[2]))
    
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

    N= xdata.shape[1]
    w= comp_kay_weights(N)
    angth= (2.0/3.0)*np.pi # if the angle change exceeds this, fs/2 is added to process this frequency around DC   

    fext= extract_single_frequency_fs_check_beta(evec,fs,w,N,angth)
    
    return fext,evalx,evec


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


def extract_single_frequency_fs_check_beta(f,fs,w,N,angth):
    '''
    f  : Input Data vector
    fs : smapling rate in Hz
    w  : Kay window vector
    N  : Length of Input samples
    angth : scalar threshold
    '''
# Kay, A Fast and Accurate Single Frequency Estimator
# IEEE Transactions on Acoustics, Speech, and Signal Processing ( Volume: 37, Issue: 12, Dec 1989 )
# Vectorized to extract many rows
# Added fs/2 detection and fix
    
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

def gen_optimal_fs_retired(N1start,fs,fact,Ndel,Npoints,fname,pno):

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
    plt.grid(True)
    plt.subplot(4,1,2)
    plt.plot(inx,yval[:,4],'-o')
    plt.legend(['fs ratio'])
    plt.grid(True)
    plt.subplot(4,1,3)
    plt.plot(inx,yval[:,7],'-o')
    plt.legend(['gcd'])
    plt.grid(True)
    plt.subplot(4,1,4)
    plt.plot(inx,yval[:,5:7],'-o')
    plt.legend(['err1_frac','err2_frac'])
    plt.grid(True)
        
#    np.savetxt(fname,yval,delimiter=',')
    
    fullstr="Ts1,Ts2,fs1,fs2,fs1/fs2,err1,err2,gcdno,i,j,Ramptime_hex,Ts1_delta_hex,Ts2_delta_hex\n"
    
    print(yval)
    
    for i in range(yval.shape[0]):
        parts= ','.join(yval[i,:].astype('str'))+','+hex(Npoints)+','+hex(np.round(yval[i,-2]).astype('int')-Npoints)+','+hex(np.round(yval[i,-1]).astype('int')-Npoints)
        fullstr= fullstr+parts+'\n'
    
    f = open(fname,'w')    
    f.write(fullstr)
    f.close()
    
    return yval


def gen_optimal_fs(N1start,fs,fact,Ndel,Npoints,fname,pno):

    import math
    import matplotlib.pyplot as plt
        
    datax=[]
    
    for i in range(N1start,N1start+Ndel,1):
        N2start= np.round(i*fact).astype('int')
        for j in range(N2start,N2start+2*Ndel,1):
            Ts1= i/fs
            Ts2= j/fs
            fs1= 1/Ts1*1e6
            fs2= 1/Ts2*1e6
            fs1x= np.round(fs1).astype('int')
            fs2x= np.round(fs2).astype('int')        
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
    plt.grid(True)
    plt.subplot(4,1,2)
    plt.plot(inx,yval[:,4],'-o')
    plt.legend(['fs ratio'])
    plt.grid(True)
    plt.subplot(4,1,3)
    plt.plot(inx,yval[:,7],'-o')
    plt.legend(['gcd'])
    plt.grid(True)
    plt.subplot(4,1,4)
    plt.plot(inx,yval[:,5:7],'-o')
    plt.legend(['err1_frac','err2_frac'])
    plt.grid(True)
        
#    np.savetxt(fname,yval,delimiter=',')
    
    fullstr="Ts1,Ts2,fs1,fs2,fs1/fs2,err1,err2,gcdno,i,j,Ramptime_hex,Ts1_delta_hex,Ts2_delta_hex\n"
    
    print(yval)
    
    for i in range(yval.shape[0]):
        parts= ','.join(yval[i,:].astype('str'))+','+hex(Npoints)+','+hex(np.round(yval[i,-2]).astype('int')-Npoints)+','+hex(np.round(yval[i,-1]).astype('int')-Npoints)
        fullstr= fullstr+parts+'\n'
    
    f = open(fname,'w')    
    f.write(fullstr)
    f.close()
    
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
    
    #Einp= np.sum(xff_uo.real**2+xff_uo.imag**2,(1,2)) # input energy
    Eout= pxbfst12.real**2+pxbfst12.imag**2 # output energy

    cgain= Eout#/Einp[:,None,None,None] # correlation gain 
    Gainx= np.fft.fftshift(cgain,axes=(2,3))

    inx= np.where(Gainx>bfth_sqr[:,None,None,None])
    
    Gainy= np.zeros_like(Gainx)
    Gainy[inx]= Gainx[inx]
    
    datax= np.amax(Gainx,axis=(1,2,3))
        
    inxa= sts_clustering.detect_local_minima(-Gainy) # more accurate but gives less points
 
    PC,xcomp= fft_to_pointcloud(fs_aoa,Nrxe,Nramp,inxa,Gainx,Ts1,lamo,RRes)
    
    return PC,datax


def AoA_2D(Data_Matrix, Wavelength, TX_MA_Pitch_Y, Num_Rx, RX_MA_Pitch, Niter, flag_elev_ang_est, flag_angest_useTx2, flag_overlappedboard, flag_SensbasedStitch, finaldopp, tau_tx1, tau_tx2, tau_tx3):
    '''
    Data_Matrix should be of size (Total_Num_Rx*Total_Num_Tx,Number_Objects)
    The Sensor Data will be in the order: Rx0,Rx1,Rx2,Rx3
    '''
    Num_Tx = int(Data_Matrix.shape[0]/Num_Rx)
    fs_Rx_horizontal= Wavelength/RX_MA_Pitch
    fs_Tx_vertical = Wavelength/TX_MA_Pitch_Y
    
    Elevation_Frequency_Array = np.zeros((Data_Matrix.shape[1],1))
    # array to hold the estimates of azimuth frequency for all detected objects
    if flag_angest_useTx2==1:
        Azimuth_Frequency_Array = np.zeros((Data_Matrix.shape[1],Num_Tx-1)) 
    else:
        Azimuth_Frequency_Array = np.zeros((Data_Matrix.shape[1],1))
        
    #Data_Matrix_Cube=np.reshape(Data_Matrix.T,(-1,Num_Rx,Num_Tx),order='F').transpose((1,0,2)) # [Sensors,NumdetObj,Txs]
    
    if flag_angest_useTx2 == 1:
        #data_aoa_bottom = Data_Matrix[0:2*Num_Rx, :] # data for synthesizing the bottom row
        #### For Arcade data the below commands are not required, only above command is required
        data_aoa_bottom_Tx0 = Data_Matrix[0:Num_Rx, :]
        data_aoa_bottom_Tx1 = Data_Matrix[Num_Rx:2*Num_Rx, :]
        data_aoa_bottom_Tx0 = np.flipud(data_aoa_bottom_Tx0)
        data_aoa_bottom_Tx1 = np.flipud(data_aoa_bottom_Tx1)
        #### {{ We need to stitch before eigen filtering to avoid inter Tx stitching phase jumps due to filtering
        #Eigen filter both Tx data before finding phase jump
        #corout_Tx0 = sts_correlate(data_aoa_bottom_Tx0.T)
        #ACM_Tx0    = vtoeplitz(corout_Tx0)
        #evec_Tx0,evalx_Tx0 = extract_maxeigenv(ACM_Tx0,Niter)
        #corout_Tx1 = sts_correlate(data_aoa_bottom_Tx1.T)
        #ACM_Tx1    = vtoeplitz(corout_Tx1)
        #evec_Tx1,evalx_Tx1 = extract_maxeigenv(ACM_Tx1,Niter)
        #data_aoa_bottom_Tx0 = evec_Tx0.T #[NumRx, number of objects]
        #data_aoa_bottom_Tx1 = evec_Tx1.T #[NumRx, number of objects]
        ## }}
        
        #xx = data_aoa_bottom_Tx1[Num_Rx-1,:]/data_aoa_bottom_Tx0[0,:]
        if (flag_SensbasedStitch==1 and flag_overlappedboard==1):
            phase1 = np.arctan2(np.imag(data_aoa_bottom_Tx1[Num_Rx-1,:]), np.real(data_aoa_bottom_Tx1[Num_Rx-1,:]))
            phase0 = np.arctan2(np.imag(data_aoa_bottom_Tx0[0,:]), np.real(data_aoa_bottom_Tx0[0,:]))
            phase_jump = phase1 - phase0
            phase_jump[phase_jump > np.pi] -= 2*np.pi
            phase_jump[phase_jump <= -np.pi] += 2*np.pi
            #yy = xx*data_aoa_bottom_Tx0
            yy = np.exp(1j*phase_jump)*data_aoa_bottom_Tx0
            data_aoa_bottom = np.concatenate((data_aoa_bottom_Tx1, yy[1:,:]), axis=0)
        elif (flag_SensbasedStitch==1 and flag_overlappedboard==0): # forward interpolation
            freq_left, evalx, evec = extract_single_dominant_frequency(data_aoa_bottom_Tx1.T, fs_Rx_horizontal, Niter) # estimate frequency based on right synthesized array
            projected_phase = np.angle(data_aoa_bottom_Tx1[-1,:]) + freq_left*2*np.pi/fs_Rx_horizontal 
            normalize_leftb = np.exp(1j*projected_phase)/data_aoa_bottom_Tx0[0,:] #Sai: In future, avoid division and subtract in phase
            bn_normalize = normalize_leftb*data_aoa_bottom_Tx0
            data_aoa_bottom = np.vstack((data_aoa_bottom_Tx1, bn_normalize))
        elif (flag_SensbasedStitch==0 and flag_overlappedboard==1):	#doppler based/ overlapping sensor averaging
		    # compensate doppler based phase jump
            phase_correction_right = np.exp(-1j*2*np.pi*finaldopp[:,None]*tau_tx1) # for Tx0 (right side)
            data_aoa_bottom_Tx1    = data_aoa_bottom_Tx1 * phase_correction_right.T
            data_aoa_bottom = np.vstack((data_aoa_bottom_Tx1[0:Num_Rx-1,:], (data_aoa_bottom_Tx1[Num_Rx-1,:] + data_aoa_bottom_Tx0[Num_Rx-Num_Rx,:])/2, data_aoa_bottom_Tx0[1:Num_Rx,:]))			    
        else: #doppler based/ concatenation
		    # compensate doppler based phase jump
            phase_correction_right = np.exp(-1j*2*np.pi*finaldopp[:,None]*tau_tx1) # for Tx0 (right side)
            data_aoa_bottom_Tx1    = data_aoa_bottom_Tx1 * phase_correction_right.T
            data_aoa_bottom = np.vstack((data_aoa_bottom_Tx1, data_aoa_bottom_Tx0))
            
        ##{{ Need to perform Eigen filtering after stiching the data_aoa_bottom
        # corout_aoa_bottom = sts_correlate(data_aoa_bottom.T)
        # ACM_aoa_bottom    = vtoeplitz(corout_aoa_bottom)
        # evec_aoa_bottom,evalx_Tx0 = extract_maxeigenv(ACM_aoa_bottom,Niter)
        # #data_aoa_bottom_Tx0 = evec_Tx0.T #[NumRx, number of objects]
        # #data_aoa_bottom_Tx1 = evec_Tx1.T #[NumRx, number of objects]
        # data_aoa_bottom = evec_aoa_bottom.T #[NumRx, number of objects]
        ##}}
        #data_aoa_bottom = np.vstack((data_aoa_bottom_Tx1[0:Num_Rx-1,:], (data_aoa_bottom_Tx1[Num_Rx-1,:] + yy[0,:])/2 , yy[1:Num_Rx,:]))
        
        #data_aoa_bottom = np.vstack((data_aoa_bottom_Tx1[0:Num_Rx-1,:], (data_aoa_bottom_Tx1[Num_Rx-1,:] + data_aoa_bottom_Tx0[0,:])/2 , data_aoa_bottom_Tx0[1:Num_Rx,:]))
    else:
        data_aoa_bottom = Data_Matrix[0:Num_Rx, :] # data for synthesizing the bottom row
        data_aoa_bottom = np.flipud(data_aoa_bottom) # This is not required for Arcade log, [Rx0 Rx1 Rx2 Rx3] where Rx0 is leftmost physical Rx
        
    if flag_elev_ang_est == 1:
        # numbering on elevation axis for synthesized array
        elevation_num   = np.arange(1, Num_Tx)
        data_aoa_mid    = Data_Matrix[2*Num_Rx:3*Num_Rx, :] # data for synthesizing the mid row
        data_aoa_mid    = np.flipud(data_aoa_mid)
        data_aoa_top    = Data_Matrix[3*Num_Rx::, :] # data for synthesizing the top row
        data_aoa_top    = np.flipud(data_aoa_top)
    else:
        # numbering on elevation axis for synthesized array
        elevation_num = np.arange(1, 2) # a scalar number
    
    for elevno in elevation_num: # for every row of synthesized array, numbering starts from bottom of array
        if elevno == 1: # synthesize the bottom row
            if flag_angest_useTx2 ==1:
                #data = np.vstack((data_aoa_bottom[Num_Rx:2*Num_Rx-1, :], (data_aoa_bottom[2*Num_Rx-1, :] + data_aoa_bottom[0, :])/2, data_aoa_bottom[1:Num_Rx, :])).T #[Number of objects, 2*Num_Rx-1]
                data = data_aoa_bottom.T
                                
                # zero pad to nearest power of two by just adding a single zero at the end
                # data = np.append(data, np.zeros((data.shape[0],1)), axis=1) #[Number of objects, 2*Num_Rx]
            else:
                data = data_aoa_bottom.T #[Number of objects, Num_Rx]
            #extended_sensor_array = np.copy(data).T #[Num_rx, Number of objects]
            
        elif elevno ==2: # synthesize middle row
            data = data_aoa_mid.T #[Number of objects, Num_Rx]
        else: # synthesize top row
            data = data_aoa_top.T #[Number of objects, Num_Rx]
        
        # estimate azimuth frequency using spectral estimation 
        freq_x, evalx, evec = extract_single_dominant_frequency(data, fs_Rx_horizontal, Niter)
        Azimuth_Frequency_Array[:,elevno-1]   = freq_x # azimuth fequency estimates for all detected objects
#        if elevno == 1:
#            extended_sensor_array = evec #eigen vector [Number of objects, length of bottom array]
#        elif elevno ==2:
#            eigen_vec_mid_row = evec #eigen vector [Number of objects, length of middle array]
#        else:
#            eigen_vec_top_row = evec #eigen vector [Number of objects, length of top array]
        
    # now, find elevation frequency estimates
    if flag_elev_ang_est:
#        PhaseCorrection_Grid = np.array([np.arange(ele,ele+Num_Rx) for ele in np.arange(1,Num_Tx-1)]).T[:,None,:]   
#          
#        if flag_angest_useTx2 == 1:
#            RemoveAzimuth_ExtendedSensorArray = np.sum(extended_sensor_array*np.exp(np.outer(-1j*2*np.pi/fs_Rx_horizontal*np.arange(0,2*Num_Rx),Azimuth_Frequency_Array[None,:,0:1])),axis=0)
#        else:
#            RemoveAzimuth_ExtendedSensorArray = np.sum(extended_sensor_array*np.exp(np.outer(-1j*2*np.pi/fs_Rx_horizontal*np.arange(0,Num_Rx),Azimuth_Frequency_Array[None,:,0:1])),axis=0)
#        
#        # replacing the synthesized rx sensors for middle and top row with their corresponding eigen vector (filtered output)
#        Data_Matrix_Cube[:,:,2] = eigen_vec_mid_row.T #[length of middle array, Number of objects]  
#        Data_Matrix_Cube[:,:,3] = eigen_vec_top_row.T #[length of middle array, Number of objects]
#        RemoveAzimuth_RemainingSensorArrays = np.sum(Data_Matrix_Cube[:,:,2::]*np.exp(-1j*2*np.pi/fs_Rx_horizontal*PhaseCorrection_Grid*Azimuth_Frequency_Array[None,:,1::]),axis=0)
#        data_aoa_elevation = np.append(RemoveAzimuth_ExtendedSensorArray[:,None],RemoveAzimuth_RemainingSensorArrays,axis=1)
        #data_aoa_elevation = np.append(data_aoa_elevation,np.zeros((data_aoa_elevation.shape[0],1)),axis=1)
        phase_correction_mid = np.exp(-1j*2*np.pi*finaldopp[:,None]*tau_tx2) # for Tx2 
        data_aoa_mid_dopp_corrected = data_aoa_mid * phase_correction_mid.T
        phase_correction_top = np.exp(-1j*2*np.pi*finaldopp[:,None]*tau_tx3)
        data_aoa_top_dopp_corrected = data_aoa_top * phase_correction_top.T
        data_aoa_elevation_scheme_A = np.vstack((data_aoa_bottom[2,:],data_aoa_mid_dopp_corrected[1,:],data_aoa_top_dopp_corrected[0,:])).T
        data_aoa_elevation_scheme_B = np.vstack((data_aoa_bottom[3,:],data_aoa_mid_dopp_corrected[2,:],data_aoa_top_dopp_corrected[1,:])).T
        data_aoa_elevation_scheme_C = np.vstack((data_aoa_bottom[4,:],data_aoa_mid_dopp_corrected[3,:],data_aoa_top_dopp_corrected[2,:])).T
        freq_y,evaly,evec = extract_single_dominant_frequency(data_aoa_elevation_scheme_A, fs_Tx_vertical, Niter)
        Elevation_Frequency_Array = np.copy(freq_y)
        Number_Objects = len(freq_y)
        epsillon_azimuth = 1e-2 # Threshold for azimuth frequency 
        epsillon_elevation = 1e-2 # # Threshold for elevation frequency 
        Theta_est_rad = np.zeros((Number_Objects))
        Phi_est_rad = np.zeros((Number_Objects))
        #Azimuth_Frequency_Array = np.mean(Azimuth_Frequency_Array,axis=0)[None,:] # Comment out this line if you want to choose any one of the elevation Txs for computation
        StaggeredTx_Azimuth = 0 # Indicates which of the staggered Txs to consider for Azimuth angle/frequency (Since each of the staggered Txs give the same azimuth information)
        for Obj in np.arange(Number_Objects):
            if np.absolute(Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]) <= epsillon_azimuth and np.absolute(Elevation_Frequency_Array[Obj]) <= epsillon_elevation:
                Theta_est_rad[Obj] = 0
                Phi_est_rad[Obj] = 0
            elif np.absolute(Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]) <= epsillon_azimuth and np.absolute(Elevation_Frequency_Array[Obj]) >= epsillon_elevation:
                Phi_est_rad[Obj] = np.pi/2
                Theta_est_rad[Obj] = np.arcsin(Elevation_Frequency_Array[Obj]/np.sin(Phi_est_rad[Obj]))
            elif np.absolute(Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]) >= epsillon_azimuth and np.absolute(Elevation_Frequency_Array[Obj]) <= epsillon_elevation:
                Phi_est_rad[Obj]  = 0
                Theta_est_rad[Obj] = np.arcsin(Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]/np.cos(Phi_est_rad[Obj]))
            else:
                Phi_est_rad[Obj] = np.arctan(np.divide(Elevation_Frequency_Array[Obj],Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]))
                Theta_est_rad[Obj] = np.arcsin(Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]/np.cos(Phi_est_rad[Obj]))
        Phi_est_deg = Phi_est_rad*180/np.pi
        Theta_est_deg = Theta_est_rad*180/np.pi 
    else:
        Phi_est_deg   = []
        Theta_est_deg = []
        Elevation_Frequency_Array = np.zeros((Data_Matrix.shape[1]))
        
    if flag_elev_ang_est == 1:
        Azimuth_Frequency_Array_mean = np.mean(Azimuth_Frequency_Array,axis=1)
    else:
        Azimuth_Frequency_Array_mean = Azimuth_Frequency_Array[:,0]
         
    if flag_angest_useTx2==1:
        return Phi_est_deg, Theta_est_deg, Azimuth_Frequency_Array_mean, Elevation_Frequency_Array
    else:
        return Phi_est_deg, Theta_est_deg, Azimuth_Frequency_Array_mean, Elevation_Frequency_Array 
    
        
def AoA(Data_Matrix, Wavelength, TX_MA_Pitch_Y, Num_Rx, RX_MA_Pitch, Niter, flag_elev_ang_est, flag_angest_useTx2, flag_overlappedboard, flag_SensbasedStitch, finaldopp, tau_tx1, tau_tx2, tau_tx3):
    '''
    Data_Matrix should be of size (Total_Num_Rx*Total_Num_Tx,Number_Objects)
    The Sensor Data will be in the order: Rx0,Rx1,Rx2,Rx3
    '''
    Num_Tx = int(Data_Matrix.shape[0]/Num_Rx)
    fs_Rx_horizontal= Wavelength/RX_MA_Pitch
    fs_Tx_vertical = Wavelength/TX_MA_Pitch_Y
    
    
    # array to hold the estimates of azimuth frequency for all detected objects
    Elevation_Frequency_Array = np.zeros((Data_Matrix.shape[1],1))
    if flag_angest_useTx2==1:
        Azimuth_Frequency_Array = np.zeros((Data_Matrix.shape[1],Num_Tx-1)) 
    else:
        Azimuth_Frequency_Array = np.zeros((Data_Matrix.shape[1],1))
        
        
    #Data_Matrix_Cube=np.reshape(Data_Matrix.T,(-1,Num_Rx,Num_Tx),order='F').transpose((1,0,2)) # [Sensors,NumdetObj,Txs]
    
    if flag_angest_useTx2 == 1:
        #data_aoa_bottom = Data_Matrix[0:2*Num_Rx, :] # data for synthesizing the bottom row
        #### For Arcade data the below commands are not required, only above command is required
        data_aoa_bottom_Tx0 = Data_Matrix[0:Num_Rx, :]
        data_aoa_bottom_Tx1 = Data_Matrix[Num_Rx:2*Num_Rx, :]
#        data_aoa_bottom_Tx0 = np.flipud(data_aoa_bottom_Tx0)
#        data_aoa_bottom_Tx1 = np.flipud(data_aoa_bottom_Tx1)
        #### {{ We need to stitch before eigen filtering to avoid inter Tx stitching phase jumps due to filtering
        #Eigen filter both Tx data before finding phase jump
        #corout_Tx0 = sts_correlate(data_aoa_bottom_Tx0.T)
        #ACM_Tx0    = vtoeplitz(corout_Tx0)
        #evec_Tx0,evalx_Tx0 = extract_maxeigenv(ACM_Tx0,Niter)
        #corout_Tx1 = sts_correlate(data_aoa_bottom_Tx1.T)
        #ACM_Tx1    = vtoeplitz(corout_Tx1)
        #evec_Tx1,evalx_Tx1 = extract_maxeigenv(ACM_Tx1,Niter)
        #data_aoa_bottom_Tx0 = evec_Tx0.T #[NumRx, number of objects]
        #data_aoa_bottom_Tx1 = evec_Tx1.T #[NumRx, number of objects]
        ## }}
        
        #xx = data_aoa_bottom_Tx1[Num_Rx-1,:]/data_aoa_bottom_Tx0[0,:]
        if (flag_SensbasedStitch==1 and flag_overlappedboard==1):
#            phase1 = np.arctan2(np.imag(data_aoa_bottom_Tx1[Num_Rx-1,:]), np.real(data_aoa_bottom_Tx1[Num_Rx-1,:]))
#            phase0 = np.arctan2(np.imag(data_aoa_bottom_Tx0[0,:]), np.real(data_aoa_bottom_Tx0[0,:]))
            phase1 = np.arctan2(np.imag(data_aoa_bottom_Tx1[0,:]), np.real(data_aoa_bottom_Tx1[0,:]))
            phase0 = np.arctan2(np.imag(data_aoa_bottom_Tx0[Num_Rx-1,:]), np.real(data_aoa_bottom_Tx0[Num_Rx-1,:]))
            phase_jump = phase0 - phase1
            phase_jump[phase_jump > np.pi] -= 2*np.pi
            phase_jump[phase_jump <= -np.pi] += 2*np.pi
            #yy = xx*data_aoa_bottom_Tx0
            yy = np.exp(1j*phase_jump)*data_aoa_bottom_Tx1
            data_aoa_bottom = np.concatenate((data_aoa_bottom_Tx0, yy[1:,:]), axis=0)
        elif (flag_SensbasedStitch==1 and flag_overlappedboard==0): # forward interpolation
            freq_left, evalx, evec = extract_single_dominant_frequency(data_aoa_bottom_Tx0.T, fs_Rx_horizontal, Niter) # estimate frequency based on right synthesized array
            projected_phase = np.angle(data_aoa_bottom_Tx0[-1,:]) + freq_left*2*np.pi/fs_Rx_horizontal 
            normalize_leftb = np.exp(1j*projected_phase)/data_aoa_bottom_Tx1[0,:] #Sai: In future, avoid division and subtract in phase
            bn_normalize = normalize_leftb*data_aoa_bottom_Tx1
            data_aoa_bottom = np.vstack((data_aoa_bottom_Tx0, bn_normalize))
        elif (flag_SensbasedStitch==0 and flag_overlappedboard==1):	#doppler based/ overlapping sensor averaging
		    # compensate doppler based phase jump
            phase_correction_right = np.exp(-1j*2*np.pi*finaldopp[:,None]*tau_tx1) # for Tx1 (right side)
            data_aoa_bottom_Tx1    = data_aoa_bottom_Tx1 * phase_correction_right.T
            data_aoa_bottom = np.vstack((data_aoa_bottom_Tx0[0:Num_Rx-1,:], (data_aoa_bottom_Tx0[Num_Rx-1,:] + data_aoa_bottom_Tx1[Num_Rx-Num_Rx,:])/2, data_aoa_bottom_Tx1[1:Num_Rx,:]))			    
        else: #doppler based/ concatenation
		    # compensate doppler based phase jump
            phase_correction_right = np.exp(-1j*2*np.pi*finaldopp[:,None]*tau_tx1) # for Tx1 (right side)
            data_aoa_bottom_Tx1    = data_aoa_bottom_Tx1 * phase_correction_right.T
            data_aoa_bottom = np.vstack((data_aoa_bottom_Tx0, data_aoa_bottom_Tx1))
            
        ##{{ Need to perform Eigen filtering after stiching the data_aoa_bottom
        # corout_aoa_bottom = sts_correlate(data_aoa_bottom.T)
        # ACM_aoa_bottom    = vtoeplitz(corout_aoa_bottom)
        # evec_aoa_bottom,evalx_Tx0 = extract_maxeigenv(ACM_aoa_bottom,Niter)
        # #data_aoa_bottom_Tx0 = evec_Tx0.T #[NumRx, number of objects]
        # #data_aoa_bottom_Tx1 = evec_Tx1.T #[NumRx, number of objects]
        # data_aoa_bottom = evec_aoa_bottom.T #[NumRx, number of objects]
        ##}}
        #data_aoa_bottom = np.vstack((data_aoa_bottom_Tx1[0:Num_Rx-1,:], (data_aoa_bottom_Tx1[Num_Rx-1,:] + yy[0,:])/2 , yy[1:Num_Rx,:]))
        
        #data_aoa_bottom = np.vstack((data_aoa_bottom_Tx1[0:Num_Rx-1,:], (data_aoa_bottom_Tx1[Num_Rx-1,:] + data_aoa_bottom_Tx0[0,:])/2 , data_aoa_bottom_Tx0[1:Num_Rx,:]))
    else:
        data_aoa_bottom = Data_Matrix[0:Num_Rx, :] # data for synthesizing the bottom row
        #data_aoa_bottom = np.flipud(data_aoa_bottom) # This is not required for Arcade log, [Rx0 Rx1 Rx2 Rx3] where Rx0 is leftmost physical Rx
        
    if flag_elev_ang_est == 1:
        # numbering on elevation axis for synthesized array
        elevation_num   = np.arange(1, Num_Tx)
        data_aoa_mid    = Data_Matrix[2*Num_Rx:3*Num_Rx, :] # data for synthesizing the mid row
        data_aoa_top    = Data_Matrix[3*Num_Rx::, :] # data for synthesizing the top row
    else:
        # numbering on elevation axis for synthesized array
        elevation_num = np.arange(1, 2) # a scalar number
    
    for elevno in elevation_num: # for every row of synthesized array, numbering starts from bottom of array
        if elevno == 1: # synthesize the bottom row
            if flag_angest_useTx2 ==1:
                #data = np.vstack((data_aoa_bottom[Num_Rx:2*Num_Rx-1, :], (data_aoa_bottom[2*Num_Rx-1, :] + data_aoa_bottom[0, :])/2, data_aoa_bottom[1:Num_Rx, :])).T #[Number of objects, 2*Num_Rx-1]
                data = data_aoa_bottom.T
                                
                # zero pad to nearest power of two by just adding a single zero at the end
                # data = np.append(data, np.zeros((data.shape[0],1)), axis=1) #[Number of objects, 2*Num_Rx]
            else:
                data = data_aoa_bottom.T #[Number of objects, Num_Rx]
            #extended_sensor_array = np.copy(data).T #[Num_rx, Number of objects]
            
        elif elevno ==2: # synthesize middle row
            data = data_aoa_mid.T #[Number of objects, Num_Rx]
        else: # synthesize top row
            data = data_aoa_top.T #[Number of objects, Num_Rx]
        
        # estimate azimuth frequency using spectral estimation 
        freq_x, evalx, evec = extract_single_dominant_frequency(data, fs_Rx_horizontal, Niter)
        Azimuth_Frequency_Array[:,elevno-1]   = freq_x # azimuth fequency estimates for all detected objects
#        if elevno == 1:
#            extended_sensor_array = evec #eigen vector [Number of objects, length of bottom array]
#        elif elevno ==2:
#            eigen_vec_mid_row = evec #eigen vector [Number of objects, length of middle array]
#        else:
#            eigen_vec_top_row = evec #eigen vector [Number of objects, length of top array]
        
    # now, find elevation frequency estimates
    if flag_elev_ang_est:
        #PhaseCorrection_Grid = np.array([np.arange(ele,ele+Num_Rx) for ele in np.arange(1,Num_Tx-1)]).T[:,None,:]   
          
#        if flag_angest_useTx2 == 1:
#            RemoveAzimuth_ExtendedSensorArray = np.sum(extended_sensor_array*np.exp(np.outer(-1j*2*np.pi/fs_Rx_horizontal*np.arange(0,2*Num_Rx),Azimuth_Frequency_Array[None,:,0:1])),axis=0)
#        else:
#            RemoveAzimuth_ExtendedSensorArray = np.sum(extended_sensor_array*np.exp(np.outer(-1j*2*np.pi/fs_Rx_horizontal*np.arange(0,Num_Rx),Azimuth_Frequency_Array[None,:,0:1])),axis=0)
#        
        # replacing the synthesized rx sensors for middle and top row with their corresponding eigen vector (filtered output)
#        Data_Matrix_Cube[:,:,2] = eigen_vec_mid_row.T #[length of middle array, Number of objects]  
#        Data_Matrix_Cube[:,:,3] = eigen_vec_top_row.T #[length of middle array, Number of objects]
        #RemoveAzimuth_RemainingSensorArrays = np.sum(Data_Matrix_Cube[:,:,2::]*np.exp(-1j*2*np.pi/fs_Rx_horizontal*PhaseCorrection_Grid*Azimuth_Frequency_Array[None,:,1::]),axis=0)
        #data_aoa_elevation = np.append(RemoveAzimuth_ExtendedSensorArray[:,None],RemoveAzimuth_RemainingSensorArrays,axis=1)
        #data_aoa_elevation = np.append(data_aoa_elevation,np.zeros((data_aoa_elevation.shape[0],1)),axis=1)
        phase_correction_mid = np.exp(-1j*2*np.pi*finaldopp[:,None]*tau_tx2) # for Tx2 
        data_aoa_mid_dopp_corrected = data_aoa_mid * phase_correction_mid.T
        phase_correction_top = np.exp(-1j*2*np.pi*finaldopp[:,None]*tau_tx3)
        data_aoa_top_dopp_corrected = data_aoa_top * phase_correction_top.T
        data_aoa_elevation_scheme_C = np.vstack((data_aoa_bottom[3,:],data_aoa_mid_dopp_corrected[0,:],data_aoa_top_dopp_corrected[1,:])).T
        data_aoa_elevation_scheme_B = np.vstack((data_aoa_bottom[4,:],data_aoa_mid_dopp_corrected[1,:],data_aoa_top_dopp_corrected[2,:])).T
        data_aoa_elevation_scheme_A = np.vstack((data_aoa_bottom[5,:],data_aoa_mid_dopp_corrected[2,:],data_aoa_top_dopp_corrected[3,:])).T
        freq_y,evaly,evec = extract_single_dominant_frequency(data_aoa_elevation_scheme_C, fs_Tx_vertical, Niter)
        Elevation_Frequency_Array = np.copy(freq_y)
        
        
        Number_Objects = len(freq_y)
        epsillon_azimuth = 1e-2 # Threshold for azimuth frequency 
        epsillon_elevation = 1e-2 # # Threshold for elevation frequency 
        Theta_est_rad = np.zeros((Number_Objects))
        Phi_est_rad = np.zeros((Number_Objects))
        #Azimuth_Frequency_Array = np.mean(Azimuth_Frequency_Array,axis=0)[None,:] # Comment out this line if you want to choose any one of the elevation Txs for computation
        StaggeredTx_Azimuth = 0 # Indicates which of the staggered Txs to consider for Azimuth angle/frequency (Since each of the staggered Txs give the same azimuth information)
        for Obj in np.arange(Number_Objects):
            if np.absolute(Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]) <= epsillon_azimuth and np.absolute(Elevation_Frequency_Array[Obj]) <= epsillon_elevation:
                Theta_est_rad[Obj] = 0
                Phi_est_rad[Obj] = 0
            elif np.absolute(Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]) <= epsillon_azimuth and np.absolute(Elevation_Frequency_Array[Obj]) >= epsillon_elevation:
                Phi_est_rad[Obj] = np.pi/2
                Theta_est_rad[Obj] = np.arcsin(Elevation_Frequency_Array[Obj]/np.sin(Phi_est_rad[Obj]))
            elif np.absolute(Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]) >= epsillon_azimuth and np.absolute(Elevation_Frequency_Array[Obj]) <= epsillon_elevation:
                Phi_est_rad[Obj]  = 0
                Theta_est_rad[Obj] = np.arcsin(Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]/np.cos(Phi_est_rad[Obj]))
            else:
                Phi_est_rad[Obj] = np.arctan(np.divide(Elevation_Frequency_Array[Obj],Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]))
                Theta_est_rad[Obj] = np.arcsin(Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]/np.cos(Phi_est_rad[Obj]))
        Phi_est_deg = Phi_est_rad*180/np.pi
        Theta_est_deg = Theta_est_rad*180/np.pi 
    else:
        Phi_est_deg   = []
        Theta_est_deg = []
        Elevation_Frequency_Array = np.zeros((Data_Matrix.shape[1]))
        
#    if flag_elev_ang_est == 1:
#        Azimuth_Frequency_Array_mean = np.mean(Azimuth_Frequency_Array,axis=1)
#    else:
#        Azimuth_Frequency_Array_mean = Azimuth_Frequency_Array[:,0]
    Azimuth_Frequency_Array_mean = Azimuth_Frequency_Array[:,0]
     
    if flag_angest_useTx2==1:
        return Phi_est_deg, Theta_est_deg, Azimuth_Frequency_Array_mean, Elevation_Frequency_Array
    else:
        return Phi_est_deg, Theta_est_deg, Azimuth_Frequency_Array_mean, Elevation_Frequency_Array 



def AoA_rev4(Data_Matrix, Wavelength, TX_MA_Pitch_Y, Num_Rx, RX_MA_Pitch, Niter, flag_elev_ang_est, flag_angest_useTx2, flag_overlappedboard, flag_SensbasedStitch, finaldopp, tau_tx1, tau_tx2, tau_tx3):
    '''
    Data_Matrix should be of size (Total_Num_Rx*Total_Num_Tx,Number_Objects)
    The Sensor Data will be in the order: Rx0,Rx1,Rx2,Rx3
    '''
    Num_Tx = int(Data_Matrix.shape[0]/Num_Rx)
    fs_Rx_horizontal= Wavelength/RX_MA_Pitch
    fs_Tx_vertical = Wavelength/TX_MA_Pitch_Y
    
    
    # array to hold the estimates of azimuth frequency for all detected objects
    Elevation_Frequency_Array = np.zeros((Data_Matrix.shape[1],1))
    if flag_angest_useTx2==1:
        Azimuth_Frequency_Array = np.zeros((Data_Matrix.shape[1],2)) # 2 rows of virtual array
    else:
        Azimuth_Frequency_Array = np.zeros((Data_Matrix.shape[1],1))
        
        
    #Data_Matrix_Cube=np.reshape(Data_Matrix.T,(-1,Num_Rx,Num_Tx),order='F').transpose((1,0,2)) # [Sensors,NumdetObj,Txs]
    
    if flag_angest_useTx2 == 1:
        #data_aoa_bottom = Data_Matrix[0:2*Num_Rx, :] # data for synthesizing the bottom row
        #### For Arcade data the below commands are not required, only above command is required
        data_aoa_bottom_Tx0 = Data_Matrix[0:Num_Rx, :]
        data_aoa_bottom_Tx1 = Data_Matrix[Num_Rx:2*Num_Rx, :]
        data_aoa_bottom_Tx3 = Data_Matrix[2*Num_Rx:3*Num_Rx, :]
#        data_aoa_bottom_Tx0 = np.flipud(data_aoa_bottom_Tx0)
#        data_aoa_bottom_Tx1 = np.flipud(data_aoa_bottom_Tx1)
        #### {{ We need to stitch before eigen filtering to avoid inter Tx stitching phase jumps due to filtering
        #Eigen filter both Tx data before finding phase jump
        #corout_Tx0 = sts_correlate(data_aoa_bottom_Tx0.T)
        #ACM_Tx0    = vtoeplitz(corout_Tx0)
        #evec_Tx0,evalx_Tx0 = extract_maxeigenv(ACM_Tx0,Niter)
        #corout_Tx1 = sts_correlate(data_aoa_bottom_Tx1.T)
        #ACM_Tx1    = vtoeplitz(corout_Tx1)
        #evec_Tx1,evalx_Tx1 = extract_maxeigenv(ACM_Tx1,Niter)
        #data_aoa_bottom_Tx0 = evec_Tx0.T #[NumRx, number of objects]
        #data_aoa_bottom_Tx1 = evec_Tx1.T #[NumRx, number of objects]
        ## }}
        
        #xx = data_aoa_bottom_Tx1[Num_Rx-1,:]/data_aoa_bottom_Tx0[0,:]
        if (flag_SensbasedStitch==1 and flag_overlappedboard==1):
#            phase1 = np.arctan2(np.imag(data_aoa_bottom_Tx1[Num_Rx-1,:]), np.real(data_aoa_bottom_Tx1[Num_Rx-1,:]))
#            phase0 = np.arctan2(np.imag(data_aoa_bottom_Tx0[0,:]), np.real(data_aoa_bottom_Tx0[0,:]))
            phase1 = np.arctan2(np.imag(data_aoa_bottom_Tx1[0,:]), np.real(data_aoa_bottom_Tx1[0,:]))
            phase0 = np.arctan2(np.imag(data_aoa_bottom_Tx0[Num_Rx-1,:]), np.real(data_aoa_bottom_Tx0[Num_Rx-1,:]))
            phase_jump = phase0 - phase1
            phase_jump[phase_jump > np.pi] -= 2*np.pi
            phase_jump[phase_jump <= -np.pi] += 2*np.pi
            #yy = xx*data_aoa_bottom_Tx0
            yy = np.exp(1j*phase_jump)*data_aoa_bottom_Tx1
            data_aoa_bottom = np.concatenate((data_aoa_bottom_Tx0, yy[1:,:]), axis=0)
        elif (flag_SensbasedStitch==1 and flag_overlappedboard==0): # forward interpolation
            freq_left, evalx, evec = extract_single_dominant_frequency(data_aoa_bottom_Tx0.T, fs_Rx_horizontal, Niter) # estimate frequency based on right synthesized array
            projected_phase = np.angle(data_aoa_bottom_Tx0[-1,:]) + freq_left*2*np.pi/fs_Rx_horizontal 
            normalize_leftb = np.exp(1j*projected_phase)/data_aoa_bottom_Tx1[0,:] #Sai: In future, avoid division and subtract in phase
            bn_normalize = normalize_leftb*data_aoa_bottom_Tx1
            data_aoa_bottom = np.vstack((data_aoa_bottom_Tx0, bn_normalize))
        elif (flag_SensbasedStitch==0 and flag_overlappedboard==1):	#doppler based/ overlapping sensor averaging
		    # compensate doppler based phase jump
            phase_correction_right = np.exp(-1j*2*np.pi*finaldopp[:,None]*tau_tx1) # for Tx1 (right side)
            data_aoa_bottom_Tx1    = data_aoa_bottom_Tx1 * phase_correction_right.T
            data_aoa_bottom = np.vstack((data_aoa_bottom_Tx0[0:Num_Rx-1,:], (data_aoa_bottom_Tx0[Num_Rx-1,:] + data_aoa_bottom_Tx1[Num_Rx-Num_Rx,:])/2, data_aoa_bottom_Tx1[1:Num_Rx,:]))			    
        else: #doppler based/ concatenation
		    # compensate doppler based phase jump
            phase_correction_right = np.exp(-1j*2*np.pi*finaldopp[:,None]*tau_tx1) # for Tx1 (right side)
            data_aoa_bottom_Tx1    = data_aoa_bottom_Tx1 * phase_correction_right.T
            
            phase_correction = np.exp(-1j*2*np.pi*finaldopp[:,None]*tau_tx2) # for Tx1 (right side)
            data_aoa_bottom_Tx3    = data_aoa_bottom_Tx3 * phase_correction.T
            
            data_aoa_bottom = np.vstack((data_aoa_bottom_Tx0, data_aoa_bottom_Tx1,data_aoa_bottom_Tx3))
            
        ##{{ Need to perform Eigen filtering after stiching the data_aoa_bottom
        # corout_aoa_bottom = sts_correlate(data_aoa_bottom.T)
        # ACM_aoa_bottom    = vtoeplitz(corout_aoa_bottom)
        # evec_aoa_bottom,evalx_Tx0 = extract_maxeigenv(ACM_aoa_bottom,Niter)
        # #data_aoa_bottom_Tx0 = evec_Tx0.T #[NumRx, number of objects]
        # #data_aoa_bottom_Tx1 = evec_Tx1.T #[NumRx, number of objects]
        # data_aoa_bottom = evec_aoa_bottom.T #[NumRx, number of objects]
        ##}}
        #data_aoa_bottom = np.vstack((data_aoa_bottom_Tx1[0:Num_Rx-1,:], (data_aoa_bottom_Tx1[Num_Rx-1,:] + yy[0,:])/2 , yy[1:Num_Rx,:]))
        
        #data_aoa_bottom = np.vstack((data_aoa_bottom_Tx1[0:Num_Rx-1,:], (data_aoa_bottom_Tx1[Num_Rx-1,:] + data_aoa_bottom_Tx0[0,:])/2 , data_aoa_bottom_Tx0[1:Num_Rx,:]))
    else:
        data_aoa_bottom = Data_Matrix[0:Num_Rx, :] # data for synthesizing the bottom row
        #data_aoa_bottom = np.flipud(data_aoa_bottom) # This is not required for Arcade log, [Rx0 Rx1 Rx2 Rx3] where Rx0 is leftmost physical Rx
        
    if flag_elev_ang_est == 1:
        # numbering on elevation axis for synthesized array
        elevation_num   = np.arange(1, Num_Tx-1)
       # data_aoa_mid    = Data_Matrix[2*Num_Rx:3*Num_Rx, :] # data for synthesizing the mid row
        data_aoa_top    = Data_Matrix[3*Num_Rx::, :] # data for synthesizing the top row
    else:
        # numbering on elevation axis for synthesized array
        elevation_num = np.arange(1, 2) # a scalar number
    
    for elevno in elevation_num: # for every row of synthesized array, numbering starts from bottom of array
        if elevno == 1: # synthesize the bottom row
            if flag_angest_useTx2 ==1:
                #data = np.vstack((data_aoa_bottom[Num_Rx:2*Num_Rx-1, :], (data_aoa_bottom[2*Num_Rx-1, :] + data_aoa_bottom[0, :])/2, data_aoa_bottom[1:Num_Rx, :])).T #[Number of objects, 2*Num_Rx-1]
                data = data_aoa_bottom.T
                                
                # zero pad to nearest power of two by just adding a single zero at the end
                # data = np.append(data, np.zeros((data.shape[0],1)), axis=1) #[Number of objects, 2*Num_Rx]
            else:
                data = data_aoa_bottom.T #[Number of objects, Num_Rx]
            #extended_sensor_array = np.copy(data).T #[Num_rx, Number of objects]
            

        else: # synthesize top row
            data = data_aoa_top.T #[Number of objects, Num_Rx]
        
        # estimate azimuth frequency using spectral estimation 
        freq_x, evalx, evec = extract_single_dominant_frequency(data, fs_Rx_horizontal, Niter)
        Azimuth_Frequency_Array[:,elevno-1]   = freq_x # azimuth fequency estimates for all detected objects
#        if elevno == 1:
#            extended_sensor_array = evec #eigen vector [Number of objects, length of bottom array]
#        elif elevno ==2:
#            eigen_vec_mid_row = evec #eigen vector [Number of objects, length of middle array]
#        else:
#            eigen_vec_top_row = evec #eigen vector [Number of objects, length of top array]
        
    # now, find elevation frequency estimates
    if flag_elev_ang_est:
        #PhaseCorrection_Grid = np.array([np.arange(ele,ele+Num_Rx) for ele in np.arange(1,Num_Tx-1)]).T[:,None,:]   
          
#        if flag_angest_useTx2 == 1:
#            RemoveAzimuth_ExtendedSensorArray = np.sum(extended_sensor_array*np.exp(np.outer(-1j*2*np.pi/fs_Rx_horizontal*np.arange(0,2*Num_Rx),Azimuth_Frequency_Array[None,:,0:1])),axis=0)
#        else:
#            RemoveAzimuth_ExtendedSensorArray = np.sum(extended_sensor_array*np.exp(np.outer(-1j*2*np.pi/fs_Rx_horizontal*np.arange(0,Num_Rx),Azimuth_Frequency_Array[None,:,0:1])),axis=0)
#        
        # replacing the synthesized rx sensors for middle and top row with their corresponding eigen vector (filtered output)
#        Data_Matrix_Cube[:,:,2] = eigen_vec_mid_row.T #[length of middle array, Number of objects]  
#        Data_Matrix_Cube[:,:,3] = eigen_vec_top_row.T #[length of middle array, Number of objects]
        #RemoveAzimuth_RemainingSensorArrays = np.sum(Data_Matrix_Cube[:,:,2::]*np.exp(-1j*2*np.pi/fs_Rx_horizontal*PhaseCorrection_Grid*Azimuth_Frequency_Array[None,:,1::]),axis=0)
        #data_aoa_elevation = np.append(RemoveAzimuth_ExtendedSensorArray[:,None],RemoveAzimuth_RemainingSensorArrays,axis=1)
        #data_aoa_elevation = np.append(data_aoa_elevation,np.zeros((data_aoa_elevation.shape[0],1)),axis=1)

        phase_correction_top = np.exp(-1j*2*np.pi*finaldopp[:,None]*tau_tx3)
        data_aoa_top_dopp_corrected = data_aoa_top * phase_correction_top.T
        data_aoa_elevation_scheme_D = np.vstack((data_aoa_bottom[7,:],data_aoa_top_dopp_corrected[0,:])).T
        data_aoa_elevation_scheme_C = np.vstack((data_aoa_bottom[8,:],data_aoa_top_dopp_corrected[1,:])).T
        data_aoa_elevation_scheme_B = np.vstack((data_aoa_bottom[9,:],data_aoa_top_dopp_corrected[2,:])).T
        data_aoa_elevation_scheme_A = np.vstack((data_aoa_bottom[10,:],data_aoa_top_dopp_corrected[3,:])).T
        freq_y,evaly,evec = extract_single_dominant_frequency(data_aoa_elevation_scheme_A, fs_Tx_vertical, Niter)
        Elevation_Frequency_Array = np.copy(freq_y)
        
        
        Number_Objects = len(freq_y)
        epsillon_azimuth = 1e-2 # Threshold for azimuth frequency 
        epsillon_elevation = 1e-2 # # Threshold for elevation frequency 
        Theta_est_rad = np.zeros((Number_Objects))
        Phi_est_rad = np.zeros((Number_Objects))
        #Azimuth_Frequency_Array = np.mean(Azimuth_Frequency_Array,axis=0)[None,:] # Comment out this line if you want to choose any one of the elevation Txs for computation
        StaggeredTx_Azimuth = 0 # Indicates which of the staggered Txs to consider for Azimuth angle/frequency (Since each of the staggered Txs give the same azimuth information)
        for Obj in np.arange(Number_Objects):
            if np.absolute(Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]) <= epsillon_azimuth and np.absolute(Elevation_Frequency_Array[Obj]) <= epsillon_elevation:
                Theta_est_rad[Obj] = 0
                Phi_est_rad[Obj] = 0
            elif np.absolute(Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]) <= epsillon_azimuth and np.absolute(Elevation_Frequency_Array[Obj]) >= epsillon_elevation:
                Phi_est_rad[Obj] = np.pi/2
                Theta_est_rad[Obj] = np.arcsin(Elevation_Frequency_Array[Obj]/np.sin(Phi_est_rad[Obj]))
            elif np.absolute(Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]) >= epsillon_azimuth and np.absolute(Elevation_Frequency_Array[Obj]) <= epsillon_elevation:
                Phi_est_rad[Obj]  = 0
                Theta_est_rad[Obj] = np.arcsin(Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]/np.cos(Phi_est_rad[Obj]))
            else:
                Phi_est_rad[Obj] = np.arctan(np.divide(Elevation_Frequency_Array[Obj],Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]))
                Theta_est_rad[Obj] = np.arcsin(Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]/np.cos(Phi_est_rad[Obj]))
        Phi_est_deg = Phi_est_rad*180/np.pi
        Theta_est_deg = Theta_est_rad*180/np.pi 
    else:
        Phi_est_deg   = []
        Theta_est_deg = []
        Elevation_Frequency_Array = np.zeros((Data_Matrix.shape[1]))
        
#    if flag_elev_ang_est == 1:
#        Azimuth_Frequency_Array_mean = np.mean(Azimuth_Frequency_Array,axis=1)
#    else:
#        Azimuth_Frequency_Array_mean = Azimuth_Frequency_Array[:,0]
    Azimuth_Frequency_Array_mean = Azimuth_Frequency_Array[:,0]
     
    if flag_angest_useTx2==1:
        return Phi_est_deg, Theta_est_deg, Azimuth_Frequency_Array_mean, Elevation_Frequency_Array
    else:
        return Phi_est_deg, Theta_est_deg, Azimuth_Frequency_Array_mean, Elevation_Frequency_Array 



def AoA_test(Data_Matrix, Wavelength, TX_MA_Pitch_Y, Num_Rx, RX_MA_Pitch, Niter, flag_elev_ang_est, flag_angest_useTx2, flag_overlappedboard, flag_SensbasedStitch, finaldopp, phase_tau_tx1, tau_tx2, tau_tx3):
    '''
    Data_Matrix should be of size (Total_Num_Rx*Total_Num_Tx,Number_Objects)
    The Sensor Data will be in the order: Rx0,Rx1,Rx2,Rx3
    '''
    Num_Tx = int(Data_Matrix.shape[0]/Num_Rx)
    fs_Rx_horizontal= Wavelength/RX_MA_Pitch
    fs_Tx_vertical = Wavelength/TX_MA_Pitch_Y
    
    
    # array to hold the estimates of azimuth frequency for all detected objects
    Elevation_Frequency_Array = np.zeros((Data_Matrix.shape[1],1))
    if flag_angest_useTx2==1:
        Azimuth_Frequency_Array = np.zeros((Data_Matrix.shape[1],Num_Tx-1)) 
    else:
        Azimuth_Frequency_Array = np.zeros((Data_Matrix.shape[1],1))
        
        
    #Data_Matrix_Cube=np.reshape(Data_Matrix.T,(-1,Num_Rx,Num_Tx),order='F').transpose((1,0,2)) # [Sensors,NumdetObj,Txs]
    
    if flag_angest_useTx2 == 1:
        #data_aoa_bottom = Data_Matrix[0:2*Num_Rx, :] # data for synthesizing the bottom row
        #### For Arcade data the below commands are not required, only above command is required
        data_aoa_bottom_Tx0 = Data_Matrix[0:Num_Rx, :]
        data_aoa_bottom_Tx1 = Data_Matrix[Num_Rx:2*Num_Rx, :]
#        data_aoa_bottom_Tx0 = np.flipud(data_aoa_bottom_Tx0)
#        data_aoa_bottom_Tx1 = np.flipud(data_aoa_bottom_Tx1)
        #### {{ We need to stitch before eigen filtering to avoid inter Tx stitching phase jumps due to filtering
        #Eigen filter both Tx data before finding phase jump
        #corout_Tx0 = sts_correlate(data_aoa_bottom_Tx0.T)
        #ACM_Tx0    = vtoeplitz(corout_Tx0)
        #evec_Tx0,evalx_Tx0 = extract_maxeigenv(ACM_Tx0,Niter)
        #corout_Tx1 = sts_correlate(data_aoa_bottom_Tx1.T)
        #ACM_Tx1    = vtoeplitz(corout_Tx1)
        #evec_Tx1,evalx_Tx1 = extract_maxeigenv(ACM_Tx1,Niter)
        #data_aoa_bottom_Tx0 = evec_Tx0.T #[NumRx, number of objects]
        #data_aoa_bottom_Tx1 = evec_Tx1.T #[NumRx, number of objects]
        ## }}
        
        #xx = data_aoa_bottom_Tx1[Num_Rx-1,:]/data_aoa_bottom_Tx0[0,:]
        if (flag_SensbasedStitch==1 and flag_overlappedboard==1):
#            phase1 = np.arctan2(np.imag(data_aoa_bottom_Tx1[Num_Rx-1,:]), np.real(data_aoa_bottom_Tx1[Num_Rx-1,:]))
#            phase0 = np.arctan2(np.imag(data_aoa_bottom_Tx0[0,:]), np.real(data_aoa_bottom_Tx0[0,:]))
            phase1 = np.arctan2(np.imag(data_aoa_bottom_Tx1[0,:]), np.real(data_aoa_bottom_Tx1[0,:]))
            phase0 = np.arctan2(np.imag(data_aoa_bottom_Tx0[Num_Rx-1,:]), np.real(data_aoa_bottom_Tx0[Num_Rx-1,:]))
            phase_jump = phase0 - phase1
            phase_jump[phase_jump > np.pi] -= 2*np.pi
            phase_jump[phase_jump <= -np.pi] += 2*np.pi
            #yy = xx*data_aoa_bottom_Tx0
            yy = np.exp(1j*phase_jump)*data_aoa_bottom_Tx1
            data_aoa_bottom = np.concatenate((data_aoa_bottom_Tx0, yy[1:,:]), axis=0)
        elif (flag_SensbasedStitch==1 and flag_overlappedboard==0): # forward interpolation
            freq_left, evalx, evec = extract_single_dominant_frequency(data_aoa_bottom_Tx0.T, fs_Rx_horizontal, Niter) # estimate frequency based on right synthesized array
            projected_phase = np.angle(data_aoa_bottom_Tx0[-1,:]) + freq_left*2*np.pi/fs_Rx_horizontal 
            normalize_leftb = np.exp(1j*projected_phase)/data_aoa_bottom_Tx1[0,:] #Sai: In future, avoid division and subtract in phase
            bn_normalize = normalize_leftb*data_aoa_bottom_Tx1
            data_aoa_bottom = np.vstack((data_aoa_bottom_Tx0, bn_normalize))
        elif (flag_SensbasedStitch==0 and flag_overlappedboard==1):	#doppler based/ overlapping sensor averaging
		    # compensate doppler based phase jump
            phase_correction_right = np.exp(-1j*2*np.pi*finaldopp[:,None]*tau_tx1) # for Tx1 (right side)
            data_aoa_bottom_Tx1    = data_aoa_bottom_Tx1 * phase_correction_right.T
            data_aoa_bottom = np.vstack((data_aoa_bottom_Tx0[0:Num_Rx-1,:], (data_aoa_bottom_Tx0[Num_Rx-1,:] + data_aoa_bottom_Tx1[Num_Rx-Num_Rx,:])/2, data_aoa_bottom_Tx1[1:Num_Rx,:]))			    
        else: #doppler based/ concatenation
		    # compensate doppler based phase jump
            phase_correction_right = phase_tau_tx1[None,:] # for Tx1 (right side)
            data_aoa_bottom_Tx1    = data_aoa_bottom_Tx1 * phase_correction_right
            data_aoa_bottom = np.vstack((data_aoa_bottom_Tx0, data_aoa_bottom_Tx1))
            
        ##{{ Need to perform Eigen filtering after stiching the data_aoa_bottom
        # corout_aoa_bottom = sts_correlate(data_aoa_bottom.T)
        # ACM_aoa_bottom    = vtoeplitz(corout_aoa_bottom)
        # evec_aoa_bottom,evalx_Tx0 = extract_maxeigenv(ACM_aoa_bottom,Niter)
        # #data_aoa_bottom_Tx0 = evec_Tx0.T #[NumRx, number of objects]
        # #data_aoa_bottom_Tx1 = evec_Tx1.T #[NumRx, number of objects]
        # data_aoa_bottom = evec_aoa_bottom.T #[NumRx, number of objects]
        ##}}
        #data_aoa_bottom = np.vstack((data_aoa_bottom_Tx1[0:Num_Rx-1,:], (data_aoa_bottom_Tx1[Num_Rx-1,:] + yy[0,:])/2 , yy[1:Num_Rx,:]))
        
        #data_aoa_bottom = np.vstack((data_aoa_bottom_Tx1[0:Num_Rx-1,:], (data_aoa_bottom_Tx1[Num_Rx-1,:] + data_aoa_bottom_Tx0[0,:])/2 , data_aoa_bottom_Tx0[1:Num_Rx,:]))
    else:
        data_aoa_bottom = Data_Matrix[0:Num_Rx, :] # data for synthesizing the bottom row
        #data_aoa_bottom = np.flipud(data_aoa_bottom) # This is not required for Arcade log, [Rx0 Rx1 Rx2 Rx3] where Rx0 is leftmost physical Rx
        
    if flag_elev_ang_est == 1:
        # numbering on elevation axis for synthesized array
        elevation_num   = np.arange(1, Num_Tx)
        data_aoa_mid    = Data_Matrix[2*Num_Rx:3*Num_Rx, :] # data for synthesizing the mid row
        data_aoa_top    = Data_Matrix[3*Num_Rx::, :] # data for synthesizing the top row
    else:
        # numbering on elevation axis for synthesized array
        elevation_num = np.arange(1, 2) # a scalar number
    
    for elevno in elevation_num: # for every row of synthesized array, numbering starts from bottom of array
        if elevno == 1: # synthesize the bottom row
            if flag_angest_useTx2 ==1:
                #data = np.vstack((data_aoa_bottom[Num_Rx:2*Num_Rx-1, :], (data_aoa_bottom[2*Num_Rx-1, :] + data_aoa_bottom[0, :])/2, data_aoa_bottom[1:Num_Rx, :])).T #[Number of objects, 2*Num_Rx-1]
                data = data_aoa_bottom.T
                                
                # zero pad to nearest power of two by just adding a single zero at the end
                # data = np.append(data, np.zeros((data.shape[0],1)), axis=1) #[Number of objects, 2*Num_Rx]
            else:
                data = data_aoa_bottom.T #[Number of objects, Num_Rx]
            #extended_sensor_array = np.copy(data).T #[Num_rx, Number of objects]
            
        elif elevno ==2: # synthesize middle row
            data = data_aoa_mid.T #[Number of objects, Num_Rx]
        else: # synthesize top row
            data = data_aoa_top.T #[Number of objects, Num_Rx]
        
        # estimate azimuth frequency using spectral estimation 
        freq_x, evalx, evec = extract_single_dominant_frequency(data, fs_Rx_horizontal, Niter)
        Azimuth_Frequency_Array[:,elevno-1]   = freq_x # azimuth fequency estimates for all detected objects
#        if elevno == 1:
#            extended_sensor_array = evec #eigen vector [Number of objects, length of bottom array]
#        elif elevno ==2:
#            eigen_vec_mid_row = evec #eigen vector [Number of objects, length of middle array]
#        else:
#            eigen_vec_top_row = evec #eigen vector [Number of objects, length of top array]
        
    # now, find elevation frequency estimates
    if flag_elev_ang_est:
        #PhaseCorrection_Grid = np.array([np.arange(ele,ele+Num_Rx) for ele in np.arange(1,Num_Tx-1)]).T[:,None,:]   
          
#        if flag_angest_useTx2 == 1:
#            RemoveAzimuth_ExtendedSensorArray = np.sum(extended_sensor_array*np.exp(np.outer(-1j*2*np.pi/fs_Rx_horizontal*np.arange(0,2*Num_Rx),Azimuth_Frequency_Array[None,:,0:1])),axis=0)
#        else:
#            RemoveAzimuth_ExtendedSensorArray = np.sum(extended_sensor_array*np.exp(np.outer(-1j*2*np.pi/fs_Rx_horizontal*np.arange(0,Num_Rx),Azimuth_Frequency_Array[None,:,0:1])),axis=0)
#        
        # replacing the synthesized rx sensors for middle and top row with their corresponding eigen vector (filtered output)
#        Data_Matrix_Cube[:,:,2] = eigen_vec_mid_row.T #[length of middle array, Number of objects]  
#        Data_Matrix_Cube[:,:,3] = eigen_vec_top_row.T #[length of middle array, Number of objects]
        #RemoveAzimuth_RemainingSensorArrays = np.sum(Data_Matrix_Cube[:,:,2::]*np.exp(-1j*2*np.pi/fs_Rx_horizontal*PhaseCorrection_Grid*Azimuth_Frequency_Array[None,:,1::]),axis=0)
        #data_aoa_elevation = np.append(RemoveAzimuth_ExtendedSensorArray[:,None],RemoveAzimuth_RemainingSensorArrays,axis=1)
        #data_aoa_elevation = np.append(data_aoa_elevation,np.zeros((data_aoa_elevation.shape[0],1)),axis=1)
        phase_correction_mid = np.exp(-1j*2*np.pi*finaldopp[:,None]*tau_tx2) # for Tx2 
        data_aoa_mid_dopp_corrected = data_aoa_mid * phase_correction_mid.T
        phase_correction_top = np.exp(-1j*2*np.pi*finaldopp[:,None]*tau_tx3)
        data_aoa_top_dopp_corrected = data_aoa_top * phase_correction_top.T
        data_aoa_elevation_scheme_C = np.vstack((data_aoa_bottom[3,:],data_aoa_mid_dopp_corrected[0,:],data_aoa_top_dopp_corrected[1,:])).T
        data_aoa_elevation_scheme_B = np.vstack((data_aoa_bottom[4,:],data_aoa_mid_dopp_corrected[1,:],data_aoa_top_dopp_corrected[2,:])).T
        data_aoa_elevation_scheme_A = np.vstack((data_aoa_bottom[5,:],data_aoa_mid_dopp_corrected[2,:],data_aoa_top_dopp_corrected[3,:])).T
        freq_y,evaly,evec = extract_single_dominant_frequency(data_aoa_elevation_scheme_C, fs_Tx_vertical, Niter)
        Elevation_Frequency_Array = np.copy(freq_y)
        
        
        Number_Objects = len(freq_y)
        epsillon_azimuth = 1e-2 # Threshold for azimuth frequency 
        epsillon_elevation = 1e-2 # # Threshold for elevation frequency 
        Theta_est_rad = np.zeros((Number_Objects))
        Phi_est_rad = np.zeros((Number_Objects))
        #Azimuth_Frequency_Array = np.mean(Azimuth_Frequency_Array,axis=0)[None,:] # Comment out this line if you want to choose any one of the elevation Txs for computation
        StaggeredTx_Azimuth = 0 # Indicates which of the staggered Txs to consider for Azimuth angle/frequency (Since each of the staggered Txs give the same azimuth information)
        for Obj in np.arange(Number_Objects):
            if np.absolute(Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]) <= epsillon_azimuth and np.absolute(Elevation_Frequency_Array[Obj]) <= epsillon_elevation:
                Theta_est_rad[Obj] = 0
                Phi_est_rad[Obj] = 0
            elif np.absolute(Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]) <= epsillon_azimuth and np.absolute(Elevation_Frequency_Array[Obj]) >= epsillon_elevation:
                Phi_est_rad[Obj] = np.pi/2
                Theta_est_rad[Obj] = np.arcsin(Elevation_Frequency_Array[Obj]/np.sin(Phi_est_rad[Obj]))
            elif np.absolute(Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]) >= epsillon_azimuth and np.absolute(Elevation_Frequency_Array[Obj]) <= epsillon_elevation:
                Phi_est_rad[Obj]  = 0
                Theta_est_rad[Obj] = np.arcsin(Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]/np.cos(Phi_est_rad[Obj]))
            else:
                Phi_est_rad[Obj] = np.arctan(np.divide(Elevation_Frequency_Array[Obj],Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]))
                Theta_est_rad[Obj] = np.arcsin(Azimuth_Frequency_Array[Obj,StaggeredTx_Azimuth]/np.cos(Phi_est_rad[Obj]))
        Phi_est_deg = Phi_est_rad*180/np.pi
        Theta_est_deg = Theta_est_rad*180/np.pi 
    else:
        Phi_est_deg   = []
        Theta_est_deg = []
        Elevation_Frequency_Array = np.zeros((Data_Matrix.shape[1]))
        
#    if flag_elev_ang_est == 1:
#        Azimuth_Frequency_Array_mean = np.mean(Azimuth_Frequency_Array,axis=1)
#    else:
#        Azimuth_Frequency_Array_mean = Azimuth_Frequency_Array[:,0]
    Azimuth_Frequency_Array_mean = Azimuth_Frequency_Array[:,0]
     
    if flag_angest_useTx2==1:
        return Phi_est_deg, Theta_est_deg, Azimuth_Frequency_Array_mean, Elevation_Frequency_Array
    else:
        return Phi_est_deg, Theta_est_deg, Azimuth_Frequency_Array_mean, Elevation_Frequency_Array 
        





