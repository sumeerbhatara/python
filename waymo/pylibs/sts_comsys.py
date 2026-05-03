# -*- coding: utf-8 -*-
"""
Created on Thu Dec 21 14:11:15 2017

@author: Apu
"""

# -*- coding: utf-8 -*-
"""
Created on Sun Aug 27 22:43:49 2017

@author: Apu
"""

import numpy as np
import matplotlib.pyplot as plt

def gen_pn_noise_wrapper(fs,fc,Np):

    Nx= np.ceil(np.log2(Np)).astype('int')
    Npoints= 2**Nx

    # PN table in dBc/Hz at RF carrier


    PN_derating= 20*np.log10(fc/79e9)
    
    pn_freqs= np.array([1e-1,   1e3,  100e3,  500e3,    1e6,    2e6,     10e6,    100e6,   200e6,   500e6])
    pn_dBcHz= np.array([-82.1, -82.1, -82.1,  -85.1,  -99.9, -110.0,   -130.0,   -145.0,    -200,    -200])+PN_derating

#    pn_freqs= np.array([1e-1,    1e3,  10e3,  100e3,  300e3,    1e6,      2e6,     10e6,    100e6,   200e6,   500e6])
#    pn_dBcHz= np.array([-77.0, -77.0, -84.0,  -87.0,  -87.0, -102.0,   -130.0,   -145.0,    -200,    -200,    -200])

    
    # PN reference point for scaling
    
    fref= pn_freqs[4]
    PNref= pn_dBcHz[4]
    
    pnsf,pnsf_dB,pni,pnsf_cor_dB1,pnsf_cor_dB2,pntf,tval,freq= gen_colored_noise(pn_freqs,pn_dBcHz,fs,Npoints,fref,PNref)
    
    return pntf[0:Np]
    

    
def gen_colored_noise(pn_freqs,pn_dBcHz,fs,Npoints,fref,PNref):

#   Preliminary

    Twin= (Npoints-1)/fs
    inx= np.arange(Npoints)
    tval= inx/fs
    freq= inx/Twin
    
    fo=0        

#   Generate spectral magnitudes for uniform samples fequencies

    pni= np.interp(np.log10(freq), np.log10(pn_freqs), pn_dBcHz)

#   Generation of flicker noise time series

    pnin= 10**((pni-10)/20) 
    pnc= pnin*np.exp(1j*2*np.pi*np.random.random(Npoints))
    pnt= np.real(np.fft.ifft(pnc))*Npoints

#   Determining the saling factor based on low frequency floor:

#   Extract the flat portion

    Nref= np.round((fo+fref)/freq[1]).astype('int')    

    N1= Nref-5
    N2= Nref+5
            
    pns= np.exp(1j*2*np.pi*fo*tval+1j*pnt)
    pnsf= np.fft.fft(pns*np.hanning(Npoints)*2)/Npoints
    pnsf_dB= 20*np.log10(np.abs(pnsf))    

#   Calculate correction factor

    Vn= np.sqrt(np.sum(np.abs(pnsf)[N1:N2+1]**2))    
    Pnoise= 10*np.log10(20*Vn**2)-10*np.log10((N2-N1)*freq[1])
    Psigna= 10*np.log10(10*1**2)
    PN= Pnoise-Psigna        
    PNerr= PNref-PN    
    cor_fact= 10**(PNerr/20)
#        cor_fact= 10**(PNerr/20)*np.sqrt(3)
    
 
#   Corrected PN

    pns_cor= np.exp(1j*2*np.pi*fo*tval+1j*pnt*cor_fact)
    pnsf_cor= np.fft.fft(pns_cor*np.hanning(Npoints)*2)/Npoints        
    pnsf_cor_dB1= 20*np.log10(np.abs(pnsf_cor))+10-10*np.log10(freq[1])

#   Corrected PN

    pns_cor= pnt*cor_fact
    pnsf_cor= np.fft.fft(pns_cor*np.hanning(Npoints)*2)/Npoints        
    pnsf_cor_dB2= 20*np.log10(np.abs(pnsf_cor))+10-10*np.log10(freq[1])



    pntf= pnt*cor_fact
    
    return pnsf,pnsf_dB,pni,pnsf_cor_dB1,pnsf_cor_dB2,pntf,tval,freq


def apply_TXBBF_transfer_function(datain,fs,TXBBF_pole,TXBBF_Q,Nsh_dac_rf,en_plots):
    
    pinp= np.repeat(datain,Nsh_dac_rf)
    
    data_filtered_time= apply_lpf(pinp,TXBBF_pole,fs)
    
    #pt,t,pt2=0
    
    return data_filtered_time


def plot_pout_acpr_evm(A,en_plots,fig_no):

    if (en_plots==1):
        plt.plot(fig_no)    
        plt.subplot(1,2,1)
        plt.plot(A[:,0],A[:,1],'-or',lw=2)
        plt.xlabel('Pout (dBm)')
        plt.ylabel('EVM (%)')   
        plt.grid('on')
        plt.subplot(1,2,2)
        plt.plot(A[:,0],A[:,2],'-b',A[:,0],A[:,3],'-m',lw=2,alpha=0.7)
        plt.legend(['ACPRL','ACPRR'])
        plt.xlabel('Pout (dBm)')    
        plt.ylabel('ACPR (dBc)')
        plt.grid('on')    
        
    return
    
def array_to_pwl(tl,xl):

    t= np.array(tl)
    x= np.array(xl)
    
    N= t.size
    
    delta= 0.05

    xx= np.repeat(x,2)
    tt= np.repeat(t,2)    
    tp= np.append(tt[1:],t[-1]*1.5)
    
    td= np.append(0,np.tile(np.array([-delta,+delta]),N))
    
    tval= td[0:-1]+tp
    fval= xx

    A= np.vstack((tval,fval)).T    
        
    return A


def show_spectrum_ifpower(data,fs,en_plots,fig_no):
    
    N= 2**np.floor(np.log2(data.size)).astype('int')    
    datax= data[0:N]    
    T= (N-1)/fs    
    freq= np.arange(0,N,1)/T    
    data_sp= np.fft.fft(datax*np.hanning(N)*2)/N
    dataz_dB= 10*np.log10(np.abs(data_sp))+10

    if (en_plots==1):
        plt.figure(fig_no)
        plt.title('PA Output Spectrum')
        plt.plot(freq,dataz_dB,'-k',lw=2,alpha=0.3)
        plt.xlabel('Frequency (Hz)')
        plt.ylabel('dBm')
        plt.grid('on')
        plt.axis([0,freq.max()/2,np.amin(dataz_dB),np.amax(dataz_dB)+5])
        
    return



def show_acpr_rfpower(data,band_powe,acpr_pow1,acpr_pow2,fsam,Nrej,NRBW,RBW,en_plots):
    
    Pcor= 13.01+(3-1.75)
        
    datac= data[Nrej:-1-Nrej]    
    N= 2**np.floor(np.log2(datac.size)).astype('int')    
    datax= datac[0:N]    
    T= (N-1)/fsam    
    freqx= np.arange(0,N,1)/T
    fres= 1/T

#    print(freqx[1],N)
    
    data_sp= np.fft.fft(datax*np.hanning(N)*2)/N

    data_sp_dBm= 10*np.log10(np.abs(data_sp)**2)+Pcor

    datay= np.reshape(data_sp,(N//NRBW,NRBW))    
    dataz= np.sum(np.abs(datay)**2,axis=1) # for plotting     
    dataz_dB= 10*np.log10(dataz)+Pcor

#   mask estimation:

    mask_freq_index= np.round((band_freq)/fres).astype('int')
#    print(mask_freq_index)
    mask_norm_fact= 10*np.log10(RBW/fres)
    mask_report= data_sp_dBm[mask_freq_index]+mask_norm_fact

#   in-band power estimation:

    power_freq_index= np.round((band_powe)/fres).astype('int')
    data_inbw= data_sp[power_freq_index[0]:power_freq_index[1]]
    Pout_no= np.sum(np.abs(data_inbw)**2)    
    Pout_dB= 10*np.log10(Pout_no)+Pcor

#   in-band power estimation:

    power_freq_index= np.round((acpr_pow1)/fres).astype('int')
    data_inbw= data_sp[power_freq_index[0]:power_freq_index[1]]
    Pout_no= np.sum(np.abs(data_inbw)**2)    
    Pout_ACPRR_dB= 10*np.log10(Pout_no)+Pcor

#   in-band power estimation:

    power_freq_index= np.round((acpr_pow2)/fres).astype('int')
    data_inbw= data_sp[power_freq_index[0]:power_freq_index[1]]
    Pout_no= np.sum(np.abs(data_inbw)**2)    
    Pout_ACPRL_dB= 10*np.log10(Pout_no)+Pcor

    ACPRR= Pout_ACPRR_dB-Pout_dB    
    ACPRL= Pout_ACPRL_dB-Pout_dB    

    plot_norm_fact= 10*np.log10(RBW/(fres*NRBW))
    
#   Plot generation
    
    freq= np.mean(np.reshape(freqx,(N//NRBW,NRBW)),axis=1)
        
    if (en_plots==1):
        plt.figure(500)
        plt.title('PA Output Spectrum')
        plt.plot(freq/1e9,dataz_dB+plot_norm_fact,'-r',lw=3)

        #plt.plot(Lmasks[:,0]/1e9,Lmasks[:,1],'-b',lw=3,alpha=0.3)        
        plt.legend(['RBW= '+str(RBW/1e6)+'MHz\nPout_dB= '+str(np.round(Pout_dB,1))+'dBm'])
        plt.xlabel('Frequency (GHz)')
        plt.ylabel('dBm')
        plt.grid('on')
        plt.axis([0,freq.max()/2e9,np.amin(dataz_dB),np.amax(dataz_dB)+5])
       
    return Pout_dB,ACPRL,ACPRR


def show_spectrum_rfpower(data,band_powe,band_freq,band_limi,fsam,Nrej,NRBW,RBW,en_plots):

    Rmasks= array_to_pwl(band_freq[0:3],band_limi[0:3])
    Lmasks= array_to_pwl(band_freq[3:6],band_limi[3:6])
    Dmasks= array_to_pwl(band_freq[6:],band_limi[6:])
    
    Pcor= 13.01+(3-1.75)
        
    datac= data[Nrej:-1-Nrej]    
    N= 2**np.floor(np.log2(datac.size)).astype('int')    
    datax= datac[0:N]    
    T= (N-1)/fsam    
    freqx= np.arange(0,N,1)/T
    fres= 1/T

#    print(freqx[1],N)
    
    data_sp= np.fft.fft(datax*np.hanning(N)*2)/N

    data_sp_dBm= 10*np.log10(np.abs(data_sp)**2)+Pcor

    datay= np.reshape(data_sp,(N//NRBW,NRBW))    
    dataz= np.sum(np.abs(datay)**2,axis=1) # for plotting     
    dataz_dB= 10*np.log10(dataz)+Pcor

#   mask estimation:

    mask_freq_index= np.round((band_freq)/fres).astype('int')
#    print(mask_freq_index)
    mask_norm_fact= 10*np.log10(RBW/fres)
    mask_report= data_sp_dBm[mask_freq_index]+mask_norm_fact

#   in-band power estimation:

    power_freq_index= np.round((band_powe)/fres).astype('int')

    data_inbw= data_sp[power_freq_index[0]:power_freq_index[1]]

    Pout_no= np.sum(np.abs(data_inbw)**2)
    
    Pout_dB= 10*np.log10(Pout_no)+Pcor

    plot_norm_fact= 10*np.log10(RBW/(fres*NRBW))
    
#   Plot generation
    
    freq= np.mean(np.reshape(freqx,(N//NRBW,NRBW)),axis=1)
        
    if (en_plots==1):
        plt.figure(500)
        plt.title('PA Output Spectrum')
        plt.plot(freq/1e9,dataz_dB+plot_norm_fact,'-r',lw=3)
        plt.plot(Rmasks[:,0]/1e9,Rmasks[:,1],'-b',lw=3,alpha=0.3)
        plt.plot(Dmasks[0:-1,0]/1e9,Dmasks[0:-1,1],'-b',lw=3,alpha=0.3)

        #plt.plot(Lmasks[:,0]/1e9,Lmasks[:,1],'-b',lw=3,alpha=0.3)        
        plt.legend(['RBW= '+str(RBW/1e6)+'MHz\nPout_dB= '+str(np.round(Pout_dB,1))+'dBm'])
        plt.xlabel('Frequency (GHz)')
        plt.ylabel('dBm')
        plt.grid('on')
        plt.axis([0,freq.max()/2e9,np.amin(dataz_dB),np.amax(dataz_dB)+5])
       
    return mask_report,Pout_dB
    
    
def show_spectrum_rfpower_old(data,fcar,fsam,Nrej,NRBW,en_plots):
        
    datac= data[Nrej:-1-Nrej]
    
    N= 2**np.floor(np.log2(datac.size)).astype('int')
    
    datax= datac[0:N]
    
    T= (N-1)/fsam
    
    freqx= np.arange(0,N,1)/T
    
    data_sp= np.fft.fft(datax*np.hanning(N)*2)/N

    datay= np.reshape(data_sp,(N//NRBW,NRBW))

    freq= np.mean(np.reshape(freqx,(N//NRBW,NRBW)),axis=1)

    dataz= np.sum(np.abs(datay)**2,axis=1) # for plotting 
    
    dataz_dB= 10*np.log10(dataz)+10
        
    if (en_plots==1):
        plt.figure(500)
        plt.title('PA Output Spectrum')
        plt.plot(freq/1e9,dataz_dB,'-k')
        plt.legend(['RBW= '+str((freqx[1]*NRBW)/1e6)+'MHz'])
        plt.xlabel('Frequency (GHz)')
        plt.ylabel('dBm')
        plt.grid('on')
        plt.axis([0,freq.max()/2e9,np.amin(dataz_dB),np.amax(dataz_dB)+5])
       
    return

def apply_lpf(pinp,fc,fs):
    from scipy import signal    
    wn= fc/(fs/2.0)        
    b, a= signal.butter(4, wn, btype='low', analog=False)
    pout= signal.lfilter(b, a, pinp)    

    return pout


def apply_golden_receiver(data,fcar,fsamp,fcuto,OSR):
    
    N= data.size    
    t= np.arange(0,N,1)/fsamp
    
    xLO= np.exp(1j*2*np.pi*fcar*t)    
    data_mix= xLO*data
   
    data_if= apply_lpf(data_mix,fcuto,fsamp)

    data_bbrate= data_if[::OSR]
    
    return data_bbrate
    
    
def apply_pa_curve(padata,data,en_plots):
#    from scipy import interpolate    

    t= np.arange(0,data.size,1)
    
    B= padata #np.loadtxt(fname)
        
    C=np.vstack((-B[:0:-1,:],B))  # create -ve side:
    
#    fun_pa_lookup = interpolate.interp1d(C[:,0],C[:,1],bounds_error='False',fill_value=(C[0,1],C[-1,1]))

    pa_out= np.interp(data, C[:,0],C[:,1], left=C[0,1],right=C[-1,1]) 


    if (en_plots==1):
        plt.figure(50)
        plt.subplot(2,1,1)
        plt.title('PA Transfer Curve')
        plt.plot(C[:,0],C[:,1],'-m')
        plt.legend(['transfer Curve'])
        plt.xlabel('Input')
        plt.ylabel('Output')
        plt.grid('on')
        plt.subplot(2,1,2)        
        plt.plot(t,data,'-r',t,pa_out,'-b',alpha=0.3)
        plt.legend(['PA Input','PA Output'])
        plt.xlabel('Sample #')
        plt.ylabel('Voltage')
        plt.grid('on')

    
    return pa_out


def compute_evm_show_constellation(iqdat,Nrej1,Nrej2,OSR,fig_no,en_plots):
#   Computes the EVM (%) and shows the constellation plots
#   iqdata = complex IQ sequence
#   OSR= ratio between symbol rate & sample rate
#   Nrej = No of samples to reject at both beginning & end of time

    ref_constell= np.array([0,1,2,3])
        
    ref_constell_symb= np.exp(1j*(ref_constell*np.pi/2 + np.pi/4))

    Rad= np.zeros(OSR)
    
    iqc= iqdat[Nrej1:-1-Nrej2]

    for i in range(OSR):
        data= iqc[i::OSR]
        Rmax= np.amax(np.abs(data))
        Rmin= np.amin(np.abs(data))
        Rad[i]= Rmax-Rmin
    
    inx= np.argmin(Rad)+0
    iqs= iqc[inx::OSR]

    histx,binx= np.histogram(np.angle(iqs),bins=1000) # evaluate the highest occuring angle
    
    symb_max_occur= binx[np.argmax(histx)]
    
    cor_fact= np.angle(-1j*symb_max_occur+1j*np.pi/4)
    
    iq_rotated= np.exp(1j*np.angle(cor_fact*iqs))
    
    nearest_indx= np.argmin(np.abs(iq_rotated[:,None]-ref_constell_symb[None,:]),axis=1)

    expected_symbol= ref_constell_symb[nearest_indx]

    Perr= np.sum(np.abs(iq_rotated-expected_symbol)**2)
    Psig= np.sum(np.abs(expected_symbol)**2)
    
    EVM_perc= np.sqrt(Perr/Psig)*100

    if (en_plots==1):
        
        plt.figure(fig_no)    
        plt.subplot(1,2,1)    
        plt.plot(iqs.real,iqs.imag,'b.',ms=8)
        plt.plot(iqc.real,iqc.imag,'-m',alpha=0.3)    
        zcirc= np.exp(1j*np.linspace(0,2*np.pi,100))
        plt.plot(zcirc.real,zcirc.imag,'-b',lw=2)
        plt.axis('equal')
        plt.axis([-1.5,1.5,-1.5,1.5]);
        plt.gca().set_aspect('equal', adjustable='box');
        plt.grid('on')
        plt.subplot(1,2,2)
        plt.title('Final EVM Constellation')    
        plt.plot(iq_rotated.real,iq_rotated.imag,'r.',ms=8,alpha=0.5)
        plt.plot(expected_symbol.real,expected_symbol.imag,'bo',ms=8,alpha=0.5)
        
        zcirc= np.exp(1j*np.linspace(0,2*np.pi,100))
        plt.plot(zcirc.real,zcirc.imag,'-b',lw=2,alpha=0.2)
        plt.legend(['EVM (%)= '+str(EVM_perc)])
        plt.axis('equal')
        plt.axis([-1.5,1.5,-1.5,1.5]);
        plt.gca().set_aspect('equal', adjustable='box');
        plt.grid('on')
    
        plt.figure(fig_no+1)
        plt.title('Input Data vs sample No')
        plt.plot(iqdat.real,'-r',lw=1,alpha=0.5)
        plt.plot(iqdat.imag,'-b',lw=1,alpha=0.5)
        
        plt.xlabel('samples')
        plt.ylabel('Voltage')
        plt.grid('on')
    
    return iqs, EVM_perc,iq_rotated,expected_symbol
          

def apply_TXBBF_transfer_function_old(datain,fs,TXBBF_pole,TXBBF_Q,Nsh_dac_rf,en_plots):

    fs_osr= fs*Nsh_dac_rf
    
    Timpulse= 20/TXBBF_pole
    Nimpulse= np.round(Timpulse*fs_osr).astype('int')+1
    
    t= np.arange(0,Nimpulse,1)/fs_osr
    
    wp= 2*np.pi*TXBBF_pole 
    
    alpha= 0.5*(wp/TXBBF_Q)
    omega= np.sqrt(wp**2-alpha**2)    
    
    pt2= (wp**2/omega**2)*np.exp(-alpha*t)*np.sin(omega*t)/Nsh_dac_rf
    pt1= np.exp(-wp*t)
    
    pt= np.convolve(pt2,pt1)/Nsh_dac_rf
    
    data_filtered_time= np.convolve(np.repeat(datain,Nsh_dac_rf),pt)/1.15

    if (en_plots==1):
        plt.figure(40)
        plt.subplot(2,1,1)
        plt.title('BBF Input (Blue) & BBF Output (Orange)')
        plt.plot(np.repeat(datain.real,Nsh_dac_rf))
        plt.plot(data_filtered_time.real,'-r',lw=3,alpha=0.3)
        plt.legend(['I channel'])
        plt.xlabel('samples')
        plt.ylabel('TX BBF output')
        plt.grid('on')
        plt.subplot(2,1,2)
        plt.plot(np.repeat(datain.imag,Nsh_dac_rf))
        plt.plot(data_filtered_time.imag,'-r',lw=3,alpha=0.3)
        plt.legend(['Q channel'])
        plt.xlabel('samples')
        plt.ylabel('TX BBF output')
        plt.grid('on')
        
    return data_filtered_time,pt,t,pt2


def apply_tx_mixer_w_noise(bbdat,fo,fs,IQgain,IQphase,pntf):

    iq_pha= np.deg2rad(IQphase)
    iq_mag= 10**(IQgain/20)   

    t= np.arange(0,bbdat.size,1)/fs
    
    iLO= np.cos(2*np.pi*fo*t-iq_pha/2+pntf)

    qLO= np.sin(2*np.pi*fo*t+iq_pha/2+pntf)
        
    mix_sig= (bbdat.real*iLO)/np.sqrt(iq_mag) + (bbdat.imag*qLO)*np.sqrt(iq_mag)

    return mix_sig    

    
def apply_tx_mixer(bbdat,fo,fs,IQgain,IQphase):

    iq_pha= np.deg2rad(IQphase)
    iq_mag= 10**(IQgain/20)   

    t= np.arange(0,bbdat.size,1)/fs
    
    iLO= np.cos(2*np.pi*fo*t-iq_pha/2)

    qLO= np.sin(2*np.pi*fo*t+iq_pha/2)
        
    mix_sig= (bbdat.real*iLO)/np.sqrt(iq_mag) + (bbdat.imag*qLO)*np.sqrt(iq_mag)

    return mix_sig    

    
def apply_complex_compression(datainc,G,IIP3):
    
    bbi= apply_3rd_order_compression(datainc.real,G,IIP3)
    bbq= apply_3rd_order_compression(datainc.imag,G,IIP3)
    
    sigbb= bbi+1j*bbq

    return sigbb
    
    
def apply_3rd_order_compression(datain,G,IIP3):
        
    Gno = 10**(G/20)
    Vinsq= 10**(IIP3/10)/10    
    c3= (4.0/3.0)*Gno/Vinsq
    
    dataout= Gno*datain - c3*datain**3
    
    return dataout
    

def apply_raised_cosine_filter(symbol_data_iq,ht,OSR,en_plots):

    symbol_data_iq_osr= sts_upsample(symbol_data_iq,OSR)
    
    symbol_data_iq_filt= np.convolve(symbol_data_iq_osr,ht)

    symbol_data_iq_filt_clip= symbol_data_iq_filt[Ndel:-1-Ndel+1:OSR_symb]

    if (en_plots==1):
        plt.figure(2)
        plt.title('Constellation after pasing via RC filter: at DAC rate')
        plt.plot(symbol_data_iq.real,symbol_data_iq.imag,'go',ms=12,alpha=0.1)
        plt.plot(symbol_data_iq_filt.real,symbol_data_iq_filt.imag,'-m',alpha=0.4)
        plt.plot(symbol_data_iq_filt_clip.real,symbol_data_iq_filt_clip.imag,'ks',ms=10)
        
        zcirc= np.exp(1j*np.linspace(0,2*np.pi,100))
        plt.plot(zcirc.real,zcirc.imag,'-b',lw=2)
        plt.axis('equal')
        plt.axis([-1.5,1.5,-1.5,1.5]);
        plt.gca().set_aspect('equal', adjustable='box');
        plt.grid('on')
    
    return symbol_data_iq_filt,symbol_data_iq_filt_clip
    

def gen_qpsk_symbols(Nsym):
        
    symbol_data_int= np.random.randint(0,4,Nsym)    
    symbol_data_iq= np.exp(1j*(symbol_data_int*np.pi/2 + np.pi/4))
    
    return symbol_data_iq   

    
def sts_upsample(x,N):
    
    y= np.zeros((x.size,N)).astype('complex64')
    y[:,0]=x
    
    return y.flatten()    

    
def get_impulse_raised_cosine(T,beta,OSR,NC,en_plots):
#   T= Period of the symbol (1/symbol rate)
#   beta= roll-off factor (beta=0 is brickwall)

    fs= 1/T
    fo= OSR*fs
    NP= np.round(2*NC*T*fo+1).astype('int')

    ht= np.zeros(NP)
    
    t= np.linspace(-NC*T,NC*T,NP) 
       
    tn= t/T
    
    tx= T/(2*beta)
    
    for i in range(NP): 
        if (np.abs(t[i])==tx):
            ht[i]= np.pi/(4*T)*np.sinc(1/(2*beta))   
        else:
            ht[i]= np.sinc(tn[i])*np.cos(np.pi*beta*tn[i]) / (1-(2*beta*tn[i])**2)

    if (en_plots==1):        
        plt.figure(1)
        plt.title('Raise Cosine Impulse Response')
        plt.plot(t,ht)
        plt.grid('on')

    
    return t,ht

