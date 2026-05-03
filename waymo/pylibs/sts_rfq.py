# -*- coding: utf-8 -*-
"""
Created on Tue Aug 14 11:15:55 2018

@author: Apu
"""
import numpy as np
from pylibs import sts_antenna
from scipy import signal
from scipy import interpolate

def comp_coverage(Xmax,Zmin,Zmax,dXZ,Nrx,CTXSA,CRXSA,LTXMA,LRXMA,lamo,inxL,inxR,inxTXel,inxRXel,hele,FEtdBm,Ltot,RCSref,Nrampaz,Nrampel,angtxabf):

    beta= 2*np.pi/lamo
    
###################################################
#   generate poit grid
###################################################
        
    Xlim= np.array([-Xmax,Xmax])
    Zlim= np.array([Zmin,Zmax])
    
    Xaz= np.arange(Xlim[0],Xlim[1]+dXZ,dXZ)
    Zaz= np.arange(Zlim[0],Zlim[1]+dXZ,dXZ)
    
    Mx,Mz=np.meshgrid(Xaz,Zaz)
    
    N= Mx.size
    Nx= Xaz.size
    Nz= Zaz.size

###################################################
#   generate point grid
###################################################
    
    Lact= np.vstack((Mx.flatten(),np.zeros(N),Mz.flatten())).T # used for elevation
    Lran= np.vstack((Mx.flatten(),np.ones(N)*hele,Mz.flatten())).T # used for azimuth beam-forming

###################################################
#   generate txabf scan directions
###################################################
    
    angx= np.deg2rad(angtxabf)
    Ltxabf= np.vstack((np.sin(angx),np.sin(angx)*0,np.cos(angx))).T
    Nangtxabf= angtxabf.size

###################################################
#   generate point grid
###################################################
    
    R= np.linalg.norm(Lran,axis=1)
    Lref= Lran/R[:,None]

    Ract= np.linalg.norm(Lact,axis=1)
    Lacn= Lact/Ract[:,None]
        
###################################################
#   element pattern
###################################################
    
    unep= np.array([0,0,1])    
    f= sts_antenna.prepare_EP_interp()        
    EP_TX= sts_antenna.comp_mspatch_EP_emprical(f,Lref,unep)
    EP_RX= sts_antenna.comp_mspatch_EP_emprical(f,Lref,unep)

###################################################
#   sub-array pattern
###################################################
    
    wtxsa= np.ones(CTXSA.shape[0])
    wrxsa= np.ones(CRXSA.shape[0])
    
    Pat_sa_rx= sts_antenna.comp_array_pattern_sa_dbf(Lref,unep,CRXSA*lamo,wrxsa,beta)
    Pat_sa_tx= sts_antenna.comp_array_pattern_sa_dbf(Lref,unep,CTXSA*lamo,wtxsa,beta)

###################################################
#   main RX array pattern
###################################################

    wrxma= np.ones(2*Nrx)    

    TXshift= np.mean(LTXMA[inxR,:],axis=0)-np.mean(LTXMA[inxL,:],axis=0)

    LRXMA_LR= np.vstack((LRXMA,LRXMA+TXshift))
    
    Pat_ma_rx= sts_antenna.comp_array_pattern_scan(Lacn,Lacn,LRXMA_LR*lamo,wrxma,beta)

###################################################
#   Combine all patterns except TX ABF
###################################################
    
    Pat_except_txbf= np.abs(Pat_ma_rx)*EP_TX*EP_RX*Pat_sa_tx*Pat_sa_rx

###################################################
#   TX ABF
###################################################
    
    wtxabf4= np.ones(inxL.size)
    Pat_abf_tx_lrr= sts_antenna.comp_array_pattern_sa_abf_scan(Lacn,Ltxabf,LTXMA[inxL,:]*lamo,wtxabf4,beta)

###################################################
#   Signal Level Computation - Azimuth
###################################################
    
    Sig_srr_az= 20*np.log10(Pat_except_txbf)-10*np.log10(Ract**4)+FEtdBm+RCSref+10*np.log10(Nrampaz)
    Sig_srr_abf_az= Sig_srr_az[None,:]+20*np.log10(np.abs(Pat_abf_tx_lrr))

###################################################
#   SNR Computation 
###################################################
    
    SNRaz= Sig_srr_abf_az.reshape(-1,Nz,Nx)-Ltot

##############################################################################
# section added to checj the vertical measurement SNR
##############################################################################

###################################################
#   flattened RX+TX array pattern
###################################################

    #Ltx= 0.5*(LTXMA[inxTXel,:]+LTXMA[inxTXel+1,:])[::2,:]
    
    Ltx= LTXMA[inxTXel,:]
        
    Lrxflat= sts_antenna.flatten_rx_on_tx(LRXMA[inxRXel,:],Ltx)

    wrxma= np.ones(Lrxflat.shape[0])    
         
    Pat_ma_flat= sts_antenna.comp_array_pattern_scan(Lacn,Lacn,Lrxflat*lamo,wrxma,beta)

###################################################
#   Combine all patterns except elevation
###################################################
    
    Pat_except_txbf= np.abs(Pat_ma_flat)*EP_TX*EP_RX*Pat_sa_tx*Pat_sa_rx

###################################################
#   TX ABF
###################################################
    
    #wtxabf4= np.ones(2)
    #Pat_abf_tx_lrr= sts_antenna.comp_array_pattern_sa_abf_scan(Lacn,Ltxabf,LTXMA[0:2,:]*lamo,wtxabf4,beta)

###################################################
#   Signal Level Computation - Azimuth
###################################################
    
    Sig_srr_el= 20*np.log10(Pat_except_txbf)-10*np.log10(Ract**4)+FEtdBm+RCSref+10*np.log10(Nrampel)
#    Sig_srr_abf_el= Sig_srr_el[None,:]+20*np.log10(np.abs(Pat_abf_tx_lrr))
    Sig_srr_abf_el= Sig_srr_el

###################################################
#   SNR Computation 
###################################################
    
    SNRel= Sig_srr_abf_el.reshape(-1,Nz,Nx)-Ltot

    return SNRaz,SNRel,Xaz,Zaz


def comp_coverage_with_aaf(Xmax,Zmin,Zmax,dXZ,Nrx,CTXSA,CRXSA,LTXMA,LRXMA,lamo,inxL,inxR,inxTXel,inxRXel,hele,FEtdBm,Lif,Ladc,RCSref,Nrampaz,Nrampel,angtxabf,faac,aaf_key):

    beta= 2*np.pi/lamo
    
###################################################
#   generate poit grid
###################################################
        
    Xlim= np.array([-Xmax,Xmax])
    Zlim= np.array([Zmin,Zmax])
    
    Xaz= np.arange(Xlim[0],Xlim[1]+dXZ,dXZ)
    Zaz= np.arange(Zlim[0],Zlim[1]+dXZ,dXZ)
    
    Mx,Mz=np.meshgrid(Xaz,Zaz)
    
    N= Mx.size
    Nx= Xaz.size
    Nz= Zaz.size

###################################################
#   generate point grid
###################################################
    
    Lact= np.vstack((Mx.flatten(),np.zeros(N),Mz.flatten())).T # used for elevation
    Lran= np.vstack((Mx.flatten(),np.ones(N)*hele,Mz.flatten())).T # used for azimuth beam-forming

###################################################
#   generate txabf scan directions
###################################################
    
    angx= np.deg2rad(angtxabf)
    Ltxabf= np.vstack((np.sin(angx),np.sin(angx)*0,np.cos(angx))).T
    Nangtxabf= angtxabf.size

###################################################
#   generate point grid
###################################################
    
    R= np.linalg.norm(Lran,axis=1)
    Lref= Lran/R[:,None]

    Ract= np.linalg.norm(Lact,axis=1)
    Lacn= Lact/Ract[:,None]
        
###################################################
#   element pattern
###################################################
    
    unep= np.array([0,0,1])    
    f= sts_antenna.prepare_EP_interp()        
    EP_TX= sts_antenna.comp_mspatch_EP_emprical(f,Lref,unep)
    EP_RX= sts_antenna.comp_mspatch_EP_emprical(f,Lref,unep)

###################################################
#   sub-array pattern
###################################################
    
    wtxsa= np.ones(CTXSA.shape[0])
    wrxsa= np.ones(CRXSA.shape[0])
    
    Pat_sa_rx= sts_antenna.comp_array_pattern_sa_dbf(Lref,unep,CRXSA*lamo,wrxsa,beta)
    Pat_sa_tx= sts_antenna.comp_array_pattern_sa_dbf(Lref,unep,CTXSA*lamo,wtxsa,beta)

###################################################
#   main RX array pattern
###################################################

    wrxma= np.ones(2*Nrx)    

    TXshift= np.mean(LTXMA[inxR,:],axis=0)-np.mean(LTXMA[inxL,:],axis=0)

    LRXMA_LR= np.vstack((LRXMA,LRXMA+TXshift))
    
    Pat_ma_rx= sts_antenna.comp_array_pattern_scan(Lacn,Lacn,LRXMA_LR*lamo,wrxma,beta)

###################################################
#   Combine all patterns except TX ABF
###################################################
    
    Pat_except_txbf= np.abs(Pat_ma_rx)*EP_TX*EP_RX*Pat_sa_tx*Pat_sa_rx

###################################################
#   TX ABF
###################################################
    
    wtxabf4= np.ones(inxL.size)
    Pat_abf_tx_lrr= sts_antenna.comp_array_pattern_sa_abf_scan(Lacn,Ltxabf,LTXMA[inxL,:]*lamo,wtxabf4,beta)

###################################################
#   Signal Level Computation - Azimuth
###################################################
    
    if (aaf_key==1):
        Sig_srr_az= 20*np.log10(Pat_except_txbf)-10*np.log10(Ract**4)+FEtdBm+RCSref+10*np.log10(Nrampaz)+20*np.log10(faac(Ract))
        Lifatten= Lif+20*np.log10(faac(Ract))
        Ltot= 10*np.log10(10**(Lifatten/10)+10**(Ladc/10))

    elif (aaf_key==0):
        Sig_srr_az= 20*np.log10(Pat_except_txbf)-10*np.log10(Ract**4)+FEtdBm+RCSref+10*np.log10(Nrampaz)
        #Lifatten= Lif+20*np.log10(faac(Ract))
        Ltot= 10*np.log10(10**(Lif/10)+10**(Ladc/10))
        
    Sig_srr_abf_az= Sig_srr_az[None,:]+20*np.log10(np.abs(Pat_abf_tx_lrr))

###################################################
#   SNR Computation 
###################################################
    if (aaf_key==1):    
        SNRaz= Sig_srr_abf_az.reshape(-1,Nz,Nx)-Ltot.reshape(Nz,Nx)[None,:,:]
    elif (aaf_key==0):
        SNRaz= Sig_srr_abf_az.reshape(-1,Nz,Nx)-Ltot

##############################################################################
# section added to checj the vertical measurement SNR
##############################################################################

###################################################
#   flattened RX+TX array pattern
###################################################

    #Ltx= 0.5*(LTXMA[inxTXel,:]+LTXMA[inxTXel+1,:])[::2,:]
    
    Ltx= LTXMA[inxTXel,:]
        
    Lrxflat= sts_antenna.flatten_rx_on_tx(LRXMA[inxRXel,:],Ltx)

    wrxma= np.ones(Lrxflat.shape[0])    
         
    Pat_ma_flat= sts_antenna.comp_array_pattern_scan(Lacn,Lacn,Lrxflat*lamo,wrxma,beta)

###################################################
#   Combine all patterns except elevation
###################################################
    
    Pat_except_txbf= np.abs(Pat_ma_flat)*EP_TX*EP_RX*Pat_sa_tx*Pat_sa_rx

###################################################
#   TX ABF
###################################################
    
    #wtxabf4= np.ones(2)
    #Pat_abf_tx_lrr= sts_antenna.comp_array_pattern_sa_abf_scan(Lacn,Ltxabf,LTXMA[0:2,:]*lamo,wtxabf4,beta)

###################################################
#   Signal Level Computation - Azimuth
###################################################
    if (aaf_key==1):    
        Sig_srr_el= 20*np.log10(Pat_except_txbf)-10*np.log10(Ract**4)+FEtdBm+RCSref+10*np.log10(Nrampel)+20*np.log10(faac(Ract))
        Lifatten= Lif+20*np.log10(faac(Ract))
        Ltot= 10*np.log10(10**(Lifatten/10)+10**(Ladc/10))
    elif (aaf_key==0):
        Sig_srr_el= 20*np.log10(Pat_except_txbf)-10*np.log10(Ract**4)+FEtdBm+RCSref+10*np.log10(Nrampel)
        #Lifatten= Lif+20*np.log10(faac(Ract))
        Ltot= 10*np.log10(10**(Lif/10)+10**(Ladc/10))

    Sig_srr_abf_el= Sig_srr_el

###################################################
#   SNR Computation 
###################################################

    if (aaf_key==1):    
        SNRel= Sig_srr_abf_el.reshape(-1,Nz,Nx)-Ltot.reshape(Nz,Nx)[None,:,:]
    elif (aaf_key==0):
        SNRel= Sig_srr_abf_el.reshape(-1,Nz,Nx)-Ltot
    
    return SNRaz,SNRel,Xaz,Zaz


def comp_azimuth_coverage_with_txabf(Xmax,Zmin,Zmax,dXZ,Nrx,CTXSA,CRXSA,LTXMA,LRXMA,lamo,inxL,inxR,hele,FEtdBm,Ltot,RCSref,Nramp,angtxabf):

    beta= 2*np.pi/lamo
    
###################################################
#   generate poit grid
###################################################
        
    Xlim= np.array([-Xmax,Xmax])
    Zlim= np.array([Zmin,Zmax])
    
    Xaz= np.arange(Xlim[0],Xlim[1]+dXZ,dXZ)
    Zaz= np.arange(Zlim[0],Zlim[1]+dXZ,dXZ)
    
    Mx,Mz=np.meshgrid(Xaz,Zaz)
    
    N= Mx.size
    Nx= Xaz.size
    Nz= Zaz.size

###################################################
#   generate point grid
###################################################
    
    Lact= np.vstack((Mx.flatten(),np.zeros(N),Mz.flatten())).T # used for elevation
    Lran= np.vstack((Mx.flatten(),np.ones(N)*hele,Mz.flatten())).T # used for azimuth beam-forming

###################################################
#   generate txabf scan directions
###################################################
    
    angx= np.deg2rad(angtxabf)
    Ltxabf= np.vstack((np.sin(angx),np.sin(angx)*0,np.cos(angx))).T
    Nangtxabf= angtxabf.size

###################################################
#   generate point grid
###################################################
    
    R= np.linalg.norm(Lran,axis=1)
    Lref= Lran/R[:,None]

    Ract= np.linalg.norm(Lact,axis=1)
    Lacn= Lact/Ract[:,None]
        
###################################################
#   element pattern
###################################################
    
    unep= np.array([0,0,1])    
    f= sts_antenna.prepare_EP_interp()        
    EP_TX= sts_antenna.comp_mspatch_EP_emprical(f,Lref,unep)
    EP_RX= sts_antenna.comp_mspatch_EP_emprical(f,Lref,unep)

###################################################
#   sub-array pattern
###################################################
    
    wtxsa= np.ones(CTXSA.shape[0])
    wrxsa= np.ones(CRXSA.shape[0])
    
    Pat_sa_rx= sts_antenna.comp_array_pattern_sa_dbf(Lref,unep,CRXSA*lamo,wrxsa,beta)
    Pat_sa_tx= sts_antenna.comp_array_pattern_sa_dbf(Lref,unep,CTXSA*lamo,wtxsa,beta)

###################################################
#   main RX array pattern
###################################################

    wrxma= np.ones(2*Nrx)    

    TXshift= np.mean(LTXMA[inxR,:],axis=0)-np.mean(LTXMA[inxL,:],axis=0)

    LRXMA_LR= np.vstack((LRXMA,LRXMA+TXshift))
    
    Pat_ma_rx= sts_antenna.comp_array_pattern_scan(Lacn,Lacn,LRXMA_LR*lamo,wrxma,beta)

###################################################
#   Combine all patterns except TX ABF
###################################################
    
    Pat_except_txbf= np.abs(Pat_ma_rx)*EP_TX*EP_RX*Pat_sa_tx*Pat_sa_rx

###################################################
#   TX ABF
###################################################
    
    wtxabf4= np.ones(inxL.size)
    Pat_abf_tx_lrr= sts_antenna.comp_array_pattern_sa_abf_scan(Lacn,Ltxabf,LTXMA[inxL,:]*lamo,wtxabf4,beta)

###################################################
#   Signal Level Computation
###################################################
    
    Sig_srr_az= 20*np.log10(Pat_except_txbf)-10*np.log10(Ract**4)+FEtdBm+RCSref+10*np.log10(Nramp)
    Sig_srr_abf_az= Sig_srr_az[None,:]+20*np.log10(np.abs(Pat_abf_tx_lrr))

###################################################
#   SNR Computation 
###################################################
    
    SNR= Sig_srr_abf_az.reshape(-1,Nz,Nx)-Ltot

    return SNR,Xaz,Zaz


def visualize_snr_txabd_scan_beta(caseheader,Xmax,Zmax,SNR,Xaz,Zaz,clevels,FOVlines,Rangelines,platform_key,pno):
    
    import matplotlib.pyplot as plt    
    from matplotlib import cm    
    import matplotlib as mpl

    label_size = 8
    mpl.rcParams['xtick.labelsize'] = label_size 
    mpl.rcParams['ytick.labelsize'] = label_size 

    RCsdict={}
    RCsdict['rcs']= np.array([-15,-10,-7,5,10,20])[::-1]
    RCsdict['obj']= ['vso','child','adult','motorscyle','car','truck'][::-1]
    RCSref= 'car'
    SNRref= 20
    loci=RCsdict['obj'].index(RCSref)
    clevels= -(RCsdict['rcs']-RCsdict['rcs'][loci])+SNRref
        
    Nhel= len(caseheader)

    x= np.linspace(-Xmax,+Xmax,101)
    
    plt.figure(pno)    
    FOVr= np.deg2rad(FOVlines)
    Zlim= Xmax/np.tan(FOVr)

    for i in range(Nhel):
        plt.subplot(1,Nhel,i+1)
        plt.title(caseheader[i],fontsize=8)
        CS = plt.contour(Xaz,Zaz,SNR[i,:,:],clevels,linewidths=2,cmap=cm.jet)    

        fmt = {}
        strs = ['alpha','beta','c','d','e','f','g','h','i','j']
        for l, s in zip(CS.levels, strs):
            fmt[l] = s
        
        plt.clabel(CS,CS.levels,inline=True,fmt=fmt,fontsize=9,colors='m')


        plt.clabel(CS, inline=1, fmt = '%4.1f', fontsize=9,colors='m')

        k=0

        for z in Zlim: # FOV lines
            plt.plot([0,+Xmax], [0,z],color='y',lw=2,alpha=0.3)
            plt.plot([0,-Xmax], [0,z],color='y',lw=2,alpha=0.3)
            plt.text(+Xmax-8,z,'FOV='+str(FOVlines[k]), fontsize=7)
            k+=1        

        k=0

        for R in Rangelines: # Range lines
            z= np.sqrt(R**2-x**2)
            plt.plot(x,z,color='y',lw=2,alpha=0.3)
            plt.text(-Xmax,z[0],'Range='+str(Rangelines[k]), fontsize=7)
            k+=1        

        plt.axis('equal')
        plt.gca().set_aspect('equal', adjustable='box')
        plt.axis([-Xmax,+Xmax,0,Zmax])
        plt.xlabel('Azimuth (X): meter',fontsize=8)
        plt.ylabel('Range (Z): meter',fontsize=8)
        plt.grid(True)


def visualize_snr_master_beta(caseheader,Xmax,Zmax,SNR,Xaz,Zaz,clevels,FOVlines,Rangelines,pno,plotflag):
    
    import matplotlib.pyplot as plt    
    from matplotlib import cm    
    import matplotlib as mpl

    label_size = 12
    mpl.rcParams['xtick.labelsize'] = label_size 
    mpl.rcParams['ytick.labelsize'] = label_size 

#    RCsdict={}
#    RCsdict['rcs']= np.array([-10,-7,5,10,20])[::-1]
#    RCsdict['obj']= ['child','adult','mcyle','car','truck'][::-1]
#    RCSref= 'car'
#    SNRref= 20
#    loci=RCsdict['obj'].index(RCSref)
#    clevels= -(RCsdict['rcs']-RCsdict['rcs'][loci])+SNRref
        
    Ncase= SNR.shape[0]

    x= np.linspace(-Xmax,+Xmax,101)
    
    plt.figure(pno)    

    FOVr= np.deg2rad(FOVlines)
    Zlim= Xmax/np.tan(FOVr)

    contall=[]
    
    if (plotflag=='J'):
        pNcase=1
        pshift=0
        caseheader= ['Joined']*Ncase
    else:
        pNcase=Ncase
        pshift=1
        
    for i in range(Ncase):
        plt.subplot(1,pNcase,i*pshift+1)
        plt.title(caseheader[i],fontsize=12)
        CS = plt.contour(Zaz,Xaz,SNR[i,:,:].T,[clevels[i]],linewidths=3,cmap=cm.jet,alpha=1)
        contall.append(CS.allsegs[0])

        plt.clabel(CS, inline=1, fmt = '%4.1f', fontsize=12,colors='m')

        for j in range(Zlim.size): # FOV lines
            z= Zlim[j]                
            plt.plot([0,z],[0,+Xmax],color='m',lw=1,alpha=0.2)
            plt.plot([0,z],[0,-Xmax],color='m',lw=1,alpha=0.2)

            if (z<Zmax):
                plt.text(z-10,+Xmax-5,'FOV='+str(FOVlines[j]), fontsize=12)
            else:
                plt.text(Zmax-10,Zmax*np.tan(FOVr[j])-5,'FOV='+str(FOVlines[j]), fontsize=12)
                
        for j in range(Rangelines.size): # Range lines
            R= Rangelines[j]
            z= np.sqrt(R**2-x**2)
            plt.plot(z,x,color='c',lw=1,alpha=0.2)
            plt.text(z[0]-10,-Xmax,'Range='+str(Rangelines[j]), fontsize=12)

        #plt.axis('equal')
        plt.gca().set_aspect('equal', adjustable='box')
        plt.axis([0,Zmax,-Xmax,+Xmax])
        plt.ylabel('Azimuth (X): meter',fontsize=12)
        plt.xlabel('Range (Z): meter',fontsize=12)
        plt.grid(True)

    plt.savefig('clarion_Car.png',dpi=300)

    return contall        