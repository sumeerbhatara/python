# -*- coding: utf-8 -*-
"""
Created on Sun Oct  8 20:39:45 2017

@author: Apu
"""

import numpy as np
from pylibs import sts_antenna as sts_antenna

def eval_rcs_time_series(cfact,T,P,beta,Ei,uAntno,eta,Rs,Lrxall,Ltx,clight,Su,fs,NP,rcst_lin,OSR,vel,PSTX,PSRX,hsub,CTXSA,CRXSA,rmode):  

    Lrx= np.mean(Lrxall,axis=0)
        
    TP= NP/fs    
    C= np.vstack((np.mean(P[:,0][T],axis=1),np.mean(P[:,1][T],axis=1),np.mean(P[:,2][T],axis=1))).T
    Rrx= np.linalg.norm(Lrx-P,axis=1)
    Rtx= np.linalg.norm(Ltx-P,axis=1)
    
    Rtxc= np.linalg.norm(C-Ltx,axis=1)
    Rrxc= np.linalg.norm(Lrx-C,axis=1)
    
    ut= (C-Ltx)/Rtxc[:,None]
    ur= (Lrx-C)/Rrxc[:,None]
        
    M= np.array([[-1,0,1],[1,-1,0],[0,1,-1]])
    dx= np.dot(P[:,0][T],M)
    dy= np.dot(P[:,1][T],M)
    dz= np.dot(P[:,2][T],M)
    
    l1= np.vstack((dx[:,0],dy[:,0],dz[:,0])).T
    l2= np.vstack((dx[:,1],dy[:,1],dz[:,1])).T

    vec1= np.cross(l1,l2)*0.5
    Adelta= np.linalg.norm(vec1,axis=1)
    nvec= vec1/Adelta[:,None]
    costh= -np.sum(nvec*ut,axis=1)    
    vfun=(np.sign(costh)+1)/2
    uvec= np.cross(nvec,ut)/np.linalg.norm(np.cross(nvec,ut),axis=1)[:,None]
    pvec= np.cross(ut,uvec)/np.linalg.norm(np.cross(ut,uvec),axis=1)[:,None]
            
    Ei_p= np.dot(pvec,Ei)
    Ei_u= np.dot(uvec,Ei)    
    Gp= -eta*costh/(2*Rs+eta*costh)
    Gu= -eta/(2*Rs*costh+eta)    
    Jp= (2*Ei_p/eta)*Gp
    Ju= (2*Ei_u*costh/eta)*Gu    
    
    B= -beta*(Rrx+Rtx)[T]   
    Ap= Jp[:,None]*(1/(Rrx*Rtx))[T]
    Au= Ju[:,None]*(1/(Rrx*Rtx))[T]
    
    Icp= comp_pofacet(Ap,B,Adelta)
    Icu= comp_pofacet(Au,B,Adelta)
    
    Es_tot= (Icp*vfun)[:,None]*pvec + (Icu*vfun)[:,None]*uvec
    Es_rad= cfact*np.cross(ur,np.cross(ur,Es_tot))
    Es_rcs= np.sum(Es_rad*Rtx[T],axis=0)
    
#   Threshold the time series calculation for triangles > rcs_threshold:
#   Switched to linear thresholding from log (18/01/2017)    
        
    Es_mag= np.linalg.norm(Es_rad,axis=1)**2
    
    Es_thr= np.amax(Es_mag)*rcst_lin    
    finx= np.where(Es_mag>Es_thr)[0]      

#   Application of element and sub-array patterns - magnitude response only at this point:

    if (rmode==0):
        Es_fm=0
        bcof=0
        Esf= Es_rad[finx]; vfilt= np.abs(np.dot(Esf,Ei))
    elif (rmode==1):
        EP_tx= sts_antenna.comp_mspatch_EP(+ut[finx],uAntno,PSTX,beta,hsub)
        EP_rx= sts_antenna.comp_mspatch_EP(-ur[finx],uAntno,PSRX,beta,hsub)
        SA_tx= sts_antenna.comp_mspatch_SA(+ut[finx],CTXSA,beta)
        SA_rx= sts_antenna.comp_mspatch_SA(-ur[finx],CRXSA,beta)
        CEPSA= EP_tx*EP_rx*SA_tx*SA_rx                   
        Esf= Es_rad[finx]*CEPSA[:,None] 
        Ecopol= np.dot(Esf,Ei)        
        vfilt= np.abs(Ecopol)
        TD= (Rtxc[finx]+Rrxc[finx])/clight
            
#   Extra computatios for computing all RX sensors:

        Ldelta= Lrxall-Lrx
        Ldissq= np.sum(Ldelta*Ldelta,axis=1) 
        dS= beta*(np.dot(ur[finx,:],Ldelta.T)-Ldissq[None,:]/(3.5*Rrxc[finx][:,None]))
        Es_fm,bcof= eval_fast_time_fmcw_beta(TD,TP,NP,Su,fs,OSR,dS,Ecopol)
            
    return Es_rcs, Es_fm, vfilt, T[finx], bcof


def comp_pofacet(P,Q,Adelta):
    M= np.array([[1,0,0,-1],[0,1,0,1],[-1,-1,1,0]])
    A= np.dot(P,M)
    B= np.dot(Q,M)
    
    Cp= A[:,0]; Cq= A[:,1]; Co= A[:,2]; Cqp= A[:,3];
    Dp= B[:,0]; Dq= B[:,1]; Do= B[:,2]; Dqp= B[:,3];
    F1= (1j/(Dp*Dq))*(Cp/Dp+Cq/Dq);
    F2= (1j/(Dq*Dqp))*(-Cqp/Dqp-Cq/Dq);
    g1= np.exp(1j*Dp)*((Cp+Co)/(Dp*Dqp)+F1-F2);
    g2= np.exp(1j*Dq)*((Cq+Co)/(Dq*Dqp)-F2);
    Ic= (2*Adelta*np.exp(1j*Do))*(g1-g2-(Co/(Dp*Dq))-F1);
    return Ic


def eval_fast_time_fmcw_beta(TD,TP,NP,Su,fs,OSR,dS,Ef):
    import pyfftw
    
    N= NP*OSR
    Nrx= dS.shape[1]
    
    bcof= pyfftw.empty_aligned((N,Nrx), dtype='complex64')
    dout= pyfftw.empty_aligned((N,Nrx), dtype='complex64')
    fft_obj_ts= pyfftw.FFTW(bcof,dout,axes=(0,),direction='FFTW_BACKWARD')

    dF= fs/N; Fval= TD*Su; Fvaln= Fval/dF
            
    iFmin= np.floor(np.amin(Fvaln)).astype('int'); iFmax= np.ceil(np.amax(Fvaln)).astype('int')
    bins= np.arange(iFmin,iFmax+1,1)+0.5
    
    Nbin= bins.size; Fdis= np.digitize(Fvaln,bins)
    ferr= Fvaln-(bins[Fdis]-0.5)
    
    pmod= 2*np.pi*(ferr*dF*TP-Fval*TD/2)
    bcol= Ef[:,None]*np.exp(1j*(pmod[:,None]-dS))
    
    Ndis= Fdis.size
    inxoffset= int(bins[0]-0.5)
    binedlist= [[] for i in range(Nbin)]
    bcof= np.zeros((N,dS.shape[1]),dtype='complex64')    
    for i in range(Ndis): binedlist[Fdis[i]].append(i)

    Amat= np.zeros((Nbin,Ndis),dtype='int')
    
    for i in range(Nbin):
        p=binedlist[i]
        Amat[i,p]= 1

#    print(Amat.shape,bcol.shape)    
    
    bcof[inxoffset:inxoffset+Nbin,:]=np.dot(Amat,bcol)
            
    dout= N*fft_obj_ts(bcof)[0:NP,:]
    
    return dout.T,bcof

