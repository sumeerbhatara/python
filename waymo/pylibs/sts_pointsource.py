# -*- coding: utf-8 -*-
"""
Created on Wed Dec 20 09:27:27 2017

@author: Apu
"""

import numpy as np
from pylibs import sts_antenna as sts_antenna

def gen_random_resolution_target(R,RRes,angx):

    thetax= np.deg2rad(angx)

    loc= np.zeros((4,3))
    Rneighbor= (R+2*RRes)*np.sqrt(1+np.tan(thetax)**2)
    
    loc[0]= np.array([0,0.8,R+5*RRes])
    loc[1]= np.array([0,0.8,R-5*RRes])
    loc[2]= np.array([+Rneighbor*np.sin(thetax),0.8,Rneighbor*np.cos(thetax)])
    loc[3]= np.array([-Rneighbor*np.sin(thetax),0.8,Rneighbor*np.cos(thetax)])

    return loc

def gen_total_signal(fpath,folder_list,iframe,irandx,RCSms):
    
    fname_full= fpath+folder_list[0]+'\\Radar_Data_'+str(iframe)+'_S.npy'
    noise_full= fpath+folder_list[0]+'\\Radar_Data_'+str(irandx)+'_N.npy'
    
    signalx= np.load(fname_full)
    noisex= np.load(noise_full)
    
    IFframe_w_DC= signalx*np.sqrt(RCSms)+noisex
    IFframe_int= np.round(IFframe_w_DC.real).astype('int')+1j*np.round(IFframe_w_DC.imag).astype('int') 

    return IFframe_int


def generate_dc_baseline_beta(Nsam,Nsen):    

    zlim= 1024
    
    x= np.arange(Nsam)
    
    count=0
    
    zery = np.zeros((Nsen,3))
    zbas = np.zeros((Nsen,Nsam))
    
    
    while (count<Nsen):
        zerx=np.random.randint(-Nsam/2,1.5*Nsam,3)+1e-3
        f= (1-x/zerx[0])*(1-x/zerx[1])*(1-x/zerx[2])*400
        zmax= np.amax(np.abs(f))        
        
        if (zmax < zlim ):
            zery[count,:]= zerx
            zbas[count,:]= f
            
            #print(count)
            count +=1
        else:
            continue

    return zery,zbas
    
def generate_dc_baseline(Nsam):    

    Nsen= 256
    zlim= 1024
    
    x= np.arange(Nsam)
    
    count=0
    
    zery = np.zeros((Nsen,3))
    zbas = np.zeros((Nsen,Nsam))
    
    
    while (count<Nsen):
        zerx=np.random.randint(-Nsam/2,1.5*Nsam,3)+1e-3
        f= (1-x/zerx[0])*(1-x/zerx[1])*(1-x/zerx[2])*400
        zmax= np.amax(np.abs(f))        
        
        if (zmax < zlim ):
            zery[count,:]= zerx
            zbas[count,:]= f
            
            #print(count)
            count +=1
        else:
            continue

    return zery,zbas


def create_routing_delay_table():

    basedel1= 0.5e-9
    basedel2= 0.4e-9
    basedel3= 0.55e-9
    basedel4= 0.59e-9
    
    lodel= np.array([basedel1,basedel2,basedel3,basedel4])
    
    dLO= np.repeat(np.cumsum(lodel),4)[::-1]
    dTX= np.append(dLO[0:8],dLO[8:][::-1])
    
    TpL= dTX[:,None]+dLO[None,:]
    TmL= dTX[:,None]+dLO[None,:]

    return TpL,TmL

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


def comp_distance_matrix_beta(Ltx,Lrx,Lob,c):

    Ntx= Ltx.shape[0]
    Nrx= Lrx.shape[0]
    
    txdm= -Ltx[None,:,:]+Lob[:,None,:]
    rxdm= -Lrx[None,:,:]+Lob[:,None,:]
        
    dtx= np.linalg.norm(txdm,axis=2)
    drx= np.linalg.norm(rxdm,axis=2)
    
    dall= (dtx[:,:,None]+drx[:,None,:])/c
    
#    print(dtx,drx)
    
    Td= dall.reshape(-1,Ntx*Nrx)
    
    return Td


def dump_ground_truth(Ref_Obj,Nframes,Tframe,Ant_Data,Sce_Data,ground_truth_file_name):

    Nobjects= Sce_Data['RCSdBsm'].size
    
    for j in range(Nframes):        
        tslow= j*Tframe
        Ant_Loc= Ant_Data['Veloci']*tslow+Ant_Data['t0Loca']
        gt_pc= np.zeros((0,3))
        for iobj in range(Nobjects):
            Lob= Sce_Data['t0Loca'][iobj]+Sce_Data['Veloci'][iobj]*tslow
            gt_loc= Lob-Ant_Loc
            gt_points= gt_loc+Ref_Obj
            gt_pc= np.vstack((gt_pc,gt_points))
        np.save(ground_truth_file_name+str(j)+'.npy',gt_pc)
            
    return


def gen_data_beta(Nframes,Nseq,Nsen,Npfast,FEn,Tchirp_accum,Tframe,Ant_Data,Mx,LRXMA,LTXMA,CRXSA,CTXSA,RXseq,TXseq,Sce_Data,beta,fsfast,OSR_pn,pflicker,Su,fc,FEt,tfast,radar_data_file_name,cal_mat,run_mode):

    f= sts_antenna.prepare_EP_interp()
    un= np.array([0,0,1])

    #   with DC offset & bin shift effects
    
#    TpL,TmL= create_routing_delay_table()
    
    c= 3e8    
    Nobjects= Sce_Data['RCSdBsm'].size
    
    IFframe_ADC= np.zeros((Nframes,Nseq*Nsen,Npfast),dtype='complex64')
    IFframe= np.zeros((Nseq,Nsen,Npfast),dtype='complex64')

    for j in range(Nframes):
        print('Frame ',j,' of ',Nframes,' completed')
        pos_off= np.random.randn(3)*np.array([1,1,0])/100

        zery,zbasI= generate_dc_baseline_beta(Npfast,Nseq*Nsen)
        zery,zbasQ= generate_dc_baseline_beta(Npfast,Nseq*Nsen)
        zbasC= zbasI+1j*zbasQ         
        
        vt_noise= (np.random.randn(Nseq,Nsen,Npfast)+1j*np.random.randn(Nseq,Nsen,Npfast)).astype('complex64')
        IFn= vt_noise*FEn
        for i in range(Nseq):
            Drx= Ant_Data['rxdel'][RXseq[i]]
            Dtx= Ant_Data['txdel'][TXseq[i]]
            
            tslow= Tchirp_accum[i]+j*Tframe
            Ant_Loc= Ant_Data['Veloci']*tslow+Ant_Data['t0Loca']
            LTXMAd=  np.dot(LTXMA[TXseq[i],:],Mx)+Ant_Loc
            LRXMAd=  np.dot(LRXMA[RXseq[i,:],:],Mx)+Ant_Loc
            LTXMAd= np.reshape(LTXMAd,(1,3))
        
            IFt= np.zeros((Nsen,Npfast),dtype='complex64')
            
            for iobj in range(Nobjects):
                
                if (run_mode=='motion'):
                    Lob= Sce_Data['t0Loca'][iobj]+Sce_Data['Veloci'][iobj]*tslow
                elif (run_mode=='cal'):
                    Lob= Sce_Data['t0Loca'][iobj]+Sce_Data['Veloci'][iobj]*tslow*0+pos_off
                elif (run_mode=='montecarlo'):
                    Lob= Sce_Data['t0Loca'][iobj]+Sce_Data['Veloci'][iobj]*tslow*0
                        
                if (Lob[2]>(Ant_Loc[2]+0.1)):
                    
                    xvec= Lob-Ant_Loc
                    uvec= xvec/np.linalg.norm(xvec)
                    SA_TX= sts_antenna.comp_mspatch_SA(uvec.reshape(1,3),CTXSA*(2*np.pi)/beta,beta)
                    SA_RX= sts_antenna.comp_mspatch_SA(uvec.reshape(1,3),CRXSA*(2*np.pi)/beta,beta)
                    EP= sts_antenna.comp_mspatch_EP_emprical(f,uvec.reshape(1,3),un)
                    #EP= sts_antenna.comp_mspatch_EP_simple(uvec.reshape(1,3),un)
                    
                    Td,dx= comp_distance_matrix(LTXMAd,LRXMAd,Lob,c)                    
                    pn_shift_inx= np.round(fsfast*OSR_pn*np.mean(Td)).astype('int')
                    
                    Tdsig= Td+Dtx-Drx
                    Tdrvf= Td+Dtx+Drx
                    
            
                    #pntf= pflicker[j,i,:]
            
                    #phid= pntf[pn_shift_inx::OSR_pn][0:Npfast]
                    #phio= pntf[0::OSR_pn][0:Npfast]
                    #phdx= phio-phid
                    phdx=0
                    phas= 2*np.pi*(fc*Tdsig[:,None] + Su*np.outer(Tdsig,tfast)- 0.5*Su*Tdsig[:,None]*Tdrvf[:,None] + phdx*0)
                    IFt= IFt + np.sqrt(Sce_Data['RCSsqrm'][iobj]) * np.exp(1j*phas)/((dx[:,None]/2)**2)*FEt*(EP*EP*SA_TX*SA_RX)
            
            IFframe[i,:,:]= IFt+IFn[i,:,:]
            #print(IFt.shape,IFn.shape,IFframe.shape,zbasC.shape,cal_mat.shape)
        IFframe_w_DC= (IFframe.reshape(Nseq*Nsen,-1)+zbasC)/cal_mat[:,None]            
        IFframe_int= np.round(IFframe_w_DC.real).astype('int')+1j*np.round(IFframe_w_DC.imag).astype('int')            
        IFframe_ADC[j,:,:]= IFframe_int    
        np.save(radar_data_file_name+str(j)+'.npy',IFframe_int)
        
    return IFframe_ADC    


def gen_data_beta_cal(Nframes,Nseq,Nsen,Npfast,FEn,Tchirp_accum,Tframe,Ant_Data,Mx,LRXMA,LTXMA,CRXSA,CTXSA,RXseq,TXseq,Sce_Data,beta,fsfast,OSR_pn,pflicker,Su,fc,FEt,tfast,radar_data_file_name,cal_mat):

    f= sts_antenna.prepare_EP_interp()
    un= np.array([0,0,1])

    #   with DC offset & bin shift effects
    
#    TpL,TmL= create_routing_delay_table()
    
    c= 3e8    
    Nobjects= Sce_Data['RCSdBsm'].size
    
    IFframe_ADC= np.zeros((Nframes,Nseq*Nsen,Npfast),dtype='complex64')
    IFframe= np.zeros((Nseq,Nsen,Npfast),dtype='complex64')

    for j in range(Nframes):
        print('Frame ',j,' of ',Nframes,' completed')
        pos_off= np.random.randn(3)*np.array([1,1,0])/100

        zery,zbasI= generate_dc_baseline_beta(Npfast,Nseq*Nsen)
        zery,zbasQ= generate_dc_baseline_beta(Npfast,Nseq*Nsen)
        zbasC= zbasI+1j*zbasQ         
        
        vt_noise= (np.random.randn(Nseq,Nsen,Npfast)+1j*np.random.randn(Nseq,Nsen,Npfast)).astype('complex64')
        IFn= vt_noise*FEn
        for i in range(Nseq):
            Drx= Ant_Data['rxdel'][RXseq[i]]
            Dtx= Ant_Data['txdel'][TXseq[i]]
            
            tslow= Tchirp_accum[i]+j*Tframe
            Ant_Loc= Ant_Data['Veloci']*tslow+Ant_Data['t0Loca']
            LTXMAd=  np.dot(LTXMA[TXseq[i],:],Mx)+Ant_Loc
            LRXMAd=  np.dot(LRXMA[RXseq[i,:],:],Mx)+Ant_Loc
            LTXMAd= np.reshape(LTXMAd,(1,3))
        
            IFt= np.zeros((Nsen,Npfast),dtype='complex64')
            
            for iobj in range(Nobjects):
    
                Lob= Sce_Data['t0Loca'][iobj]+pos_off+Sce_Data['Veloci'][iobj]*tslow
                if (Lob[2]>(Ant_Loc[2]+0.1)):
                    
                    xvec= Lob-Ant_Loc
                    uvec= xvec/np.linalg.norm(xvec)
                    SA_TX= sts_antenna.comp_mspatch_SA(uvec.reshape(1,3),CTXSA*(2*np.pi)/beta,beta)
                    SA_RX= sts_antenna.comp_mspatch_SA(uvec.reshape(1,3),CRXSA*(2*np.pi)/beta,beta)
                    EP= sts_antenna.comp_mspatch_EP_emprical(f,uvec.reshape(1,3),un)
                    #EP= sts_antenna.comp_mspatch_EP_simple(uvec.reshape(1,3),un)
                    
                    Td,dx= comp_distance_matrix(LTXMAd,LRXMAd,Lob,c)                    
                    pn_shift_inx= np.round(fsfast*OSR_pn*np.mean(Td)).astype('int')
                    
                    Tdsig= Td+Dtx-Drx
                    Tdrvf= Td+Dtx+Drx
                    
            
                    #pntf= pflicker[j,i,:]
            
                    #phid= pntf[pn_shift_inx::OSR_pn][0:Npfast]
                    #phio= pntf[0::OSR_pn][0:Npfast]
                    #phdx= phio-phid
                    phdx=0
                    phas= 2*np.pi*(fc*Tdsig[:,None] + Su*np.outer(Tdsig,tfast)- 0.5*Su*Tdsig[:,None]*Tdrvf[:,None] + phdx*0)
                    IFt= IFt + np.sqrt(Sce_Data['RCSsqrm'][iobj]) * np.exp(1j*phas)/((dx[:,None]/2)**2)*FEt*(EP*EP*SA_TX*SA_RX)
            
            IFframe[i,:,:]= IFt+IFn[i,:,:]
            #print(IFt.shape,IFn.shape,IFframe.shape,zbasC.shape,cal_mat.shape)
        IFframe_w_DC= (IFframe.reshape(Nseq*Nsen,-1)+zbasC)/cal_mat[:,None]            
        IFframe_int= np.round(IFframe_w_DC.real).astype('int')+1j*np.round(IFframe_w_DC.imag).astype('int')            
        IFframe_ADC[j,:,:]= IFframe_int    
        np.save(radar_data_file_name+str(j)+'.npy',IFframe_int)
        
    return IFframe_ADC    


def gen_data_resolution_check(Nframes,Nseq,Nsen,Npfast,FEn,Tchirp_accum,Tframe,Ant_Data,Mx,LRXMA,LTXMA,CRXSA,CTXSA,RXseq,TXseq,Sce_Data,beta,fsfast,OSR_pn,pflicker,Su,fc,FEt,tfast,radar_data_file_name,cal_mat):

    R=50
    RRes= 0.1
    angx= 0.5
    
    loc= gen_random_resolution_target(R,RRes,angx)
    fixed_target= np.array([0,0.8,R])
    
    f= sts_antenna.prepare_EP_interp()
    un= np.array([0,0,1])

    #   with DC offset & bin shift effects
    
#    TpL,TmL= create_routing_delay_table()
    
    c= 3e8    
    Nobjects= Sce_Data['RCSdBsm'].size
    
    IFframe_ADC= np.zeros((Nframes,Nseq*Nsen,Npfast),dtype='complex64')
    IFframe= np.zeros((Nseq,Nsen,Npfast),dtype='complex64')

    for j in range(Nframes):
        print(j)
        sel_inx= np.random.randint(0,4)
        Sce_Data_loc= np.vstack((loc[sel_inx,:],fixed_target))
        Sce_Data_vel= np.array([[0,0,20],[0,0,20.1]])

        zery,zbasI= generate_dc_baseline(Npfast)
        zery,zbasQ= generate_dc_baseline(Npfast)
        zbasC= zbasI+1j*zbasQ         
        
        vt_noise= (np.random.randn(Nseq,Nsen,Npfast)+1j*np.random.randn(Nseq,Nsen,Npfast)).astype('complex64')
        IFn= vt_noise*FEn
        for i in range(Nseq):
            Drx= Ant_Data['rxdel'][RXseq[i]]*0
            Dtx= Ant_Data['txdel'][TXseq[i]]*0
            
            tslow= Tchirp_accum[i]+j*Tframe*0
            Ant_Loc= Ant_Data['Veloci']*tslow+Ant_Data['t0Loca']
            LTXMAd=  np.dot(LTXMA[TXseq[i],:],Mx)+Ant_Loc
            LRXMAd=  np.dot(LRXMA[RXseq[i,:],:],Mx)+Ant_Loc
            LTXMAd= np.reshape(LTXMAd,(1,3))
        
            IFt= np.zeros((Nsen,Npfast),dtype='complex64')
            
            for iobj in range(Nobjects):
    
                Lob= Sce_Data_loc[iobj,:]+Sce_Data_vel[iobj,:]*tslow
                if (Lob[2]>(Ant_Loc[2]+1)):
                    
                    xvec= Lob-Ant_Loc
                    uvec= xvec/np.linalg.norm(xvec)
                    SA_TX= sts_antenna.comp_mspatch_SA(uvec.reshape(1,3),CTXSA*(2*np.pi)/beta,beta)
                    SA_RX= sts_antenna.comp_mspatch_SA(uvec.reshape(1,3),CRXSA*(2*np.pi)/beta,beta)
                    EP= sts_antenna.comp_mspatch_EP_emprical(f,uvec.reshape(1,3),un)
                    #EP= sts_antenna.comp_mspatch_EP_simple(uvec.reshape(1,3),un)
                    
                    Td,dx= comp_distance_matrix(LTXMAd,LRXMAd,Lob,c)                    
                    pn_shift_inx= np.round(fsfast*OSR_pn*np.mean(Td)).astype('int')
                    
                    Tdsig= Td+Dtx-Drx
                    Tdrvf= Td+Dtx+Drx
                    
            
                    #pntf= pflicker[j,i,:]
            
                    #phid= pntf[pn_shift_inx::OSR_pn][0:Npfast]
                    #phio= pntf[0::OSR_pn][0:Npfast]
                    #phdx= phio-phid
                    phdx=0
                    phas= 2*np.pi*(fc*Tdsig[:,None] + Su*np.outer(Tdsig,tfast)- 0.5*Su*Tdsig[:,None]*Tdrvf[:,None] + phdx*0)
                    IFt= IFt + np.sqrt(Sce_Data['RCSsqrm'][iobj]) * np.exp(1j*phas)/((dx[:,None]/2)**2)*FEt*(EP*EP*SA_TX*SA_RX)
            
            IFframe[i,:,:]= IFt+IFn[i,:,:]
        IFframe_w_DC= (IFframe.reshape(256,-1)+zbasC)/cal_mat[:,None]            
        IFframe_int= np.round(IFframe_w_DC.real).astype('int')+1j*np.round(IFframe_w_DC.imag).astype('int')            
        IFframe_ADC[j,:,:]= IFframe_int    
        np.save(radar_data_file_name+str(j)+'.npy',IFframe_int)
        
    return IFframe_ADC    



def gen_data_SNR_sweep(Nframes,Nseq,Nsen,Npfast,FEn,Tchirp_accum,Tframe,Ant_Data,Mx,LRXMA,LTXMA,CRXSA,CTXSA,RXseq,TXseq,Sce_Data,beta,fsfast,OSR_pn,pflicker,Su,fc,FEt,tfast,radar_data_file_name,cal_mat):

    f= sts_antenna.prepare_EP_interp()
    un= np.array([0,0,1])

    #   with DC offset & bin shift effects
    
#    TpL,TmL= create_routing_delay_table()
    
    c= 3e8    
    Nobjects= Sce_Data['RCSdBsm'].size
    
    IFframe_ADC= np.zeros((Nframes,Nseq*Nsen,Npfast),dtype='complex64')
    IFframe= np.zeros((Nseq,Nsen,Npfast),dtype='complex64')
    IFframn= np.zeros((Nseq,Nsen,Npfast),dtype='complex64')
    NFframn= np.zeros((Nseq,Nsen,Npfast),dtype='complex64')

    for j in range(Nframes):
        print(j)

        zery,zbasI= generate_dc_baseline(Npfast)
        zery,zbasQ= generate_dc_baseline(Npfast)
        zbasC= zbasI+1j*zbasQ         
        
        vt_noise= (np.random.randn(Nseq,Nsen,Npfast)+1j*np.random.randn(Nseq,Nsen,Npfast)).astype('complex64')
        IFn= vt_noise*FEn
        for i in range(Nseq):
            Drx= Ant_Data['rxdel'][RXseq[i]]*0
            Dtx= Ant_Data['txdel'][TXseq[i]]*0
            
            tslow= Tchirp_accum[i]+j*Tframe*0
            Ant_Loc= Ant_Data['Veloci']*tslow+Ant_Data['t0Loca']
            LTXMAd=  np.dot(LTXMA[TXseq[i],:],Mx)+Ant_Loc
            LRXMAd=  np.dot(LRXMA[RXseq[i,:],:],Mx)+Ant_Loc
            LTXMAd= np.reshape(LTXMAd,(1,3))
        
            IFt= np.zeros((Nsen,Npfast),dtype='complex64')
            
            for iobj in range(Nobjects):
    
                Lob= Sce_Data['t0Loca'][iobj]+Sce_Data['Veloci'][iobj]*tslow
                
                if (Lob[2]>(Ant_Loc[2]+1)):
                    
                    xvec= Lob-Ant_Loc
                    uvec= xvec/np.linalg.norm(xvec)
                    SA_TX= sts_antenna.comp_mspatch_SA(uvec.reshape(1,3),CTXSA*(2*np.pi)/beta,beta)
                    SA_RX= sts_antenna.comp_mspatch_SA(uvec.reshape(1,3),CRXSA*(2*np.pi)/beta,beta)
                    EP= sts_antenna.comp_mspatch_EP_emprical(f,uvec.reshape(1,3),un)
                    
                    Td,dx= comp_distance_matrix(LTXMAd,LRXMAd,Lob,c)                    
                    pn_shift_inx= np.round(fsfast*OSR_pn*np.mean(Td)).astype('int')
                    
                    Tdsig= Td+Dtx-Drx
                    Tdrvf= Td+Dtx+Drx
                    
            
                    #pntf= pflicker[j,i,:]
            
                    #phid= pntf[pn_shift_inx::OSR_pn][0:Npfast]
                    #phio= pntf[0::OSR_pn][0:Npfast]
                    #phdx= phio-phid
                    phdx=0
                    phas= 2*np.pi*(fc*Tdsig[:,None] + Su*np.outer(Tdsig,tfast)- 0.5*Su*Tdsig[:,None]*Tdrvf[:,None] + phdx*0)
                    IFt= IFt + np.sqrt(Sce_Data['RCSsqrm'][iobj]) * np.exp(1j*phas)/((dx[:,None]/2)**2)*FEt*(EP*EP*SA_TX*SA_RX)
            
            IFframe[i,:,:]= 1*IFt+1*IFn[i,:,:]
            IFframn[i,:,:]= 1*IFt+0*IFn[i,:,:]
            NFframn[i,:,:]= 0*IFt+1*IFn[i,:,:]
            

        IFframe_w_DC= (IFframe.reshape(256,-1)+zbasC)/cal_mat[:,None]
        IFframn_w_DC= (IFframn.reshape(256,-1)+zbasC)/cal_mat[:,None]
        NFframn_w_DC= (NFframn.reshape(256,-1)+zbasC)/cal_mat[:,None]
            
        IFframe_int= np.round(IFframe_w_DC.real).astype('int')+1j*np.round(IFframe_w_DC.imag).astype('int')            
        IFframe_ADC[j,:,:]= IFframe_int    
        np.save(radar_data_file_name+str(j)+'.npy',IFframe_int)
        np.save(radar_data_file_name+str(j)+'_S.npy',IFframn_w_DC)
        np.save(radar_data_file_name+str(j)+'_N.npy',NFframn_w_DC)

    return IFframe_ADC    


def gen_data_vel_sweep(Nframes,Nseq,Nsen,Npfast,FEn,Tchirp_accum,Tframe,Ant_Data,Mx,LRXMA,LTXMA,CRXSA,CTXSA,RXseq,TXseq,Sce_Data,beta,fsfast,OSR_pn,pflicker,Su,fc,FEt,tfast,radar_data_file_name,cal_mat):

    f= sts_antenna.prepare_EP_interp()
    un= np.array([0,0,1])

    #   with DC offset & bin shift effects
    
#    TpL,TmL= create_routing_delay_table()
    
    c= 3e8    
    Nobjects= Sce_Data['RCSdBsm'].size
    
    IFframe_ADC= np.zeros((Nframes,Nseq*Nsen,Npfast),dtype='complex64')
    IFframe= np.zeros((Nseq,Nsen,Npfast),dtype='complex64')
    IFframn= np.zeros((Nseq,Nsen,Npfast),dtype='complex64')
    NFframn= np.zeros((Nseq,Nsen,Npfast),dtype='complex64')

    Obj_Vel= np.linspace(-200,200,Nframes)/3.6

    for j in range(Nframes):
        print(j)

        zery,zbasI= generate_dc_baseline(Npfast)
        zery,zbasQ= generate_dc_baseline(Npfast)
        zbasC= zbasI+1j*zbasQ         
        
        vt_noise= (np.random.randn(Nseq,Nsen,Npfast)+1j*np.random.randn(Nseq,Nsen,Npfast)).astype('complex64')
        IFn= vt_noise*FEn
        for i in range(Nseq):
            Drx= Ant_Data['rxdel'][RXseq[i]]*0
            Dtx= Ant_Data['txdel'][TXseq[i]]*0
            
            tslow= Tchirp_accum[i]+j*Tframe*0
            Ant_Loc= Ant_Data['Veloci']*tslow+Ant_Data['t0Loca']
            LTXMAd=  np.dot(LTXMA[TXseq[i],:],Mx)+Ant_Loc
            LRXMAd=  np.dot(LRXMA[RXseq[i,:],:],Mx)+Ant_Loc
            LTXMAd= np.reshape(LTXMAd,(1,3))
        
            IFt= np.zeros((Nsen,Npfast),dtype='complex64')
            
            for iobj in range(Nobjects):
    
#                Lob= Sce_Data['t0Loca'][iobj]+Sce_Data['Veloci'][iobj]*tslow
                Lob= Sce_Data['t0Loca'][iobj]+np.array([0,0,Obj_Vel[j]])*tslow
                
                if (Lob[2]>(Ant_Loc[2]+1)):
                    
                    xvec= Lob-Ant_Loc
                    uvec= xvec/np.linalg.norm(xvec)
                    SA_TX= sts_antenna.comp_mspatch_SA(uvec.reshape(1,3),CTXSA*(2*np.pi)/beta,beta)
                    SA_RX= sts_antenna.comp_mspatch_SA(uvec.reshape(1,3),CRXSA*(2*np.pi)/beta,beta)
                    EP= sts_antenna.comp_mspatch_EP_emprical(f,uvec.reshape(1,3),un)
                    #EP= sts_antenna.comp_mspatch_EP_simple(uvec.reshape(1,3),un)
                    
                    Td,dx= comp_distance_matrix(LTXMAd,LRXMAd,Lob,c)                    
                    pn_shift_inx= np.round(fsfast*OSR_pn*np.mean(Td)).astype('int')
                    
                    Tdsig= Td+Dtx-Drx
                    Tdrvf= Td+Dtx+Drx
                    
            
                    #pntf= pflicker[j,i,:]
            
                    #phid= pntf[pn_shift_inx::OSR_pn][0:Npfast]
                    #phio= pntf[0::OSR_pn][0:Npfast]
                    #phdx= phio-phid
                    phdx=0
                    phas= 2*np.pi*(fc*Tdsig[:,None] + Su*np.outer(Tdsig,tfast)- 0.5*Su*Tdsig[:,None]*Tdrvf[:,None] + phdx*0)
                    IFt= IFt + np.sqrt(Sce_Data['RCSsqrm'][iobj]) * np.exp(1j*phas)/((dx[:,None]/2)**2)*FEt*(EP*EP*SA_TX*SA_RX)
            
            IFframe[i,:,:]= 1*IFt+1*IFn[i,:,:]
            IFframn[i,:,:]= 1*IFt+0*IFn[i,:,:]
            NFframn[i,:,:]= 0*IFt+1*IFn[i,:,:]
            

        IFframe_w_DC= (IFframe.reshape(256,-1)+zbasC)/cal_mat[:,None]
        IFframn_w_DC= (IFframn.reshape(256,-1)+zbasC)/cal_mat[:,None]
        NFframn_w_DC= (NFframn.reshape(256,-1)+zbasC)/cal_mat[:,None]
            
        IFframe_int= np.round(IFframe_w_DC.real).astype('int')+1j*np.round(IFframe_w_DC.imag).astype('int')            
        IFframe_ADC[j,:,:]= IFframe_int    
        np.save(radar_data_file_name+str(j)+'.npy',IFframe_int)
        np.save(radar_data_file_name+str(j)+'_S.npy',IFframn_w_DC)
        np.save(radar_data_file_name+str(j)+'_N.npy',NFframn_w_DC)

    return IFframe_ADC    


def gen_data_no_noise(Nframes,Nseq,Nsen,Npfast,FEn,Tchirp_accum,Tframe,Ant_Data,Mx,LRXMA,LTXMA,CRXSA,CTXSA,RXseq,TXseq,Sce_Data,beta,fsfast,OSR_pn,pflicker,Su,fc,FEt,tfast,radar_data_file_name,cal_mat):

    f= sts_antenna.prepare_EP_interp()
    un= np.array([0,0,1])

    #   with DC offset & bin shift effects
    
#    TpL,TmL= create_routing_delay_table()
    
    c= 3e8    
    Nobjects= Sce_Data['RCSdBsm'].size
    
    IFframe_ADC= np.zeros((Nframes,Nseq*Nsen,Npfast),dtype='complex64')
    IFframe= np.zeros((Nseq,Nsen,Npfast),dtype='complex64')
    NFframe= np.zeros((Nseq,Nsen,Npfast),dtype='complex64')

    for j in range(Nframes):
        print(j)

        zery,zbasI= generate_dc_baseline(Npfast)
        zery,zbasQ= generate_dc_baseline(Npfast)
        zbasC= zbasI+1j*zbasQ         
        
        vt_noise= (np.random.randn(Nseq,Nsen,Npfast)+1j*np.random.randn(Nseq,Nsen,Npfast)).astype('complex64')
        IFn= vt_noise*FEn
        for i in range(Nseq):
            Drx= Ant_Data['rxdel'][RXseq[i]]*0
            Dtx= Ant_Data['txdel'][TXseq[i]]*0
            
            tslow= Tchirp_accum[i]+j*Tframe
            Ant_Loc= Ant_Data['Veloci']*tslow+Ant_Data['t0Loca']
            LTXMAd=  np.dot(LTXMA[TXseq[i],:],Mx)+Ant_Loc
            LRXMAd=  np.dot(LRXMA[RXseq[i,:],:],Mx)+Ant_Loc
            LTXMAd= np.reshape(LTXMAd,(1,3))
        
            IFt= np.zeros((Nsen,Npfast),dtype='complex64')
            
            for iobj in range(Nobjects):
    
                Lob= Sce_Data['t0Loca'][iobj]+Sce_Data['Veloci'][iobj]*tslow
                if (Lob[2]>(Ant_Loc[2]+1)):
                    
                    xvec= Lob-Ant_Loc
                    uvec= xvec/np.linalg.norm(xvec)
                    SA_TX= sts_antenna.comp_mspatch_SA(uvec.reshape(1,3),CTXSA*(2*np.pi)/beta,beta)
                    SA_RX= sts_antenna.comp_mspatch_SA(uvec.reshape(1,3),CRXSA*(2*np.pi)/beta,beta)
                    EP= sts_antenna.comp_mspatch_EP_emprical(f,uvec.reshape(1,3),un)
                    #EP= sts_antenna.comp_mspatch_EP_simple(uvec.reshape(1,3),un)
                    
                    Td,dx= comp_distance_matrix(LTXMAd,LRXMAd,Lob,c)                    
                    pn_shift_inx= np.round(fsfast*OSR_pn*np.mean(Td)).astype('int')
                    
                    Tdsig= Td+Dtx-Drx
                    Tdrvf= Td+Dtx+Drx
                    
            
                    #pntf= pflicker[j,i,:]
            
                    #phid= pntf[pn_shift_inx::OSR_pn][0:Npfast]
                    #phio= pntf[0::OSR_pn][0:Npfast]
                    #phdx= phio-phid
                    phdx=0
                    phas= 2*np.pi*(fc*Tdsig[:,None] + Su*np.outer(Tdsig,tfast)- 0.5*Su*Tdsig[:,None]*Tdrvf[:,None] + phdx*0)
#                    IFt= IFt + np.sqrt(Sce_Data['RCSsqrm'][iobj]) * np.exp(1j*phas)/((dx[:,None]/2)**2)*FEt*(EP*EP*SA_TX*SA_RX)
                    IFt= IFt + np.exp(1j*phas)/((dx[:,None]/2)**2)*FEt*(EP*EP*SA_TX*SA_RX)
        
            IFframe[i,:,:]= 1*IFt+0*IFn[i,:,:]
            NFframe[i,:,:]= 0*IFt+1*IFn[i,:,:]

        IFframe_save= IFframe.reshape(256,-1)+zbasC
        NFframe_save= NFframe.reshape(256,-1)
                        
        np.save(radar_data_file_name+str(j)+'_S.npy',IFframe_save)
        np.save(radar_data_file_name+str(j)+'_N.npy',NFframe_save)
        
    return IFframe_save    


def gen_noise_beta(Nframes,Nseq,Nsen,Npfast,FEn,Tchirp_accum,Tframe,Ant_Data,Mx,LRXMA,LTXMA,CRXSA,CTXSA,RXseq,TXseq,Sce_Data,beta,fsfast,OSR_pn,pflicker,Su,fc,FEt,tfast,radar_data_file_name,cal_mat):
    
    IFframe_ADC= np.zeros((Nframes,Nseq*Nsen,Npfast),dtype='complex64')
    IFframe= np.zeros((Nseq,Nsen,Npfast),dtype='complex64')

    for j in range(Nframes):
        print(j)
        zery,zbasI= generate_dc_baseline(Npfast)
        zery,zbasQ= generate_dc_baseline(Npfast)
        zbasC= zbasI+1j*zbasQ         
        vt_noise= (np.random.randn(Nseq,Nsen,Npfast)+1j*np.random.randn(Nseq,Nsen,Npfast)).astype('complex64')
        IFn= vt_noise*FEn
        for i in range(Nseq):        
            IFt= np.zeros((Nsen,Npfast),dtype='complex64')            
            IFframe[i,:,:]= IFt+IFn[i,:,:]
        IFframe_w_DC= (IFframe.reshape(256,-1)+zbasC)/cal_mat[:,None]            
        IFframe_int= np.round(IFframe_w_DC.real).astype('int')+1j*np.round(IFframe_w_DC.imag).astype('int')            
        IFframe_ADC[j,:,:]= IFframe_int    
        np.save(radar_data_file_name+str(j)+'.npy',IFframe_int)
        
    return IFframe_ADC    


def gen_data(Nframes,Nseq,Nsen,Npfast,FEn,Tchirp_accum,Tframe,Ant_Data,Mx,LRXMA,LTXMA,CRXSA,CTXSA,RXseq,TXseq,Sce_Data,beta,fsfast,OSR_pn,pflicker,Su,fc,FEt,tfast,pname,data_folder,fname):

    TpL,TmL= create_routing_delay_table()
    
    c= 3e8    
    Nobjects= Sce_Data['RCSdBsm'].size
    
    IFframe_ADC= np.zeros((Nframes,Nseq,Nsen,Npfast),dtype='complex64')
    IFframe= np.zeros((Nseq,Nsen,Npfast),dtype='complex64')

    for j in range(Nframes):
        print(j)
        vt_noise= (np.random.randn(Nseq,Nsen,Npfast)+1j*np.random.randn(Nseq,Nsen,Npfast)).astype('complex64')
        IFn= vt_noise*FEn
        for i in range(Nseq):
            tslow= Tchirp_accum[i]+j*Tframe
            Ant_Loc= Ant_Data['Veloci']*tslow+Ant_Data['t0Loca']
            LTXMAd=  np.dot(LTXMA[TXseq[i],:],Mx)+Ant_Loc
            LRXMAd=  np.dot(LRXMA[RXseq[i,:],:],Mx)+Ant_Loc
            LTXMAd= np.reshape(LTXMAd,(1,3))
        
            IFt= np.zeros((Nsen,Npfast),dtype='complex64')
            
            for iobj in range(Nobjects):
    
                Lob= Sce_Data['t0Loca'][iobj]+Sce_Data['Veloci'][iobj]*tslow
                if (Lob[2]>(Ant_Loc[2]+1)):
                    
                    xvec= Lob-Ant_Loc
                    uvec= xvec/np.linalg.norm(xvec)
                    SA_TX= sts_antenna.comp_mspatch_SA(uvec.reshape(1,3),CTXSA*(2*np.pi)/beta,beta)
                    SA_RX= sts_antenna.comp_mspatch_SA(uvec.reshape(1,3),CRXSA*(2*np.pi)/beta,beta)
                    EP= sts_antenna.comp_mspatch_EP_simple(uvec.reshape(1,3),np.array([0,0,1]))                
                    Td,dx= comp_distance_matrix(LTXMAd,LRXMAd,Lob,c)                    
                    pn_shift_inx= np.round(fsfast*OSR_pn*np.mean(Td)).astype('int')
            
                    #pntf= pflicker[j,i,:]
            
                    #phid= pntf[pn_shift_inx::OSR_pn][0:Npfast]
                    #phio= pntf[0::OSR_pn][0:Npfast]
                    #phdx= phio-phid
                    phdx=0
                    phas= 2*np.pi*(fc*Td[:,None] + Su*np.outer(Td,tfast)- 0.5*Su*Td[:,None]**2 + phdx*0)
                    IFt= IFt + np.sqrt(Sce_Data['RCSsqrm'][iobj]) * np.exp(1j*phas)/((dx[:,None]/2)**2)*FEt*(EP*EP*SA_TX*SA_RX)
            
            IFframe[i,:,:]= IFt+IFn[i,:,:] 
        IFframe_int= np.round(IFframe.real).astype('int')+1j*np.round(IFframe.imag).astype('int')            
        IFframe_ADC[j,:,:,:]= IFframe_int    
        np.save(pname+data_folder+fname+str(j)+'.npy',IFframe_int)

    return IFframe_ADC    


def apply_bin_shift(din,Np_valid,shift_index):
        
    N= shift_index.size
    
    dout= np.zeros((N,Np_valid),dtype='complex64')
        
    for i in range(N):
        dout[i,:]= din[i,shift_index[i]:shift_index[i]+Np_valid]
        
    return dout
        