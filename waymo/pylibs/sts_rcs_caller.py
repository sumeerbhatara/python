# -*- coding: utf-8 -*-
"""
Created on Sun Oct  8 20:52:20 2017

@author: Apu
"""

import numpy as np
from pylibs import sts_em_po as sts_em_po
from pylibs import sts_cad_modeling as sts_cad_modeling
from pylibs import sts_nn_utils as sts_nn_utils
from pylibs import sts_antenna as sts_antenna
#from pylibs import sts_vector as st
from pylibs import sts_hw_data as sts_hw_data
from pylibs.sts_class_scene_builder import scene_builder_object    
    
def gen_rcs_chart_data_pipe_clean(sts_vars,P,F,RS,ktype):

#   Dictionary unpacking Begin:
        
    Nangles,cfact,beta,eta,Su,fs,c,rcst=sts_vars['Nangles'],sts_vars['cfact'],sts_vars['beta'],sts_vars['eta'],sts_vars['Su'],sts_vars['fs'],sts_vars['c'],sts_vars['rcst']     

#   Dictionary unpacking End:
    
    NP=1; eps= 1e-3    
    athe = np.linspace(0,4,Nangles)*90+eps*(np.random.random(Nangles)-0.5)

    RCS1_smoothed= np.abs(3*np.cos(ktype*np.deg2rad(athe))*np.exp(-athe/90))
            
    RCS1dB= 10*np.log10(RCS1_smoothed)

#   Object addition at the polar plot
    
    Pc=P-np.array([0,0,np.mean(P,axis=0)[2]])
    Rc=np.sqrt(Pc[:,0]**2+Pc[:,2]**2)
    Ac= np.rad2deg(np.arctan2(Pc[:,2],Pc[:,0]))
    
    data_matrix_rcs= np.vstack((athe,RCS1dB)).T
    data_matrix_obj= np.vstack((Ac[::50],10*Rc[::50]-30)).T
     
    return data_matrix_rcs,data_matrix_obj


def gen_rcs_chart_data(sts_vars,P,F,RS):
    

#   Dictionary unpacking Begin:
        
    Nangles,cfact,beta,eta,Su,fs,c,rcst=sts_vars['Nangles'],sts_vars['cfact'],sts_vars['beta'],sts_vars['eta'],sts_vars['Su'],sts_vars['fs'],sts_vars['c'],sts_vars['rcst']     

#   Dictionary unpacking End:
    
    NP=1; eps= 1e-3    
    athe = np.linspace(0,4,Nangles)*90+eps*(np.random.random(Nangles)-0.5)
    
    Esct_v= 1j*np.zeros(Nangles)
        
    rcst_lin=sts_vars['rcst_lin']    
    OSR=16
    
    vel=0
    PSTX=0
    PSRX=0
    hsub=0
    CTXSA=0
    CRXSA=0

    rmode=0
    Rangex= 50

    angx= np.deg2rad(athe)        

    Random_Pert= np.random.randn(P.shape[0],3)*1e-4
    
    for i in range(Nangles):
        print(str(np.round(i/(Nangles-1)*100,1))+' % '+'Completed')
#        L= st.get_rotated_point_set(P-P0,np.array([0,athe[i],0]),P0)
        
        xloc= +np.sin(angx[i])
        zloc= -np.cos(angx[i])
        yloc= 0.8
        
        Ltx= np.array([xloc*Rangex,yloc,zloc*Rangex])
        Lrx= Ltx[None,:]
        
        uAntno= -np.array([xloc,0,zloc])
        uAntel= np.array([0,1,0])
        
        Rfilt,Vfilt,RSF= sts_cad_modeling.apply_scene_filter(F,P+Random_Pert,RS,Ltx,uAntno)
        
#        sts_cad_visualization.show_mesh_view(Rfilt,Vfilt,sts_vars)
        
#        R,V,RSF= sts_em_po.apply_scene_filter(F,L+np.array([0,0,50]),RS,Ltx,FOVx,FOVy)

        Es_rcs,Es_fmv,visfun,TF,bcof= sts_em_po.eval_rcs_time_series(cfact,Rfilt,Vfilt,beta,uAntel,uAntno,eta,RSF,Lrx,Ltx,c,Su,fs,NP,rcst_lin,OSR,vel,PSTX,PSRX,hsub,CTXSA,CRXSA,rmode)
        Esct_v[i]= np.dot(Es_rcs,uAntel)
    
    RCS1= 4*np.pi*Rangex**2*np.abs(Esct_v)**2 

    RCS1_smoothed= np.convolve(RCS1,np.ones(3),mode='same')/3
    
    RCS1dB= 10*np.log10(RCS1_smoothed)

#   Object addition at the polar plot
    
    Pc=P-np.array([0,0,np.mean(P,axis=0)[2]])
    Rc=np.sqrt(Pc[:,0]**2+Pc[:,2]**2)
    Ac= np.rad2deg(np.arctan2(Pc[:,2],Pc[:,0]))
    
    data_matrix_rcs= np.vstack((athe,RCS1dB)).T
    data_matrix_obj= np.vstack((Ac[::20],20*Rc[::20]-30)).T
     
    return data_matrix_rcs,data_matrix_obj


def gen_rcs_chart_gesture(sts_vars,P,F,RS):
    

#   Dictionary unpacking Begin:
        
    Nangles,cfact,beta,eta,Su,fs,c,rcst=sts_vars['Nangles'],sts_vars['cfact'],sts_vars['beta'],sts_vars['eta'],sts_vars['Su'],sts_vars['fs'],sts_vars['c'],sts_vars['rcst']     

#   Dictionary unpacking End:
    
    NP=1; eps= 1e-3    
    athe = np.linspace(0,4,Nangles)*90+eps*(np.random.random(Nangles)-0.5)
    
    Esct_v= 1j*np.zeros(Nangles)
        
    rcst_lin=sts_vars['rcst_lin']    
    OSR=16
    
    vel=0
    PSTX=0
    PSRX=0
    hsub=0
    CTXSA=0
    CRXSA=0

    rmode=0
    Rangex= 1

    angx= np.deg2rad(athe)        
    
    for i in range(Nangles):
        print(str(np.round(i/(Nangles-1)*100,1))+' % '+'Completed')
#        L= st.get_rotated_point_set(P-P0,np.array([0,athe[i],0]),P0)
        
        xloc= +np.sin(angx[i])
        zloc= -np.cos(angx[i])
        yloc= 0.1
        
        Ltx= np.array([xloc*Rangex,yloc,zloc*Rangex])
        Lrx= Ltx[None,:]
        
        uAntno= -np.array([xloc,0,zloc])
        uAntel= np.array([0,1,0])
        
        Rfilt,Vfilt,RSF= sts_cad_modeling.apply_scene_filter(F,P,RS,Ltx,uAntno)
        
#        sts_cad_visualization.show_mesh_view(Rfilt,Vfilt,sts_vars)
        
#        R,V,RSF= sts_em_po.apply_scene_filter(F,L+np.array([0,0,50]),RS,Ltx,FOVx,FOVy)

        Es_rcs,Es_fmv,visfun,TF,bcof= sts_em_po.eval_rcs_time_series(cfact,Rfilt,Vfilt,beta,uAntel,uAntno,eta,RSF,Lrx,Ltx,c,Su,fs,NP,rcst_lin,OSR,vel,PSTX,PSRX,hsub,CTXSA,CRXSA,rmode)
        Esct_v[i]= np.dot(Es_rcs,uAntel)
    
    RCS1= 4*np.pi*Rangex**2*np.abs(Esct_v)**2 

    RCS1_smoothed= np.convolve(RCS1,np.ones(3),mode='same')/3
    
    RCS1dB= 10*np.log10(RCS1_smoothed)

#   Object addition at the polar plot
    
    Pc=P-np.array([0,0,np.mean(P,axis=0)[2]])
    Rc=np.sqrt(Pc[:,0]**2+Pc[:,2]**2)
    Ac= np.rad2deg(np.arctan2(Pc[:,2],Pc[:,0]))
    
    data_matrix_rcs= np.vstack((athe,RCS1dB)).T
    data_matrix_obj= np.vstack((Ac[::10],100*Rc[::10]-30)).T
     
    return data_matrix_rcs,data_matrix_obj

        
def gen_rcs_image_data(sts_vars,P,F,RS):

    obj_down_sampled= P[::100,:]
    Nsize= obj_down_sampled.shape[0]
    
    colororig= np.array([220,220,220])
    
    Nangles,cfact,beta,eta,Su,fs,c,rcst=sts_vars['Nangles'],sts_vars['cfact'],sts_vars['beta'],sts_vars['eta'],sts_vars['Su'],sts_vars['fs'],sts_vars['c'],sts_vars['rcst']     

    NP=1    
    
    Ltx= np.array([0,0.8,-50])
    Lrx= Ltx[None,:]
    
    uAntno= np.array([0,0,1])
    uAntel= np.array([0,1,0])
    
    rcst_lin=sts_vars['rcst_lin']    

    OSR=16    
    vel=0
    PSTX=0
    PSRX=0
    hsub=0
    CTXSA=0
    CRXSA=0

    rmode=0

    Rfilt,Vfilt,RSF= sts_cad_modeling.apply_scene_filter(F,P,RS,Ltx,uAntno)
    
    Es_rcs,Es_fmv,visfun,TF,bcof= sts_em_po.eval_rcs_time_series(cfact,Rfilt,Vfilt,beta,uAntel,uAntno,eta,RSF,Lrx,Ltx,c,Su,fs,NP,rcst_lin,OSR,vel,PSTX,PSRX,hsub,CTXSA,CRXSA,rmode)

    CF= np.mean(Vfilt[TF],axis=1)
    
    zfaces= visfun/np.amax(visfun)
    cmap_lut= np.load('jet.npy')    
    col_int= np.round(zfaces/1e-3).astype('int')
    colrgb= cmap_lut[col_int]

    CFPC= np.hstack((CF,colrgb[:,0:3]))
    ORPC= np.hstack((obj_down_sampled,np.tile(colororig,(Nsize,1))))    
                          
    return CFPC,ORPC,zfaces,TF,Vfilt,Rfilt
    


def gen_em_data_core_near_field(sts_vars,P,F,RS,Ant_Dict):
    
    # Parse dictionary to components

    Nframe,Tframe,Nt,FOVx,FOVy,Tu= sts_vars['Nframe'],sts_vars['Tframe'],sts_vars['Nt'],sts_vars['FOVx'],sts_vars['FOVy'],sts_vars['Tu']
    Su,rcst_lin,fs,FEt,cfact,beta,eta,c= sts_vars['Su'],sts_vars['rcst_lin'],sts_vars['fs'],sts_vars['FEt'],sts_vars['cfact'],sts_vars['beta'],sts_vars['eta'],sts_vars['c']
    Antenna_Type,bname= sts_vars['Antenna_Type'],sts_vars['dbname']
    Motion_Type,Move_within_Frame= sts_vars['Motion_Type'],sts_vars['Move_within_Frame']
    OSR_ifft= sts_vars['OSR_ifft']


    # Unpack Antenna Dictionary
    
    Ltx=   Ant_Dict['LTXMA']
    Lrx=   Ant_Dict['LRXMA']
    PaTX=  Ant_Dict['PaTX']
    PaRX=  Ant_Dict['PaRX']
    hsub=  Ant_Dict['hsub']
    CTXSA= Ant_Dict['CTXSA']
    CRXSA= Ant_Dict['CRXSA']
    Ant_Orig= Ant_Dict['Ant_Orig']
    uAntel= Ant_Dict['Ant_Orie'][:,1]
    uAntno= Ant_Dict['Ant_Orie'][:,2]
    

    rmode=1 # set ON to compute time domain      
        
    # Filter the object (only once per frame)
    
    Rf,Vf,RSF= sts_cad_modeling.apply_scene_filter(F,P,RS,Ant_Orig,uAntno)
    
    # Compute splitting - compute each TX, all RX together

    Ntx= Ltx.shape[0]
    Nrx= Lrx.shape[0]

    vel=0
    
    brx_dat= np.zeros((Ntx,Nrx,Nt),dtype='complex64')
    
    count=0
    for i in range(Ntx):
        for j in range(Nrx):
            #print(i,j)
            Lrxo= np.tile(Lrx[j,:],(2,1))            
            Es_rcs,Es_fmv,visfun,TF,bcof= sts_em_po.eval_rcs_time_series(cfact,Rf,Vf,beta,uAntel,uAntno,eta,RSF,Lrxo,Ltx[i,:],c,Su,fs,Nt,rcst_lin,OSR_ifft,vel,PaTX,PaRX,hsub,CTXSA,CRXSA,rmode)
            brx_dat[i,j,:]= Es_fmv[0,:]
            count +=1

    brx_dan= add_noise(sts_vars,brx_dat)
            
    return brx_dan


def add_noise(sts_vars,datain):
    
    Nbits_ADC= sts_vars['Nbits_ADC']
    FEt= sts_vars['FEt']    
    FEn= sts_vars['FEn']
    
    ValMax= 2**Nbits_ADC-1
     
    Ntx= datain.shape[0]
    Nrx= datain.shape[1]
    Nt = datain.shape[2]
        
# Read raw EM data, add noise & quantize it.

    Nr= np.random.randn(Ntx,Nrx,Nt)
    Ni= np.random.randn(Ntx,Nrx,Nt)
    
    datasn= datain*FEt + (Nr+1j*Ni)*FEn
    
    datasnR= np.round(datasn.real).astype('int32')
    datasnI= np.round(datasn.imag).astype('int32')
    
    boolR= np.abs(datasnR)>ValMax
    boolI= np.abs(datasnI)>ValMax
    
    datasnR[boolR]= np.sign(datasnR)[boolR]*ValMax
    datasnI[boolI]= np.sign(datasnI)[boolI]*ValMax
    
    dataout= datasnR+1j*datasnI
            
    return dataout
    

def gen_em_data_rcs_vis(sts_vars,P,F,RS,Ant_Dict):
    
    colororig= np.array([220,220,220])
    colorantx= np.array([255,0,0])
    coloranrx= np.array([0,0,255])
    colorfram= np.array([255,165,0])    

    # Parse dictionary to components


    Su,rcst_lin,fs,cfact,beta,eta,c,Nt= sts_vars['Su'],sts_vars['rcst_lin'],sts_vars['fs'],sts_vars['cfact'],sts_vars['beta'],sts_vars['eta'],sts_vars['c'],sts_vars['Nt']
    OSR_ifft= sts_vars['OSR_ifft']

    # Unpack Antenna Dictionary

    Ant_Orig= Ant_Dict['Ant_Orig']    
    Ltx=   Ant_Dict['LTXMA']+Ant_Orig
    Lrx=   Ant_Dict['LRXMA']+Ant_Orig
    Ant_Frame= Ant_Dict['Ant_Frame']+Ant_Orig    

    PaTX=  Ant_Dict['PaTX']
    PaRX=  Ant_Dict['PaRX']
    hsub=  Ant_Dict['hsub']
    CTXSA= Ant_Dict['CTXSA']
    CRXSA= Ant_Dict['CRXSA']

    uAntel= Ant_Dict['Ant_Orie'][:,1]
    uAntno= Ant_Dict['Ant_Orie'][:,2]

    rmode=0 # set ON to compute time domain      
        
    # Filter the object (only once per frame)
    
    Rf,Vf,RSF= sts_cad_modeling.apply_scene_filter(F,P,RS,Ant_Orig,uAntno)

    obj_down_sampled= Vf[::100,:]
    Nsize= obj_down_sampled.shape[0]
    
    # Compute splitting - compute each TX, all RX together

    vel=0
    
    Lrxo= Lrx            
    Es_rcs,Es_fmv,visfun,TF,bcof= sts_em_po.eval_rcs_time_series(cfact,Rf,Vf,beta,uAntel,uAntno,eta,RSF,Lrxo,Ltx[0,:],c,Su,fs,Nt,rcst_lin,OSR_ifft,vel,PaTX,PaRX,hsub,CTXSA,CRXSA,rmode)

    CF= np.mean(Vf[TF],axis=1)
    
    zfaces= visfun/np.amax(visfun)
    cmap_lut= np.load('jet.npy')    
    col_int= np.round(zfaces/1e-3).astype('int')
    colrgb= cmap_lut[col_int]

    CFPC= np.hstack((CF,colrgb[:,0:3]))
    ORPC= np.hstack((obj_down_sampled,np.tile(colororig,(Nsize,1))))
    TXAN= np.hstack((Ltx,np.tile(colorantx,(Ltx.shape[0],1))))
    RXAN= np.hstack((Lrx,np.tile(coloranrx,(Lrx.shape[0],1))))
    AFRA= np.hstack((Ant_Frame,np.tile(colorfram,(Ant_Frame.shape[0],1))))

    orig_radar_pc= np.vstack((ORPC,CFPC,TXAN,RXAN,AFRA))
    
    ant_pc= np.vstack((TXAN,RXAN,AFRA))
     
    return orig_radar_pc,CFPC,ORPC,zfaces,TF,Vf,Rf,ant_pc


def gen_em_data(sts_vars,P,F,RS,Ant_Dict):
    
    # Parse dictionary to components

    Nt= sts_vars['Nt']
    Su,rcst_lin,fs,cfact,beta,eta,c= sts_vars['Su'],sts_vars['rcst_lin'],sts_vars['fs'],sts_vars['cfact'],sts_vars['beta'],sts_vars['eta'],sts_vars['c']
    OSR_ifft= sts_vars['OSR_ifft']


    # Unpack Antenna Dictionary

    Ant_Orig= Ant_Dict['Ant_Orig']    
    Ltx=   Ant_Dict['LTXMA']+Ant_Orig
    Lrx=   Ant_Dict['LRXMA']+Ant_Orig
    PaTX=  Ant_Dict['PaTX']
    PaRX=  Ant_Dict['PaRX']
    hsub=  Ant_Dict['hsub']
    CTXSA= Ant_Dict['CTXSA']
    CRXSA= Ant_Dict['CRXSA']

    uAntel= Ant_Dict['Ant_Orie'][:,1]
    uAntno= Ant_Dict['Ant_Orie'][:,2]
    

    rmode=1 # set ON to compute time domain      
        
    # Filter the object (only once per frame)
    
    Rf,Vf,RSF= sts_cad_modeling.apply_scene_filter(F,P,RS,Ant_Orig,uAntno)
    
    # Compute splitting - compute each TX, all RX together

    Ntx= Ltx.shape[0]
    Nrx= Lrx.shape[0]

    vel=0
    
    brx_dat= np.zeros((Ntx,Nrx,Nt),dtype='complex64')
    
    count=0
    for i in range(Ntx):
        print(i)
        Lrxo= Lrx            
        Es_rcs,Es_fmv,visfun,TF,bcof= sts_em_po.eval_rcs_time_series(cfact,Rf,Vf,beta,uAntel,uAntno,eta,RSF,Lrxo,Ltx[i,:],c,Su,fs,Nt,rcst_lin,OSR_ifft,vel,PaTX,PaRX,hsub,CTXSA,CRXSA,rmode)
        brx_dat[i,:,:]= Es_fmv
        count +=1            

    brx_dan= add_noise(sts_vars,brx_dat)

    return brx_dan


def compute_range_fft(sts_vars,brx_dat):
    
    Nv= sts_vars['Nv']
    dist= sts_vars['dist']
    maxi= sts_vars['maxi']
    
    Ntx= brx_dat.shape[0]
    Nrx= brx_dat.shape[1]
            
    distx= np.arange(maxi)*dist
        
    valid_data= brx_dat[:,:,-1-Nv:-1]
    
    brx_dat_fft= np.fft.fft(valid_data*2*np.hanning(Nv)[None,None,:],axis=2)/Nv

    brxs= brx_dat_fft[:,:,0:maxi]    
    
    brxb= np.fft.fft(brxs*2*np.hanning(Nrx)[None,:,None],axis=1)/Nrx
    
    brxs_sensor_dBm= 20*np.log10(np.abs(brxs))+10
    brxs_beamfo_dBm= 20*np.log10(np.abs(brxb))+10
        
    return distx,brxs,brxs_sensor_dBm,brxs_beamfo_dBm


def gen_em_data_fast_direct(sts_vars,P,F,RS,Rloc,Label_Threshold,delta_A,Ant_Orig,uAntno,uAntel):    
    
    Nframe,Tframe,Nt,FOVx,FOVy,Tu= sts_vars['Nframe'],sts_vars['Tframe'],sts_vars['Nt'],sts_vars['FOVx'],sts_vars['FOVy'],sts_vars['Tu']
    Su,rcst_lin,fs,FEt,cfact,beta,eta,c= sts_vars['Su'],sts_vars['rcst_lin'],sts_vars['fs'],sts_vars['FEt'],sts_vars['cfact'],sts_vars['beta'],sts_vars['eta'],sts_vars['c']
    Antenna_Type,bname= sts_vars['Antenna_Type'],sts_vars['dbname']
    Motion_Type,Move_within_Frame= sts_vars['Motion_Type'],sts_vars['Move_within_Frame']
    OSR_ifft= sts_vars['OSR_ifft'] 
    lamo= sts_vars['lamo']     
             
    Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA= sts_antenna.set_antenna_geometry(sts_vars) 


    LTXMA= lamo*LTXMA
    LRXMA= lamo*LRXMA
    CTXSA= lamo*CTXSA
    CRXSA= lamo*CRXSA
              
    rmode=1

    inx_min= np.round(Rloc/sts_vars['dist']*OSR_ifft).astype('int')
    inx_max= np.round((Rloc+1)/sts_vars['dist']*OSR_ifft).astype('int')
        
    tx_pick= np.array([0,1,0,1,2,3,2,3,4,5,4,5,6,7,6,7])
    rx_pick= np.array([0,0,1,1,0,0,1,1,0,0,1,1,0,0,1,1])

    vel= np.zeros(3)
    
    brx_dat= np.zeros((16,16,2148),dtype='complex64')
    bcof_ret= np.zeros((16,16),dtype='complex64')
    PCall= np.zeros((0,4),dtype='float16')

    Rf,Vf,RSF= sts_cad_modeling.apply_scene_filter(F,P,RS,Ant_Orig,uAntno)

    for i in range(16):
        Ltx= LTXMA[tx_pick[i]]
        rxp= rx_pick[i]*8
        Lrx= np.vstack((LRXMA[rxp:rxp+8,:],LRXMA[rxp+16:rxp+16+8,:]))                

        Es_rcs,Es_fmv,visfun,TF,bcof= sts_em_po.eval_rcs_time_series(cfact,Rf,Vf,beta,uAntel,uAntno,eta,RSF,Lrx,Ltx,c,Su,fs,Nt,rcst_lin,OSR_ifft,vel,PaTX,PaRX,hsub,CTXSA,CRXSA,rmode)
        
        brx_dat[i,:,:]= FEt*Es_fmv
        bcof_sub= bcof[inx_min:inx_max,:]
        peak_indx= np.unravel_index(np.argmax(np.abs(bcof_sub)),(inx_max-inx_min,16))[0]
        print(i,peak_indx)
        bcof_ret[i,:]= bcof_sub[peak_indx,:]                                                                       
        PC,size_labels= sts_nn_utils.create_nn_label(visfun,Label_Threshold,Vf,TF,Rloc,delta_A)
        PCall = np.vstack((PCall,PC))
    
    return brx_dat,bcof_ret,PCall,size_labels


def gen_em_data_switched(sts_vars,obj_dict,P,F,RS,fname,keyx,key_self_include):
    # Parse dictionary to components

    G= scene_builder_object(obj_dict,P,F,RS,key_self_include)


    Ntx,Nrx,LTXMA,LRXMA,CTXSA,CRXSA,PaTX,PaRX,hsub,NTXSA,NRXSA,DTXSA,DRXSA= sts_antenna.set_antenna_geometry(sts_vars)                

    Nt= sts_vars['Nt']
    Su,rcst_lin,fs,cfact,beta,eta,c= sts_vars['Su'],sts_vars['rcst_lin'],sts_vars['fs'],sts_vars['cfact'],sts_vars['beta'],sts_vars['eta'],sts_vars['c']
    OSR_ifft= sts_vars['OSR_ifft']
    lamo= sts_vars['lamo']     

    LTXMA= lamo*LTXMA
    LRXMA= lamo*LRXMA
    CTXSA= lamo*CTXSA
    CRXSA= lamo*CRXSA

    RXseq,TXseq = sts_hw_data.set_switching_sequence(sts_vars,keyx)

    Nseq= RXseq.shape[0]
    
    rmode=1 # set ON to compute time domain      
                
    # Compute splitting - compute each TX, all RX together

    vel=0
        
    Nframes=200
    Tramp= 50e-6
    Tframe= 10e-3
    uAntno= np.array([0,0,1])
    uAntel= np.array([0,1,0])

    brx_dat= np.zeros((Nseq,RXseq.shape[1],Nt),dtype='complex64')
            
    for j in range(Nframes):
        for i in range(Nseq):
            t= j*Tframe+i*Tramp
            print(j,' of '+str(Nframes),'.  ',i,' of '+str(Nseq))
            G.compute_scene(t)
            Ant_Orig= G.Self_Loc        
            Ltxsel= LTXMA[TXseq[i],:]+Ant_Orig
            Lrxsel= LRXMA[RXseq[i,:],:]+Ant_Orig
            print(Ant_Orig.shape,G.Fscene.shape,G.Pscene.shape,G.SurfRes.shape)
            Rf,Vf,RSF= sts_cad_modeling.apply_scene_filter(G.Fscene,G.Pscene,G.SurfRes,Ant_Orig,uAntno)                        
            Es_rcs,Es_fmv,visfun,TF,bcof= sts_em_po.eval_rcs_time_series(cfact,Rf,Vf,beta,uAntel,uAntno,eta,RSF,Lrxsel,Ltxsel,c,Su,fs,Nt,rcst_lin,OSR_ifft,vel,PaTX,PaRX,hsub,CTXSA,CRXSA,rmode)
            brx_dat[i,:,:]= Es_fmv    
        brx_dan= add_noise(sts_vars,brx_dat)
        np.save(fname+str(j)+'.npy',brx_dan)

    return brx_dan
    